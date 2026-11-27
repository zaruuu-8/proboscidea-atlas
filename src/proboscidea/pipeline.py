"""End-to-end analysis: cached GenBank records -> QC -> CDS -> alignments -> comparisons -> trees.

The pipeline reads only the local cache (see fetch.py) and writes a self-describing run
directory plus a compact JSON bundle for the web atlas. All heavy computation happens here;
the frontend only displays and filters these results.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import platform
import shutil
from dataclasses import asdict
from datetime import UTC, datetime
from pathlib import Path

import Bio

from . import __version__
from .align import (
    MAFFT_ARGS,
    align_proteins,
    backtranslate,
    coordinate_map,
    mafft_version,
    write_fasta,
)
from .cds import CdsRecord, extract_all_cds
from .compare import aa_variant_columns, codon_pair_counts, pairwise, variant_sites
from .fetch import verify_cache
from .genes import CANONICAL_GENES
from .phylo import (
    IQTREE_SEED,
    iqtree_version,
    is_monophyletic,
    k2p_matrix,
    neighbor_joining,
    parse_iqtree_report,
    parse_newick,
    robinson_foulds,
    root_on_outgroup,
    run_iqtree,
    to_json,
    to_newick,
    write_partitions,
)
from .records import (
    Manifest,
    find_duplicate_sequences,
    load_manifest,
    read_genbank,
    record_qc,
)
from .translate import GeneticCode

SCHEMA_VERSION = 1
BLOCKING_ISSUE_PREFIXES = ("internal stop", "partial feature", "mixed-strand", "start codon", "unexplained trailing",
                           "translation differs")
QUESTION = ("How do the 13 mitochondrial protein-coding genes differ among sampled woolly mammoth, Asian elephant "
            "and African savanna elephant records, and which relationships does a maximum-likelihood analysis of "
            "these genes recover, with what support?")


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def tsv(rows: list[dict], columns: list[str]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow({k: ("" if r.get(k) is None else r[k]) for k in columns})
    return buf.getvalue()


def fmt(x: float | None, nd: int = 6) -> float | None:
    return None if x is None else round(x, nd)


class Run:
    def __init__(self, root: Path, out_dir: Path, manifest_path: Path, cache_dir: Path) -> None:
        self.root, self.out, self.cache_dir = root, out_dir, cache_dir
        self.manifest_path = manifest_path
        self.m: Manifest = load_manifest(manifest_path)
        self.code = GeneticCode.from_ncbi(self.m.genetic_code)
        self.files: dict[str, str] = {}

    # ------------------------------------------------------------------ helpers
    def write(self, rel: str, content: str) -> None:
        p = self.out / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
        self.files[rel] = sha256_bytes(content.encode())

    def write_json(self, rel: str, obj: object) -> None:
        self.write(rel, json.dumps(obj, indent=None, separators=(",", ":"), sort_keys=False) + "\n")

    # ------------------------------------------------------------------ main
    def execute(self) -> dict:
        m = self.m
        provenance_accs = sorted({r.derived_from for r in m.records if r.derived_from})
        all_accs = [r.accession for r in m.records] + [a for a in provenance_accs if a not in {r.accession for r in m.records}]
        fetch_log = verify_cache(all_accs, self.cache_dir)
        gb = {a: read_genbank(self.cache_dir / f"{a}.gb") for a in all_accs}

        # ---- record QC and specimen de-duplication
        qcs = {r.accession: record_qc(gb[r.accession], r) for r in m.records}
        dups = find_duplicate_sequences(list(qcs.values()))
        dup_of: dict[str, list[str]] = {}
        for a, b in dups:
            dup_of.setdefault(a, []).append(b)
            dup_of.setdefault(b, []).append(a)
        used = [r for r in m.by_role("analysis", "sensitivity")]
        for a, b in dups:
            if a in {r.accession for r in used} and b in {r.accession for r in used}:
                raise RuntimeError(f"identical sequences {a} and {b} are both used as independent records")
        record_rows = []
        for r in m.records:
            q = qcs[r.accession]
            prov = None
            if r.derived_from:
                prov = str(gb[r.derived_from].seq).upper() == str(gb[r.accession].seq).upper()
            record_rows.append({
                "accession": r.accession, "species": r.species, "common_name": r.common_name, "group": r.group,
                "role": r.role, "specimen_id": r.specimen_id, "length_bp": q.length, "topology": q.topology,
                "complete_genome": q.complete_genome, "ambiguous_bases": q.ambiguous_bases, "n_cds": q.n_cds,
                "transl_table": ",".join(q.transl_tables), "taxon_id": q.taxon_id, "locus_date": q.locus_date,
                "title": q.title, "sha256": q.sha256, "derived_from": r.derived_from,
                "derived_from_identical": prov, "identical_to": ",".join(sorted(dup_of.get(r.accession, []))),
                "synonyms": ",".join(r.synonyms), "reference_doi": r.reference_doi, "pubmed": r.pubmed,
                "reference_text": r.reference_text, "note": r.note, "qc_issues": "; ".join(q.issues),
                "file_sha256": fetch_log[r.accession]["sha256"], "retrieved_utc": fetch_log[r.accession]["retrieved_utc"],
                "ncbi_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{r.accession}",
            })
            if q.issues and r.role != "excluded_duplicate":
                raise RuntimeError(f"record QC failed for {r.accession}: {q.issues}")
        record_cols = list(record_rows[0])
        self.write("records.tsv", tsv(record_rows, record_cols))

        # ---- CDS extraction
        core = [r.accession for r in m.by_role("analysis")]
        sens = [r.accession for r in m.by_role("analysis") if r.group != "outgroup"] + [r.accession for r in m.by_role("sensitivity")]
        groups = {r.accession: r.group for r in m.records}
        ingroup = {a for a in core if groups[a] in {"mammoth", "asian", "african"}}
        cds: dict[str, dict[str, CdsRecord]] = {}
        extraction_problems: list[str] = []
        for a in dict.fromkeys(core + sens):
            found, probs = extract_all_cds(gb[a])
            cds[a] = found
            extraction_problems += probs

        gene_rows, loci_status = [], {}
        for g in CANONICAL_GENES:
            reasons = []
            for a in dict.fromkeys(core + sens):
                c = cds[a].get(g)
                if c is None:
                    reasons.append(f"{a}: no CDS annotated for {g}")
                    continue
                blocking = [i for i in c.issues if i.startswith(BLOCKING_ISSUE_PREFIXES)]
                reasons += [f"{a}: {i}" for i in blocking]
                gene_rows.append({
                    "gene": g, "accession": a, "raw_gene": c.raw_gene, "product": c.raw_product, "location": c.location,
                    "strand": "+" if c.strand == 1 else "-" if c.strand == -1 else "mixed", "codon_start": c.codon_start,
                    "transl_table": c.transl_table, "cds_nt": len(c.nt), "sense_nt": len(c.translation.sense_nt),
                    "protein_aa": len(c.translation.protein), "start_codon": c.translation.start_codon,
                    "stop_status": c.translation.stop_status, "ambiguous_codons": c.translation.ambiguous_codons,
                    "genbank_translation_check": c.qualifier_check["status"],
                    "issues": "; ".join(c.issues), "notes": "; ".join(c.notes),
                    "protein_id": c.protein_id,
                })
            loci_status[g] = {"included": not reasons, "reasons": reasons}
        for row in gene_rows:
            row["included_in_analysis"] = loci_status[row["gene"]]["included"]
        self.write("genes.tsv", tsv(gene_rows, list(gene_rows[0])))
        genes = [g for g in CANONICAL_GENES if loci_status[g]["included"]]

        # ---- alignments, codon alignments, coordinate maps
        aln_core, aln_sens = {}, {}
        map_rows_all = []
        gene_bundles = {}
        for g in genes:
            for label, accs, store in (("core", core, aln_core), ("dugong", sens, aln_sens)):
                prot = {a: cds[a][g].translation.protein for a in accs}
                nt = {a: cds[a][g].translation.sense_nt for a in accs}
                paln = align_proteins(prot)
                caln = backtranslate(paln, nt, m.genetic_code)
                store[g] = (paln, caln)
                sub = "alignments" if label == "core" else "sensitivity/alignments"
                self.write(f"{sub}/{g}.aa.fasta", write_fasta(paln))
                self.write(f"{sub}/{g}.codon.fasta", write_fasta(caln))
            paln, caln = aln_core[g]
            rows = coordinate_map(g, paln, caln, {a: cds[a][g].sense_positions0 for a in core},
                                  {a: cds[a][g].strand for a in core})
            map_rows_all += rows
            coords = {a: [None] * len(paln[a]) for a in core}
            for r in rows:
                coords[r.accession][r.aln_codon_col - 1] = [r.g1, r.g2, r.g3]
            gene_bundles[g] = {"gene": g, "accessions": core, "protein": paln, "codon": caln, "coords": coords,
                               "strand": {a: cds[a][g].strand for a in core},
                               "location": {a: cds[a][g].location for a in core},
                               "stop_status": {a: cds[a][g].translation.stop_status for a in core},
                               "ambiguous_codons": {a: cds[a][g].translation.ambiguous_codons for a in core}}
        for g, b in gene_bundles.items():
            self.write_json(f"bundle/genes/{g}.json", b)
        self.write("coordinate_map.tsv", tsv([asdict(r) for r in map_rows_all], list(asdict(map_rows_all[0]))))

        # ---- pairwise identity / distance
        concat_nt = {a: "".join(aln_core[g][1][a] for g in genes) for a in core}
        concat_aa = {a: "".join(aln_core[g][0][a] for g in genes) for a in core}
        ident_rows = []
        for scope, nt_aln, aa_aln in [("concatenated", concat_nt, concat_aa)] + [(g, aln_core[g][1], aln_core[g][0]) for g in genes]:
            for i, a in enumerate(core):
                for b in core[i + 1:]:
                    for level, aln in (("nt", nt_aln), ("aa", aa_aln)):
                        s = pairwise(aln[a], aln[b], level)
                        row = {"scope": scope, "level": level, "a": a, "b": b, **s.as_dict()}
                        for k in ("identity", "p_distance", "k2p"):
                            row[k] = fmt(row.get(k))
                        if level == "nt":
                            row.update({f"codons_{k}": v for k, v in codon_pair_counts(aln[a], aln[b], self.code).items()})
                        ident_rows.append(row)
        ident_cols = ["scope", "level", "a", "b", "n_columns", "n_compared", "n_identical", "n_different", "n_gap",
                      "n_ambiguous", "n_both_gap", "identity", "p_distance", "transitions", "transversions", "k2p",
                      "codons_identical", "codons_synonymous", "codons_nonsynonymous", "codons_not_comparable", "codons_both_gap"]
        self.write("identity_matrix.tsv", tsv(ident_rows, ident_cols))

        # ---- variant sites (reference coordinates from the selected reference record)
        ref = m.reference
        variant_rows, aa_rows, gene_summary = [], [], []
        residue_at = {(r.gene, r.aln_codon_col): r.residue_index for r in map_rows_all if r.accession == ref}
        for g in genes:
            paln, caln = aln_core[g]
            refmap = gene_bundles[g]["coords"][ref]
            sites = variant_sites(g, caln, paln, groups, ingroup, self.code)
            for s in sites:
                trip = refmap[s.codon_col - 1]
                variant_rows.append({
                    "variant_id": f"{g}:nt{s.nt_col}", "gene": g, "nt_col": s.nt_col, "codon_col": s.codon_col,
                    "codon_pos": s.codon_pos, "ref_accession": ref, "ref_pos": trip[s.codon_pos - 1] if trip else None,
                    "ref_strand": cds[ref][g].strand, "ref_base": s.states[ref], "n_states": s.n_states,
                    "codon_class": s.codon_class, "ingroup_variable": s.ingroup_variable, "mammoth_pattern": s.pattern,
                    **{f"base:{a}": s.states[a] for a in core}, **{f"codon:{a}": s.codons[a] for a in core},
                    **{f"aa:{a}": s.residues[a] for a in core},
                    "group_states": ";".join(f"{k}={'/'.join(v)}" for k, v in s.group_states.items()),
                })
            aav = aa_variant_columns(paln, groups)
            for v in aav:
                trip = refmap[v["codon_col"] - 1]
                aa_rows.append({"variant_id": f"{g}:aa{v['codon_col']}", "gene": g, "codon_col": v["codon_col"],
                                "ref_accession": ref, "ref_codon_start": trip[0] if trip else None,
                                "ref_residue_index": residue_at.get((g, v["codon_col"])),
                                **{f"aa:{a}": v["residues"][a] for a in core},
                                "ingroup_variable": len({v["residues"][a] for a in ingroup if v["residues"][a] != "-"}) > 1,
                                "mammoth_pattern": v["pattern"],
                                "group_states": ";".join(f"{k}={'/'.join(x)}" for k, x in v["group_states"].items())})
            ing = [s for s in sites if s.ingroup_variable]
            gene_summary.append({
                "gene": g, "aa_columns": len(paln[core[0]]), "nt_columns": len(caln[core[0]]),
                "aa_gap_columns": sum(1 for i in range(len(paln[core[0]])) if any(paln[a][i] == "-" for a in core)),
                "variable_nt_sites": len(sites), "variable_nt_sites_ingroup": len(ing),
                "variable_aa_columns": len(aav),
                "variable_aa_columns_ingroup": sum(1 for v in aav if len({v["residues"][a] for a in ingroup if v["residues"][a] != "-"}) > 1),
                "codon_cols_synonymous": len({s.codon_col for s in sites if s.codon_class == "synonymous"}),
                "codon_cols_nonsynonymous": len({s.codon_col for s in sites if s.codon_class == "nonsynonymous"}),
                "codon_cols_uncertain": len({s.codon_col for s in sites if s.codon_class == "uncertain"}),
                "mammoth_fixed_distinct_nt": sum(1 for s in sites if s.pattern == "focal_fixed_distinct"),
                "mammoth_fixed_distinct_aa": sum(1 for v in aav if v["pattern"] == "focal_fixed_distinct"),
                "strand": "+" if cds[ref][g].strand == 1 else "-",
                "ref_location": cds[ref][g].location,
            })
        vcols = list(variant_rows[0])
        self.write("variants.tsv", tsv(variant_rows, vcols))
        self.write("aa_variants.tsv", tsv(aa_rows, list(aa_rows[0])))
        self.write("gene_summary.tsv", tsv(gene_summary, list(gene_summary[0])))

        # ---- phylogenetics
        trees = self.phylogeny(core, sens, genes, aln_core, aln_sens, groups)

        # ---- bundle
        bundle = self.bundle(record_rows, gene_rows, loci_status, genes, gene_summary, ident_rows, variant_rows,
                             aa_rows, trees, gb[ref], core, extraction_problems, map_rows_all, fetch_log)
        return bundle

    # ------------------------------------------------------------------ phylogeny
    def phylogeny(self, core, sens, genes, aln_core, aln_sens, groups) -> dict:  # noqa: ANN001
        m = self.m
        tree_dir = self.out / "trees"
        tree_dir.mkdir(parents=True, exist_ok=True)

        def concat(store: dict, accs: list[str]) -> tuple[dict[str, str], list[dict]]:
            seqs = {a: "" for a in accs}
            loci, start = [], 1
            for g in genes:
                caln = store[g][1]
                n = len(caln[accs[0]])
                for a in accs:
                    seqs[a] += caln[a]
                loci.append({"gene": g, "start": start, "end": start + n - 1, "length": n})
                start += n
            return seqs, loci

        seqs, loci = concat(aln_core, core)
        gap_cols = sum(1 for i in range(len(seqs[core[0]])) if any(seqs[a][i] == "-" for a in core))
        self.write("trees/concatenated.codon.fasta", write_fasta(seqs))
        write_partitions(tree_dir / "partitions.nex", loci)
        self.files["trees/partitions.nex"] = sha256_bytes((tree_dir / "partitions.nex").read_bytes())
        outgroup = m.primary_outgroup
        cmd = run_iqtree(tree_dir / "concatenated.codon.fasta", tree_dir / "concat", outgroup, tree_dir / "partitions.nex")
        report = parse_iqtree_report(tree_dir / "concat.iqtree")
        ml = root_on_outgroup(parse_newick((tree_dir / "concat.treefile").read_text()), {outgroup})
        self._check_leaves(ml, core, "concatenated ML")
        self.write("tree.nwk", to_newick(ml))
        for ext in ("iqtree", "log", "treefile", "best_scheme.nex", "contree"):
            p = tree_dir / f"concat.{ext}"
            if p.exists():
                self.files[f"trees/concat.{ext}"] = sha256_bytes(p.read_bytes())

        names, dmat = k2p_matrix(seqs)
        nj = root_on_outgroup(neighbor_joining(names, dmat), {outgroup})
        self._check_leaves(nj, core, "NJ")
        self.write("tree_nj.nwk", to_newick(nj))

        per_gene = []
        for g in genes:
            p = tree_dir / "per_gene"
            p.mkdir(exist_ok=True)
            self.write(f"trees/per_gene/{g}.codon.fasta", write_fasta(aln_core[g][1]))
            run_iqtree(p / f"{g}.codon.fasta", p / g, outgroup)
            t = root_on_outgroup(parse_newick((p / f"{g}.treefile").read_text()), {outgroup})
            self._check_leaves(t, core, g)
            rep = parse_iqtree_report(p / f"{g}.iqtree")
            self.write(f"trees/per_gene/{g}.rooted.nwk", to_newick(t))
            per_gene.append({"gene": g, "newick": to_newick(t), "tree": to_json(t), "model": rep["best_model_bic"],
                             "log_likelihood": rep["log_likelihood"], "n_sites": rep["n_sites"],
                             "parsimony_informative": rep["parsimony_informative"],
                             "queries": self.queries(t, core, groups),
                             "rf_vs_concatenated": robinson_foulds(t, ml)})

        sseqs, sloci = concat(aln_sens, sens)
        sdir = self.out / "sensitivity"
        self.write("sensitivity/concatenated.codon.fasta", write_fasta(sseqs))
        write_partitions(sdir / "partitions.nex", sloci)
        self.files["sensitivity/partitions.nex"] = sha256_bytes((sdir / "partitions.nex").read_bytes())
        dugong = m.by_role("sensitivity")[0].accession
        run_iqtree(sdir / "concatenated.codon.fasta", sdir / "dugong", dugong, sdir / "partitions.nex")
        srep = parse_iqtree_report(sdir / "dugong.iqtree")
        st = root_on_outgroup(parse_newick((sdir / "dugong.treefile").read_text()), {dugong})
        self._check_leaves(st, sens, "dugong sensitivity")
        self.write("sensitivity/tree_dugong.nwk", to_newick(st))

        return {
            "concatenated": {
                "method": "Maximum likelihood (IQ-TREE 2), partitioned by gene, ModelFinder per partition (BIC)",
                "newick": to_newick(ml), "tree": to_json(ml), "outgroup": outgroup, "command": " ".join(cmd),
                "support": "SH-aLRT (1000 replicates) / ultrafast bootstrap (1000 replicates), in percent",
                "seed": IQTREE_SEED, "loci": loci, "n_columns": len(seqs[core[0]]), "gap_columns": gap_cols,
                "excluded_columns": "stop codons and incomplete terminal stops (not part of the codon alignment); no other columns removed",
                **report, "queries": self.queries(ml, core, groups),
            },
            "nj": {"method": "Neighbor-joining on Kimura 2-parameter distances (concatenated codon alignment)",
                   "newick": to_newick(nj), "tree": to_json(nj), "outgroup": outgroup, "support": "none computed",
                   "queries": self.queries(nj, core, groups), "rf_vs_ml": robinson_foulds(nj, ml),
                   "distance_matrix": {"names": names, "k2p": [[fmt(x) for x in row] for row in dmat]}},
            "per_gene": per_gene,
            "sensitivity_dugong": {"method": "As concatenated ML, mastodon replaced by dugong as the only outgroup",
                                   "newick": to_newick(st), "tree": to_json(st), "outgroup": dugong, **srep,
                                   "queries": self.queries(st, sens, groups),
                                   "rf_vs_ml_shared_taxa": robinson_foulds(st, ml)},
        }

    @staticmethod
    def _check_leaves(tree, accs: list[str], label: str) -> None:  # noqa: ANN001
        leaves = tree.leaves()
        if sorted(leaves) != sorted(accs) or len(set(leaves)) != len(leaves):
            raise RuntimeError(f"{label}: tree leaves {sorted(leaves)} != input {sorted(accs)}")

    @staticmethod
    def queries(tree, accs: list[str], groups: dict[str, str]) -> list[dict]:  # noqa: ANN001
        by = {}
        for a in accs:
            by.setdefault(groups[a], set()).add(a)
        qs = [("mammoth", ["mammoth"]), ("asian", ["asian"]), ("african", ["african"]),
              ("mammoth+asian", ["mammoth", "asian"]), ("mammoth+african", ["mammoth", "african"]),
              ("asian+african", ["asian", "african"]), ("elephantids", ["mammoth", "asian", "african"])]
        out = []
        for name, gs in qs:
            taxa = set().union(*(by.get(g, set()) for g in gs))
            if not taxa:
                continue
            node_support = None
            for n in tree.walk():
                if n.children and set(n.leaves()) == taxa:
                    from .phylo import parse_support
                    node_support = parse_support(n.label)
            out.append({"query": name, "taxa": sorted(taxa), "monophyletic": is_monophyletic(tree, taxa),
                        "support": node_support})
        return out

    # ------------------------------------------------------------------ bundle
    def bundle(self, record_rows, gene_rows, loci_status, genes, gene_summary, ident_rows, variant_rows, aa_rows,
               trees, ref_rec, core, extraction_problems, map_rows, fetch_log) -> dict:  # noqa: ANN001
        m = self.m
        features = []
        from .genes import canonical_gene
        for f in ref_rec.features:
            if f.type not in {"gene", "CDS", "tRNA", "rRNA", "D-loop", "misc_feature", "rep_origin"}:
                continue
            if f.type == "gene":
                continue
            name = f.qualifiers.get("gene", f.qualifiers.get("product", f.qualifiers.get("note", [f.type])))[0]
            parts = f.location.parts
            features.append({
                "type": f.type, "name": name,
                "gene": canonical_gene(f.qualifiers.get("gene", [""])[0], f.qualifiers.get("product", [""])[0]) if f.type == "CDS" else None,
                "product": f.qualifiers.get("product", [""])[0],
                "parts": [[int(p.start) + 1, int(p.end), int(p.strand or 1)] for p in parts],
                "strand": int(parts[0].strand or 1),
            })
        tools = {"python": platform.python_version(), "biopython": Bio.__version__, "mafft": mafft_version(),
                 "iqtree": iqtree_version(), "pipeline": __version__}
        params = {"genetic_code": m.genetic_code, "mafft_args": " ".join(MAFFT_ARGS), "iqtree_seed": IQTREE_SEED,
                  "iqtree_model": "MFP (ModelFinder, BIC)", "ufboot": 1000, "sh_alrt": 1000, "threads": 1,
                  "reference": m.reference, "primary_outgroup": m.primary_outgroup}
        input_hashes = {a: v["sha256"] for a, v in sorted(fetch_log.items())}
        run_id = "run-" + sha256_bytes(json.dumps({"inputs": input_hashes, "tools": tools, "params": params,
                                                   "manifest": sha256_bytes(self.manifest_path.read_bytes())},
                                                  sort_keys=True).encode())[:12]
        n_var = len(variant_rows)
        pipeline_nodes = [
            {"id": "ncbi", "label": "NCBI", "detail": "EFetch GenBank records, version-pinned and hashed",
             "inputs": len(m.records), "outputs": len(fetch_log), "status": "computed snapshot",
             "evidence": "records.tsv", "metrics": {"records_in_manifest": len(m.records),
                                                     "provenance_source_records": len(fetch_log) - len(m.records),
                                                     "analysis_records": len(core),
                                                     "excluded_duplicates": len(m.by_role("excluded_duplicate")),
                                                     "sensitivity_records": len(m.by_role("sensitivity"))}},
            {"id": "cds", "label": "CDS extraction", "detail": "13 protein-coding genes per record from GenBank features",
             "inputs": len(core) + len(m.by_role("sensitivity")), "outputs": len(gene_rows), "status": "computed snapshot",
             "evidence": "genes.tsv", "metrics": {
                 "cds_extracted": len(gene_rows),
                 "translation_matches_genbank": sum(1 for r in gene_rows if r["genbank_translation_check"] == "match"),
                 "incomplete_stops": sum(1 for r in gene_rows if r["stop_status"].startswith("incomplete")),
                 "cds_with_ambiguous_codons": sum(1 for r in gene_rows if r["ambiguous_codons"]),
                 "unassigned_or_duplicated": len(extraction_problems)}},
            {"id": "orthologs", "label": "Orthologs", "detail": "One CDS per canonical gene per record",
             "inputs": 13, "outputs": len(genes), "status": "computed snapshot", "evidence": "genes.tsv",
             "metrics": {"genes_included": len(genes), "genes_excluded": 13 - len(genes)}},
            {"id": "alignment", "label": "Alignment", "detail": "MAFFT L-INS-i on proteins, codons threaded back",
             "inputs": len(genes) * len(core), "outputs": len(genes), "status": "computed snapshot",
             "evidence": "alignments/", "metrics": {"aa_columns": sum(g["aa_columns"] for g in gene_summary),
                                                    "codon_alignment_columns": sum(g["nt_columns"] for g in gene_summary),
                                                    "aa_columns_with_gaps": sum(g["aa_gap_columns"] for g in gene_summary)}},
            {"id": "differences", "label": "Differences", "detail": "Variable sites, identities with explicit denominators",
             "inputs": len(genes), "outputs": n_var, "status": "computed snapshot", "evidence": "variants.tsv",
             "metrics": {"variable_nt_sites": n_var,
                         "variable_nt_sites_ingroup": sum(g["variable_nt_sites_ingroup"] for g in gene_summary),
                         "variable_aa_columns": len(aa_rows)}},
            {"id": "tree", "label": "Tree", "detail": "IQ-TREE ML, partitioned, UFBoot + SH-aLRT",
             "inputs": trees["concatenated"]["n_columns"], "outputs": 1, "status": "computed snapshot",
             "evidence": "tree.nwk", "metrics": {"sites": trees["concatenated"]["n_sites"],
                                                 "parsimony_informative": trees["concatenated"]["parsimony_informative"],
                                                 "log_likelihood": trees["concatenated"]["log_likelihood"]}},
        ]
        bundle = {
            "schema_version": SCHEMA_VERSION, "run_id": run_id,
            "generated_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "question": QUESTION, "tools": tools, "parameters": params,
            "reference": {"accession": m.reference, "length": len(ref_rec.seq), "coordinate_system":
                          "1-based inclusive (GenBank); internal computation 0-based half-open", "features": features},
            "records": record_rows, "genes_table": gene_rows, "loci_status": loci_status, "genes": genes,
            "gene_summary": gene_summary, "identity": ident_rows, "pipeline": pipeline_nodes,
            "trees": trees, "extraction_problems": extraction_problems,
            "aa_variants": aa_rows,
        }
        self.write_json("bundle/bundle.json", bundle)
        self.write_json("bundle/variants.json", {"columns": list(variant_rows[0]), "rows": [list(r.values()) for r in variant_rows]})
        # per-gene alignment bundles are written separately (lazy-loaded by the atlas)
        return bundle


def main(root: Path, publish_to: Path | None = None) -> Path:
    tmp = root / "artifacts" / "runs" / "_current"
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    run = Run(root, tmp, root / "config" / "specimens.toml", root / "data" / "raw" / "genbank")
    bundle = run.execute()
    final = root / "artifacts" / "runs" / bundle["run_id"]
    manifest = {"schema_version": SCHEMA_VERSION, "run_id": bundle["run_id"], "generated_utc": bundle["generated_utc"],
                "tools": bundle["tools"], "parameters": bundle["parameters"], "platform": f"{platform.system()} {platform.machine()}",
                "files": dict(sorted(run.files.items()))}
    (tmp / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if final.exists():
        shutil.rmtree(final)
    tmp.rename(final)
    (root / "artifacts" / "manifest.json").write_text(json.dumps(
        {"latest_run": bundle["run_id"], "path": f"runs/{bundle['run_id']}", **manifest}, indent=2) + "\n")
    if publish_to is not None:
        publish(final, publish_to)
    return final


def publish(run_dir: Path, dest: Path) -> None:
    """Copy the JSON bundle and downloadable artifacts into the web app's static data folder."""
    if dest.exists():
        shutil.rmtree(dest)
    shutil.copytree(run_dir / "bundle", dest)
    files = dest / "files"
    for rel in ["records.tsv", "genes.tsv", "gene_summary.tsv", "identity_matrix.tsv", "variants.tsv",
                "aa_variants.tsv", "coordinate_map.tsv", "tree.nwk", "tree_nj.nwk", "manifest.json",
                "sensitivity/tree_dugong.nwk", "trees/partitions.nex", "trees/concat.iqtree",
                "trees/concatenated.codon.fasta"]:
        src = run_dir / rel
        if src.exists():
            (files / Path(rel).parent).mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, files / rel)
    for sub in ["alignments", "trees/per_gene"]:
        for src in sorted((run_dir / sub).glob("*")):
            if src.suffix in {".fasta", ".nwk"}:
                (files / sub).mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, files / sub / src.name)
    index = [{"path": str(f.relative_to(files)), "bytes": f.stat().st_size, "sha256": sha256_bytes(f.read_bytes())}
             for f in sorted(files.rglob("*")) if f.is_file()]
    (files / "index.json").write_text(json.dumps(index, indent=1) + "\n")
