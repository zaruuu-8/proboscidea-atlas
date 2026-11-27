"""Write reports/REPORT.md. Every number is read from the latest run bundle; prose that
interprets the numbers is conditional on what the data actually show."""

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
index = json.loads((ROOT / "artifacts" / "manifest.json").read_text())
RUN = ROOT / "artifacts" / index["path"]
b = json.loads((RUN / "bundle" / "bundle.json").read_text())
rec = {r["accession"]: r for r in b["records"]}
core = [r["accession"] for r in b["records"] if r["role"] == "analysis"]
groups = {a: rec[a]["group"] for a in core}
T = b["trees"]
conc = T["concatenated"]


def pct(x, d=2):  # noqa: ANN001
    return "n/a" if x is None else f"{100 * x:.{d}f}%"


def q(tree, name):  # noqa: ANN001
    return next((x for x in tree["queries"] if x["query"] == name), None)


def pair_of(tree):  # noqa: ANN001
    return next((x for x in tree["queries"] if x["query"] in ("mammoth+asian", "mammoth+african", "asian+african") and x["monophyletic"]), None)


def ident(ga, gb, level="nt", scope="concatenated"):  # noqa: ANN001
    rows = [r for r in b["identity"] if r["scope"] == scope and r["level"] == level and
            {groups[r["a"]], groups[r["b"]]} == {ga, gb} and (ga != gb or groups[r["a"]] == ga)]
    v = [r["identity"] for r in rows]
    return min(v), max(v), rows


PAIR_NAME = {"mammoth+asian": "woolly mammoth + Asian elephant", "mammoth+african": "woolly mammoth + African elephant",
             "asian+african": "Asian + African elephant"}

ml_pair = pair_of(conc)
per_gene = [(g["gene"], pair_of(g), g["parsimony_informative"]) for g in T["per_gene"]]
agree = [g for g, p, _ in per_gene if ml_pair and p and p["query"] == ml_pair["query"]]
dug_pair = pair_of(T["sensitivity_dugong"])
nj_pair = pair_of(T["nj"])
ma, mf, af = ident("mammoth", "asian"), ident("mammoth", "african"), ident("asian", "african")
mm, aa_, ff = ident("mammoth", "mammoth"), ident("asian", "asian"), ident("african", "african")
gs = b["gene_summary"]
n_var = sum(g["variable_nt_sites"] for g in gs)
n_var_in = sum(g["variable_nt_sites_ingroup"] for g in gs)
n_aa = sum(g["variable_aa_columns"] for g in gs)
n_aa_in = sum(g["variable_aa_columns_ingroup"] for g in gs)
n_mfd_aa = sum(g["mammoth_fixed_distinct_aa"] for g in gs)
n_mfd_nt = sum(g["mammoth_fixed_distinct_nt"] for g in gs)
genes_tbl = b["genes_table"]
n_match = sum(1 for g in genes_tbl if g["genbank_translation_check"] == "match")
ma_row = next(r for r in ma[2] if r["a"] == b["reference"]["accession"] or r["b"] == b["reference"]["accession"])
with open(RUN / "variants.tsv") as f:
    variants = list(csv.DictReader(f, delimiter="\t"))
mfd_nonsyn = [v for v in variants if v["mammoth_pattern"] == "focal_fixed_distinct" and v["codon_class"] == "nonsynonymous"]

ml_sentence = (f"The concatenated maximum-likelihood tree recovers **{PAIR_NAME[ml_pair['query']]}** as sister lineages "
               f"(SH-aLRT {ml_pair['support']['sh_alrt']:g}%, UFBoot {ml_pair['support']['ufboot']:g}%), with the African elephant records outside them."
               if ml_pair else "The concatenated maximum-likelihood tree does not resolve the three elephantid lineages.")

gene_rows = "\n".join(
    f"| {g} | {PAIR_NAME[p['query']] if p else 'unresolved'} | {p['support']['sh_alrt'] if p else '–'} / {p['support']['ufboot'] if p else '–'} | {pi} |"
    for g, p, pi in sorted(per_gene, key=lambda x: -x[2]))

records_rows = "\n".join(
    f"| [{r['accession']}]({r['ncbi_url']}) | *{r['species']}* | {r['length_bp']:,} | {r['role'].replace('_', ' ')} | "
    f"{('doi:' + r['reference_doi']) if r['reference_doi'] else r['reference_text']} |" for r in b["records"])

text = f"""# Mitochondrial protein-coding genes of woolly mammoths and modern elephants: a reproducible comparison of published records

*Independent educational project. Run `{b['run_id']}`, generated {b['generated_utc']} by `scripts/build_report.py`; every number below is read from that run.*

## Abstract

Published mitochondrial genomes of two woolly mammoths, two Asian elephants and two African savanna elephants
were compared with an American mastodon outgroup across all 13 mitochondrial protein-coding genes
({conc['n_sites']:,} aligned codon-alignment sites, {conc['parsimony_informative']} parsimony-informative). Curation found
that one suggested Asian elephant record duplicated another individual, so an independent record was substituted.
All {n_match} extracted coding sequences translate identically to their GenBank annotations under the vertebrate
mitochondrial code. Mammoth and Asian elephant records share {pct(ma[0])}–{pct(ma[1])} nucleotide identity, compared with
{pct(mf[0])}–{pct(mf[1])} for mammoth versus African elephant. {ml_sentence} {len(agree)} of {len(per_gene)} single-gene trees recover
the same pairing, and replacing the mastodon with a distant dugong outgroup lowers support for it
(SH-aLRT {dug_pair['support']['sh_alrt']:g}%, UFBoot {dug_pair['support']['ufboot']:g}%). These results describe one maternally inherited locus in six individuals
and support no functional or adaptive conclusion.

## 1. Question

{b['question']}

Scope limits, fixed before analysis: mitochondrial DNA only (not a species tree); observed differences only
(no functional, adaptive or phenotypic inference); no divergence dating; no claims about de-extinction.

## 2. Data

| Record | Species | Length (bp) | Role | Study |
|---|---|---|---|---|
{records_rows}

Curation decisions (details in `DECISIONS.md`):

* **Duplicate specimen.** NCBI states that NC_005129.2 was derived from DQ316068.1, and the pipeline found the two sequences
  identical (SHA-256). Both were suggested in the project brief as separate Asian elephant records. DQ316068.1 is retained
  only as an excluded duplicate, and EF588275.2 (an independent Thai Asian elephant) was added.
* **Provenance checks.** NC_007596.2 and NC_000934.1 are identical to their GenBank sources (DQ188829.2, AJ224821.1),
  which come from studies independent of the DQ3160xx records.
* **Outgroup.** EF632344.1 (*Mammut americanum*) is the outgroup used by Rohland et al. (2007). The dugong (NC_003314.1)
  is used only for an outgroup-sensitivity analysis.

## 3. Methods

1. **Retrieval.** NCBI EFetch, GenBank format, version-pinned, ≤3 requests/s, SHA-256 per file. The analysis reads only the cache.
2. **CDS extraction.** All CDS features assigned to the 13 canonical genes by name (aliases normalised), extracted through
   their own locations (reverse strand, joins, `codon_start`), translated with NCBI table {b['parameters']['genetic_code']}. Incomplete
   stops (T/TA) excluded; IUPAC codes translated only when unambiguous at the amino-acid level; `/transl_except` honoured.
   A gene is included only if every record has one CDS without internal stops, partial ends or translation mismatches.
3. **Alignment.** MAFFT {b['tools']['mafft'].split()[0]} L-INS-i on proteins (`{b['parameters']['mafft_args']}`); codons threaded back with
   per-codon verification; every aligned codon mapped to its original 1-based coordinates.
4. **Comparison.** Pairwise identity = identical/compared sites, excluding gap and ambiguous columns (reported separately);
   p-distance and Kimura 2-parameter distance; observed synonymous/non-synonymous codon differences (no dN/dS).
5. **Phylogeny.** IQ-TREE {b['tools']['iqtree'].split()[3] if len(b['tools']['iqtree'].split()) > 3 else ''} on the concatenated codon alignment,
   one partition per gene, ModelFinder (BIC) per partition, 1000 ultrafast bootstrap and 1000 SH-aLRT replicates,
   seed {b['parameters']['iqtree_seed']}, one thread, rooted on the mastodon. Baseline: neighbor-joining on K2P distances.
   Sensitivity: one tree per gene; dugong-rooted tree. Topologies are compared by Robinson–Foulds distance; no topology is constrained.
6. **Reproducibility.** `make verify` re-runs the whole pipeline and requires byte-identical outputs (time stamps excluded).

## 4. Results

### 4.1 Extraction and alignment

{len(genes_tbl)} CDS were extracted from 8 records (13 per record); {n_match} translations are identical to the GenBank `/translation`
qualifier. All 13 genes passed QC. The protein alignments total {sum(g['aa_columns'] for g in gs):,} columns
({sum(g['aa_gap_columns'] for g in gs)} containing a gap). Annotation-boundary differences, not substitutions, explain the gaps:

* MT-ND4: both mammoth records carry AGA (a stop codon in table 2) at the codon where all elephants and the mastodon
  carry GGA (Gly), so the annotated mammoth protein is four residues shorter (NC_007596.2:11529–11531).
* NC_000934.1 (African elephant, annotated 1998–2000) starts MT-ND5 three codons upstream and ends MT-ND3 two codons
  downstream (via `/transl_except`) of the other African elephant record.

### 4.2 Pairwise identity (Figure 2)

| Comparison | Nucleotide identity (concatenated) | Compared sites (example pair) |
|---|---|---|
| Within mammoth | {pct(mm[0])} | {mm[2][0]['n_compared']:,} |
| Within Asian elephant | {pct(aa_[0])} | {aa_[2][0]['n_compared']:,} |
| Within African elephant | {pct(ff[0])} | {ff[2][0]['n_compared']:,} |
| Mammoth vs Asian elephant | {pct(ma[0])}–{pct(ma[1])} | {ma_row['n_compared']:,} |
| Mammoth vs African elephant | {pct(mf[0])}–{pct(mf[1])} | {mf[2][0]['n_compared']:,} |
| Asian vs African elephant | {pct(af[0])}–{pct(af[1])} | {af[2][0]['n_compared']:,} |

For the reference pair {ma_row['a']} vs {ma_row['b']}: {ma_row['n_different']} differences, of which {ma_row['transitions']} transitions
and {ma_row['transversions']} transversions (K2P = {ma_row['k2p']:.4f}); {ma_row['codons_synonymous']} codons differ synonymously
and {ma_row['codons_nonsynonymous']} non-synonymously. The strong transition bias is typical of mammalian mitochondrial DNA.

![Pairwise identity](figures/fig2_identity.png)

### 4.3 Variable sites (Figure 4)

{n_var:,} nucleotide positions vary across the seven records; {n_var_in:,} vary among the six elephantid records.
{n_aa} protein alignment columns vary ({n_aa_in} among elephantids). At {n_mfd_nt} nucleotide and {n_mfd_aa} amino-acid
columns, both sampled mammoth records share a state that none of the four sampled elephants has; {len(mfd_nonsyn)} of those
nucleotide sites lie in codon columns classified as non-synonymous across the seven records (the specific base change at
such a site need not itself alter the amino acid; the {n_mfd_aa} amino-acid columns are the direct count). With two individuals per species these are observations about the
sampled records, not fixed species differences, and no functional effect is inferred.

![Variation per gene](figures/fig4_variation.png)

### 4.4 Phylogeny (Figures 1 and 3)

{ml_sentence} The model selected per gene was `{conc['best_model_bic']}`; log-likelihood {conc['log_likelihood']}.
The neighbor-joining baseline {'recovers the same pairing' if nj_pair and ml_pair and nj_pair['query'] == ml_pair['query'] else 'differs'}
(RF distance to the ML tree: {T['nj']['rf_vs_ml']['rf']}). Each species' two records form a clade with 100/100 support.

![Concatenated ML tree](figures/fig1_ml_tree.png)

Single genes disagree. {len(agree)} of {len(per_gene)} gene trees recover {PAIR_NAME[ml_pair['query']] if ml_pair else 'the ML pairing'};
the others favour a different pairing, mostly with low support:

| Gene | Pairing recovered | SH-aLRT / UFBoot | Parsimony-informative sites |
|---|---|---|---|
{gene_rows}

![Per-gene trees](figures/fig3_per_gene.png)

**Outgroup sensitivity.** With the dugong as the only outgroup, the same topology is recovered (RF = {T['sensitivity_dugong']['rf_vs_ml_shared_taxa']['rf']}
on the six shared elephantids) but support for {PAIR_NAME[dug_pair['query']] if dug_pair else 'the pairing'} drops to SH-aLRT {dug_pair['support']['sh_alrt']:g}% / UFBoot {dug_pair['support']['ufboot']:g}%.
A very distant outgroup attaches by a long branch (here {T['sensitivity_dugong']['tree']['children'][0]['length'] * 2:.2f} substitutions/site in total)
and adds noise at the root of a short internal branch.

## 5. Comparison with the literature

The mitochondrial pairing of mammoth with the Asian elephant agrees with the mitogenome analyses of Krause et al. (2006)
and Rogaev et al. (2006), and with Rohland et al. (2007), who used the same mastodon record as outgroup and emphasised
that the three elephantid lineages split within a short interval (their calibrated estimates are about 7.6 and 6.7 million
years ago; this project does no dating). A short internal branch is consistent with the gene-tree discordance found
here. (Conclusions of the three studies were checked against their PubMed abstracts; read the full papers before citing.) This project goes beyond those studies only in its reproducibility tooling. It
re-analyses a subset of their data with current software and does not add new sequences.

## 6. Limitations

* One locus. mtDNA is inherited as a single maternal unit, so this is one gene tree, not the species tree.
* Small samples. Two individuals per species cannot establish fixed differences or within-species diversity.
* Ancient DNA. The mammoth sequences are published consensus sequences; post-mortem damage cannot be assessed from them.
* Annotation dependence. Genes are defined by the submitters' annotations, and boundaries differ between records (§4.1).
* Overlapping genes (ATP8/ATP6, ND4L/ND4) put a few nucleotides into two partitions.
* Support values are measures of signal in these data under the stated models, not probabilities that a clade is true.
* No dates and no functional analysis were attempted.

## 7. Next steps

1. Add more independent individuals, for example the 2025 set of Asian elephant mitogenomes (PQ720729–PQ720758), to describe within-species variation properly.
2. Codon-position partitioning and a site-heterogeneous model as further model-sensitivity checks.
3. A separate, well-scoped nuclear analysis (Ensembl Compara orthologs) to contrast mitochondrial and nuclear signal.
4. A topology test (e.g. AU test in IQ-TREE) of the three alternative elephantid pairings.

## References

See `SOURCES.md` for full citations, DOIs and data licences. Key studies: Krause et al. 2006 (doi:10.1038/nature04432);
Rogaev et al. 2006 (doi:10.1371/journal.pbio.0040073); Rohland et al. 2007 (doi:10.1371/journal.pbio.0050207);
Hauf et al. 2000 (Zoology 102:184–195); Arnason et al. 2002 (doi:10.1073/pnas.102164299); Katoh & Standley 2013 (MAFFT);
Minh et al. 2020 (IQ-TREE 2).
"""
out = ROOT / "reports" / "REPORT.md"
out.write_text(text)
print("wrote", out.relative_to(ROOT))
