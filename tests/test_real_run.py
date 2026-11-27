"""Integration checks of the latest REAL run against the cached GenBank records.

These tests read artifacts/manifest.json -> latest run directory. They are skipped if no run
exists yet (run `make analyze` first).
"""

import csv
import json
from pathlib import Path

import pytest
from Bio.Seq import Seq

from proboscidea.align import read_fasta
from proboscidea.cds import extract_all_cds
from proboscidea.compare import pairwise
from proboscidea.phylo import parse_newick
from proboscidea.records import load_manifest, read_genbank

ROOT = Path(__file__).resolve().parents[1]
INDEX = ROOT / "artifacts" / "manifest.json"
pytestmark = pytest.mark.skipif(not INDEX.exists(), reason="no analysis run yet")


@pytest.fixture(scope="module")
def run_dir() -> Path:
    return ROOT / "artifacts" / json.loads(INDEX.read_text())["path"]


@pytest.fixture(scope="module")
def manifest():
    return load_manifest(ROOT / "config" / "specimens.toml")


@pytest.fixture(scope="module")
def genomes(manifest):
    cache = ROOT / "data" / "raw" / "genbank"
    return {r.accession: read_genbank(cache / f"{r.accession}.gb") for r in manifest.records}


def read_tsv(p: Path) -> list[dict]:
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def base_at(genomes, acc: str, pos1: int, strand: int) -> str:  # noqa: ANN001
    b = str(genomes[acc].seq[pos1 - 1]).upper()
    return str(Seq(b).complement()) if strand == -1 else b


def test_every_translation_matches_genbank_qualifier(manifest, genomes):
    n = 0
    for r in manifest.by_role("analysis", "sensitivity"):
        found, problems = extract_all_cds(genomes[r.accession])
        assert not problems
        assert len(found) == 13
        for c in found.values():
            qual = next(f for f in genomes[r.accession].features
                        if f.type == "CDS" and f.qualifiers.get("protein_id", [""])[0] == c.protein_id)
            assert c.translation.protein == qual.qualifiers["translation"][0], (r.accession, c.gene)
            n += 1
    assert n == 13 * 8


def test_known_cds_spot_checks(genomes):
    """Hand-verified against the NCBI record pages (see SOURCES.md)."""
    f = extract_all_cds(genomes["NC_007596.2"])[0]
    assert f["MT-ND6"].location == "complement(13545..14072)" and f["MT-ND6"].strand == -1
    assert f["MT-CO1"].translation.protein.startswith("M")
    asian = extract_all_cds(genomes["EF588275.2"])[0]
    assert asian["MT-ND1"].nt[900:903] == "TGY" and asian["MT-ND1"].translation.protein[300] == "C"
    afr = extract_all_cds(genomes["NC_000934.1"])[0]
    assert afr["MT-ND3"].translation.stop_status == "transl_except:G"


def test_duplicate_specimen_detected_and_not_used(run_dir):
    rows = {r["accession"]: r for r in read_tsv(run_dir / "records.tsv")}
    assert rows["NC_005129.2"]["identical_to"] == "DQ316068.1"
    assert rows["DQ316068.1"]["role"] == "excluded_duplicate"
    for acc in ("NC_007596.2", "NC_005129.2", "NC_000934.1"):
        assert rows[acc]["derived_from_identical"] == "True"
    used = [r for r in rows.values() if r["role"] in {"analysis", "sensitivity"}]
    assert len({r["specimen_id"] for r in used}) == len(used)
    assert len({r["sha256"] for r in used}) == len(used)


def test_coordinate_map_round_trips_to_raw_genomes(run_dir, genomes):
    rows = read_tsv(run_dir / "coordinate_map.tsv")
    assert rows
    for r in rows:
        strand = int(r["strand"])
        bases = "".join(base_at(genomes, r["accession"], int(r[k]), strand) for k in ("g1", "g2", "g3"))
        assert bases == r["codon"], r


def test_every_variant_round_trips_to_alignment_and_reference(run_dir, genomes, manifest):
    variants = read_tsv(run_dir / "variants.tsv")
    alns = {g: read_fasta((run_dir / "alignments" / f"{g}.codon.fasta").read_text())
            for g in {v["gene"] for v in variants}}
    ref = manifest.reference
    assert len(variants) > 0
    for v in variants:
        col = int(v["nt_col"])
        aln = alns[v["gene"]]
        assert int(v["codon_col"]) == (col - 1) // 3 + 1 and int(v["codon_pos"]) == (col - 1) % 3 + 1
        for acc in aln:
            assert aln[acc][col - 1] == v[f"base:{acc}"]
        assert len({aln[a][col - 1] for a in aln if aln[a][col - 1] in "ACGT"}) >= 2
        if v["ref_pos"]:
            assert base_at(genomes, ref, int(v["ref_pos"]), int(v["ref_strand"])) == v["ref_base"]


def test_identity_tsv_recomputes_from_alignments(run_dir):
    rows = read_tsv(run_dir / "identity_matrix.tsv")
    checked = 0
    for r in rows:
        if r["scope"] == "concatenated":
            continue
        kind = "aa" if r["level"] == "aa" else "codon"
        aln = read_fasta((run_dir / "alignments" / f"{r['scope']}.{kind}.fasta").read_text())
        s = pairwise(aln[r["a"]], aln[r["b"]], r["level"])
        assert s.n_compared == int(r["n_compared"]) and s.n_identical == int(r["n_identical"])
        assert s.n_gap == int(r["n_gap"]) and s.n_ambiguous == int(r["n_ambiguous"])
        checked += 1
    assert checked == 13 * 21 * 2


def test_tree_leaves_match_records_and_supports_come_from_iqtree(run_dir, manifest):
    core = sorted(r.accession for r in manifest.by_role("analysis"))
    for name in ("tree.nwk", "tree_nj.nwk"):
        t = parse_newick((run_dir / name).read_text())
        assert sorted(t.leaves()) == core
    ml = parse_newick((run_dir / "tree.nwk").read_text())
    raw = parse_newick((run_dir / "trees" / "concat.treefile").read_text())
    labels = sorted(n.label for n in ml.walk() if n.label)
    raw_labels = sorted(n.label for n in raw.walk() if n.label)
    assert labels == raw_labels and labels                      # supports are IQ-TREE's, unmodified
    bundle = json.loads((run_dir / "bundle" / "bundle.json").read_text())
    assert bundle["trees"]["concatenated"]["newick"] == (run_dir / "tree.nwk").read_text()


def test_bundle_matches_tsv(run_dir):
    bundle = json.loads((run_dir / "bundle" / "bundle.json").read_text())
    tsv_rows = read_tsv(run_dir / "identity_matrix.tsv")
    assert len(bundle["identity"]) == len(tsv_rows)
    for b, t in zip(bundle["identity"], tsv_rows):
        assert b["n_compared"] == int(t["n_compared"])
        assert (b["identity"] is None and t["identity"] == "") or b["identity"] == pytest.approx(float(t["identity"]))
    manifest = json.loads((run_dir / "manifest.json").read_text())
    for rel, digest in manifest["files"].items():
        import hashlib
        assert hashlib.sha256((run_dir / rel).read_bytes()).hexdigest() == digest, rel
