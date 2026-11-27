"""Identity/distance arithmetic and codon back-translation on hand-made SYNTHETIC alignments."""

import math
import shutil

import pytest

from proboscidea.align import (
    align_proteins,
    backtranslate,
    coordinate_map,
    read_fasta,
    write_fasta,
)
from proboscidea.compare import (
    codon_difference_class,
    codon_pair_counts,
    describe_pattern,
    kimura_2p,
    pairwise,
    variant_sites,
)
from proboscidea.translate import GeneticCode

T2 = GeneticCode.from_ncbi(2)


def test_identity_denominator_excludes_gaps_and_ambiguity():
    #       col: 1 2 3 4 5 6 7 8
    a = "ACGT-ANA"
    b = "ACGA-T-A"
    s = pairwise(a, b, "nt")
    # compared: cols 1,2,3,4,6,8 (col5 both gap, col7 N/gap -> gap)
    assert s.n_both_gap == 1
    assert s.n_gap == 1
    assert s.n_ambiguous == 0
    assert s.n_compared == 6
    assert s.n_identical == 4
    assert s.identity == pytest.approx(4 / 6)
    assert s.transitions == 0 and s.transversions == 2   # T<->A, A<->T


def test_ambiguous_symbol_counted_separately():
    s = pairwise("ACNT", "ACGT", "nt")
    assert (s.n_compared, s.n_ambiguous, s.n_identical) == (3, 1, 3)


def test_all_gap_and_no_comparable_site_gives_undefined_identity():
    s = pairwise("----", "----", "nt")
    assert s.n_compared == 0 and s.identity is None and s.p_distance is None and s.k2p is None
    s2 = pairwise("AC--", "--GT", "nt")
    assert s2.n_compared == 0 and s2.n_gap == 4 and s2.identity is None


def test_protein_identity():
    # cols: M/M same, K/R diff, V/V same, A/X ambiguous, L/L same, -/W gap
    s = pairwise("MKVAL-", "MRVXLW", "aa")
    assert (s.n_compared, s.n_identical, s.n_gap, s.n_ambiguous) == (4, 3, 1, 1)
    # an X opposite a gap is a gap column (indel), not an ambiguity
    assert pairwise("M-", "MX", "aa").n_gap == 1


def test_k2p_matches_hand_calculation():
    # 10 sites, 2 transitions, 1 transversion: P=0.2, Q=0.1
    d = kimura_2p(2, 1, 10)
    expected = -0.5 * math.log(1 - 2 * 0.2 - 0.1) - 0.25 * math.log(1 - 2 * 0.1)
    assert d == pytest.approx(expected)
    assert kimura_2p(0, 0, 10) == 0
    assert kimura_2p(5, 3, 10) is None    # saturated: log argument <= 0
    assert kimura_2p(0, 0, 0) is None


def test_unequal_lengths_rejected():
    with pytest.raises(ValueError):
        pairwise("ACG", "AC", "nt")


def test_codon_classes_use_table2():
    assert codon_difference_class("TGA", "TGG", T2) == "synonymous"      # both Trp in table 2
    assert codon_difference_class("ATA", "ATG", T2) == "synonymous"      # both Met in table 2
    assert codon_difference_class("ATA", "ATT", T2) == "nonsynonymous"   # Met vs Ile
    assert codon_difference_class("AT-", "ATT", T2) is None
    assert codon_pair_counts("ATAATT---", "ATGATC---", T2) == {
        "identical": 0, "synonymous": 2, "nonsynonymous": 0, "not_comparable": 0, "both_gap": 1}


def test_backtranslate_threads_codons_and_checks_them():
    prot = {"x": "M-KW", "y": "MPKW"}
    nt = {"x": "ATAAAATGA", "y": "ATGCCCAAATGG"}
    out = backtranslate(prot, nt)
    assert out == {"x": "ATA---AAATGA", "y": "ATGCCCAAATGG"}
    with pytest.raises(ValueError):
        backtranslate({"x": "MRW"}, {"x": "ATAAAATGA"})          # AAA is K, not R
    with pytest.raises(ValueError):
        backtranslate({"x": "MK"}, {"x": "ATAAAATGA"})           # length mismatch


def test_coordinate_map_reverse_strand_and_gaps():
    prot = {"x": "M-K", "y": "MPK"}
    caln = {"x": "ATG---AAA", "y": "ATGCCCAAA"}
    pos = {"x": [20, 19, 18, 17, 16, 15], "y": list(range(100, 109))}
    rows = coordinate_map("G", prot, caln, pos, {"x": -1, "y": 1})
    x = [r for r in rows if r.accession == "x"]
    assert [(r.aln_codon_col, r.residue_index, r.g1, r.g3) for r in x] == [(1, 1, 21, 19), (3, 2, 18, 16)]
    assert len([r for r in rows if r.accession == "y"]) == 3


def test_variant_sites_classification_and_pattern():
    caln = {"m1": "ATGAAA", "m2": "ATGAAA", "e1": "ATGAAG", "e2": "ATACGA"}
    prot = {k: "".join(T2.codon(v[i:i + 3]) for i in range(0, 6, 3)) for k, v in caln.items()}
    groups = {"m1": "mammoth", "m2": "mammoth", "e1": "asian", "e2": "african"}
    sites = variant_sites("G", caln, prot, groups, set(groups), T2)
    cols = {s.nt_col: s for s in sites}
    assert set(cols) == {3, 4, 5, 6}
    assert cols[3].codon_class == "synonymous"            # ATG/ATA both Met
    assert cols[5].codon_class == "nonsynonymous"         # AAA(K) vs CGA(R)
    assert cols[3].pattern == "shared_with_contrast"
    assert describe_pattern({"mammoth": ["A"], "asian": ["G"], "african": ["G"]}, "mammoth", ("asian", "african")) == "focal_fixed_distinct"
    assert describe_pattern({"mammoth": ["A", "G"], "asian": ["G"]}, "mammoth", ("asian",)) == "focal_polymorphic"


def test_fasta_roundtrip_and_duplicates():
    seqs = {"a": "ACGT" * 20, "b": "TT"}
    assert read_fasta(write_fasta(seqs)) == seqs
    with pytest.raises(ValueError):
        read_fasta(">a\nAC\n>a\nGT\n")


@pytest.mark.skipif(shutil.which("mafft") is None, reason="MAFFT not installed")
def test_mafft_preserves_order_and_sequences():
    prot = {"s1": "MKVLAAGIW", "s2": "MKVLGIW", "s3": "MRVLAAGIW"}
    aln = align_proteins(prot)
    assert list(aln) == list(prot)
    assert {k: v.replace("-", "") for k, v in aln.items()} == prot
    assert len({len(v) for v in aln.values()}) == 1
