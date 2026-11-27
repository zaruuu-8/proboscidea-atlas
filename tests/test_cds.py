"""CDS extraction on SYNTHETIC GenBank-like records (not real sequences)."""

from Bio.Seq import Seq
from Bio.SeqFeature import BeforePosition, CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from proboscidea.cds import (
    extract_all_cds,
    extract_cds,
    to_display,
    transl_except_term_positions,
)
from proboscidea.genes import CANONICAL_GENES, canonical_gene


def make_record(seq: str, features: list[SeqFeature]) -> SeqRecord:
    rec = SeqRecord(Seq(seq), id="SYNTH.1", annotations={"molecule_type": "DNA", "topology": "circular"})
    rec.features = features
    return rec


def cds(loc, gene="COX1", **q) -> SeqFeature:  # noqa: ANN001
    quals = {"gene": [gene], "transl_table": ["2"], "codon_start": ["1"]}
    quals.update({k: [v] for k, v in q.items()})
    return SeqFeature(loc, type="CDS", qualifiers=quals)


def revcomp(s: str) -> str:
    return str(Seq(s).reverse_complement())


def test_forward_cds_positions_are_1_based_in_output():
    body = "ATGAAATAA"
    rec = make_record("GG" + body + "CC", [])
    c = extract_cds(cds(SimpleLocation(2, 11, strand=1)), rec)
    assert c.nt == body
    assert c.location == "3..11"
    assert c.positions0[0] == 2 and to_display(c.positions0[0]) == 3
    assert c.translation.protein == "MK"


def test_reverse_strand_cds_is_reverse_complemented_and_positions_descend():
    gene = "ATGCCCAAATAA"                     # M P K stop
    seq = "TT" + revcomp(gene) + "GG"
    rec = make_record(seq, [])
    c = extract_cds(cds(SimpleLocation(2, 14, strand=-1), gene="ND6"), rec)
    assert c.gene == "MT-ND6"
    assert c.nt == gene
    assert c.strand == -1
    assert c.location == "complement(3..14)"
    assert c.positions0[0] == 13 and c.positions0[-1] == 2   # transcription order
    # each position really holds the complement of the CDS base
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    assert all(comp[seq[p]] == b for p, b in zip(c.positions0, c.nt))


def test_join_across_circular_origin():
    # CDS starts 4 nt before the end of the circular sequence and continues at position 1.
    gene = "ATGAAACCCTAA"
    seq = gene[4:] + "GGGGGG" + gene[:4]
    n = len(seq)
    loc = CompoundLocation([SimpleLocation(n - 4, n, strand=1), SimpleLocation(0, 8, strand=1)])
    c = extract_cds(cds(loc), make_record(seq, []))
    assert c.nt == gene
    assert c.location == f"join({n - 3}..{n},1..8)"
    assert c.positions0[:5] == [n - 4, n - 3, n - 2, n - 1, 0]
    assert c.translation.protein == "MKP"


def test_codon_start_trims_leading_bases():
    rec = make_record("CATGAAATAA", [])
    c = extract_cds(cds(SimpleLocation(0, 10, strand=1), codon_start="2"), rec)
    assert c.nt == "ATGAAATAA"
    assert c.positions0[0] == 1


def test_partial_feature_flagged():
    rec = make_record("ATGAAATAA", [])
    c = extract_cds(cds(SimpleLocation(BeforePosition(0), 9, strand=1)), rec)
    assert c.partial_5 and "partial feature" in c.issues


def test_translation_qualifier_mismatch_flagged():
    rec = make_record("ATGAAATAA", [])
    c = extract_cds(cds(SimpleLocation(0, 9, strand=1), translation="MR"), rec)
    assert c.qualifier_check["status"] == "mismatch"
    assert any("translation differs" in i for i in c.issues)


def test_transl_except_positions_parsed():
    f = cds(SimpleLocation(0, 7, strand=1), transl_except="(pos:7,aa:TERM)")
    assert transl_except_term_positions(f) == {7}
    f2 = cds(SimpleLocation(0, 8, strand=1), transl_except="(pos:7..8,aa:TERM)")
    assert transl_except_term_positions(f2) == {7, 8}
    rec = make_record("ATGCCCG", [])
    c = extract_cds(f, rec)
    assert c.translation.stop_status == "transl_except:G" and not c.issues


def test_duplicate_and_unknown_genes_reported():
    rec = make_record("ATGAAATAAATGAAATAA", [
        cds(SimpleLocation(0, 9, strand=1), gene="COI"),
        cds(SimpleLocation(9, 18, strand=1), gene="cox1"),
        cds(SimpleLocation(9, 18, strand=1), gene="orfX"),
    ])
    found, problems = extract_all_cds(rec)
    assert list(found) == ["MT-CO1"]
    assert any("more than once" in p for p in problems)
    assert any("not assigned" in p for p in problems)


def test_gene_aliases():
    assert canonical_gene("COX1") == canonical_gene("COI") == canonical_gene("mt-co1") == "MT-CO1"
    assert canonical_gene("ND4L") == "MT-ND4L" and canonical_gene("ND4") == "MT-ND4"
    assert canonical_gene("CYTB") == canonical_gene("cob") == "MT-CYB"
    assert canonical_gene("ATPase6") == "MT-ATP6"
    assert canonical_gene(None, "cytochrome c oxidase subunit III") == "MT-CO3"
    assert canonical_gene("", "NADH dehydrogenase subunit 4L") == "MT-ND4L"
    assert canonical_gene("", "ATP synthase F0 subunit 8") == "MT-ATP8"
    assert canonical_gene("tRNA-Leu") is None
    assert len(CANONICAL_GENES) == 13
