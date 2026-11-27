"""Mitochondrial translation. All sequences here are SYNTHETIC test fixtures, not real genes."""

import pytest

from proboscidea.translate import GeneticCode, compare_to_qualifier, translate_cds

T2 = GeneticCode.from_ncbi(2)
T1 = GeneticCode.from_ncbi(1)


@pytest.mark.parametrize("codon,vert_mito,standard", [
    ("ATA", "M", "I"),   # Ile in the standard code, Met in vertebrate mitochondria
    ("TGA", "W", "*"),   # stop in the standard code, Trp in vertebrate mitochondria
    ("AGA", "*", "R"),   # Arg in the standard code, stop in vertebrate mitochondria
    ("AGG", "*", "R"),
    ("TAA", "*", "*"),
    ("ATG", "M", "M"),
])
def test_table2_differs_from_standard(codon, vert_mito, standard):
    assert T2.codon(codon) == vert_mito
    assert T1.codon(codon) == standard


def test_ambiguity_resolved_only_when_all_resolutions_agree():
    assert T2.codon("TGY") == "C"     # TGC/TGT -> Cys (seen in EF588275.2 MT-ND1)
    assert T2.codon("CTN") == "L"     # fourfold-degenerate
    assert T2.codon("YTR") == "L"     # CTA CTG TTA TTG -> all Leu
    assert T2.codon("ATR") == "M"     # ATA ATG -> Met in table 2 (would be I/M = X in table 1)
    assert T1.codon("ATR") == "X"
    assert T2.codon("NNN") == "X"
    assert T2.codon("AT-") == "X"


def test_alternative_start_codon_rendered_as_met_only_at_position_one():
    tr = translate_cds("ATT" + "ATT" + "TAA")
    assert tr.protein == "MI"
    assert tr.start_codon == "ATT" and tr.start_is_canonical_start
    assert tr.stop_status == "complete:TAA"


def test_complete_stop_removed_and_sense_nt_excludes_it():
    tr = translate_cds("ATGAAATGAAGG")       # M K W stop(AGG)
    assert tr.protein == "MKW"
    assert tr.sense_nt == "ATGAAATGA"
    assert tr.stop_status == "complete:AGG"


@pytest.mark.parametrize("tail,status", [("T", "incomplete:T"), ("TA", "incomplete:TA")])
def test_incomplete_stop_completed_by_polyadenylation(tail, status):
    tr = translate_cds("ATGCCC" + tail)
    assert tr.protein == "MP"
    assert tr.stop_status == status
    assert len(tr.sense_nt) == 6
    assert tr.ok


def test_unexplained_trailing_bases_are_flagged():
    tr = translate_cds("ATGCCCG")
    assert tr.stop_status == "unexpected_trailing:G"
    assert not tr.ok


def test_transl_except_declared_stop_is_accepted():
    tr = translate_cds("ATGCCCG", annotated_terminal_stop=True)
    assert tr.stop_status == "transl_except:G"
    assert tr.ok


def test_internal_stop_detected():
    tr = translate_cds("ATGAGACCCTAA")      # AGA is an internal stop in table 2
    assert tr.internal_stops == [2]
    assert not tr.ok


def test_ambiguous_codons_counted_even_when_resolvable():
    tr = translate_cds("ATGTGYTAA")
    assert tr.protein == "MC"
    assert tr.ambiguous_codons == 1


def test_compare_to_qualifier():
    assert compare_to_qualifier("MKV", "MKV")["status"] == "match"
    assert compare_to_qualifier("MKV", "MRV") == {"status": "mismatch", "mismatches": [2]}
    assert compare_to_qualifier("MKV", "MK")["status"] == "length_mismatch"
    assert compare_to_qualifier("MKV", None)["status"] == "no_qualifier"
