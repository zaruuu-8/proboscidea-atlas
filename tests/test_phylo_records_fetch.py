"""Newick handling, NJ, manifest validation and fetch failure modes (all SYNTHETIC inputs)."""

import io
import urllib.error
from pathlib import Path

import pytest

from proboscidea.fetch import FetchError, fetch_all, validate_genbank_text, verify_cache
from proboscidea.phylo import (
    is_monophyletic,
    neighbor_joining,
    parse_newick,
    parse_support,
    robinson_foulds,
    root_on_outgroup,
    splits,
    to_newick,
)
from proboscidea.records import (
    Manifest,
    ManifestError,
    ManifestRecord,
    RecordQC,
    find_duplicate_sequences,
    validate_manifest,
)

# ------------------------------------------------------------------ Newick


def test_newick_parse_lengths_supports_and_roundtrip():
    t = parse_newick("((A:0.1,B:0.2)95.2/99:0.05,'C d':0.3,E:1e-05);")
    assert t.leaves() == ["A", "B", "C d", "E"]
    assert t.children[0].label == "95.2/99"
    assert parse_support(t.children[0].label) == {"sh_alrt": 95.2, "ufboot": 99.0}
    assert t.children[2].length == pytest.approx(1e-05)
    assert parse_newick(to_newick(t)).leaves() == t.leaves()


@pytest.mark.parametrize("bad", ["(A,B", "(A,B);x", "(A,B)"])
def test_newick_rejects_malformed(bad):
    with pytest.raises((ValueError, IndexError)):
        parse_newick(bad)


def test_rooting_on_outgroup_of_trifurcating_tree():
    t = parse_newick("((A:1,B:1)90/95:0.5,C:1,O:2);")
    r = root_on_outgroup(t, {"O"})
    assert len(r.children) == 2
    assert is_monophyletic(r, {"A", "B", "C"})
    assert is_monophyletic(r, {"A", "B"})
    assert sum(c.length for c in r.children) == pytest.approx(2)   # outgroup edge split, total preserved


def test_rooting_when_outgroup_is_nested():
    t = parse_newick("((A:1,O:1):0.5,B:1,C:1);")
    r = root_on_outgroup(t, {"O"})
    assert sorted(r.leaves()) == ["A", "B", "C", "O"]
    assert any(c.leaves() == ["O"] for c in r.children)
    assert is_monophyletic(r, {"A", "B", "C"})


def test_robinson_foulds():
    a = parse_newick("((A,B),(C,D),E);")
    b = parse_newick("((A,C),(B,D),E);")
    assert robinson_foulds(a, a)["rf"] == 0
    assert robinson_foulds(a, b)["rf"] == 4
    assert len(splits(a)) == 2


def test_neighbor_joining_recovers_additive_tree():
    # Additive distances from the tree ((A:2,B:3):3,C:4,D:5) -- textbook check.
    names = ["A", "B", "C", "D"]
    d = [[0, 5, 9, 10], [5, 0, 10, 11], [9, 10, 0, 9], [10, 11, 9, 0]]
    t = neighbor_joining(names, d)
    assert splits(t) == {frozenset({"C", "D"})} or splits(t) == {frozenset({"A", "B"})}
    lengths = {n.name: n.length for n in t.walk() if n.is_leaf}
    assert lengths == pytest.approx({"A": 2, "B": 3, "C": 4, "D": 5})

# ------------------------------------------------------------------ manifest


def rec(acc, spec, role="analysis", group="mammoth"):  # noqa: ANN001
    return ManifestRecord(acc, "Sp", "sp", group, role, spec)


def test_duplicate_specimen_cannot_be_counted_twice():
    m = Manifest(1, "A.1", "O.1", 2, (rec("A.1", "s1"), rec("B.1", "s1"), rec("O.1", "o", group="outgroup")))
    with pytest.raises(ManifestError, match="used twice"):
        validate_manifest(m)
    ok = Manifest(1, "A.1", "O.1", 2, (rec("A.1", "s1"), rec("B.1", "s1", role="excluded_duplicate"), rec("O.1", "o")))
    validate_manifest(ok)


def test_unpinned_accession_rejected():
    with pytest.raises(ManifestError, match="version-pinned"):
        validate_manifest(Manifest(1, "A", "A", 2, (rec("A", "s1"),)))


def test_identical_sequences_detected():
    def q(acc, h):  # noqa: ANN001
        return RecordQC(acc, "", 1, "circular", "", "", "", h, 0, 0, [], True)
    assert find_duplicate_sequences([q("A", "x"), q("B", "y"), q("C", "x")]) == [("A", "C")]

# ------------------------------------------------------------------ fetch / cache

GOOD = "LOCUS       X1   10 bp DNA\nVERSION     X1.1\nORIGIN\n        1 acgtacgtac\n//\n"


def test_validate_genbank_text():
    validate_genbank_text(GOOD, "X1.1")
    with pytest.raises(FetchError, match="pinned version"):
        validate_genbank_text(GOOD, "X1.2")
    with pytest.raises(FetchError, match="not a GenBank"):
        validate_genbank_text("Error: too many requests", "X1.1")
    with pytest.raises(FetchError, match="truncated"):
        validate_genbank_text(GOOD[:-3], "X1.1")


def test_failed_fetch_raises_and_writes_nothing(tmp_path: Path):
    def boom(url, timeout):  # noqa: ANN001
        raise urllib.error.URLError("offline")
    with pytest.raises(FetchError, match="network error"):
        fetch_all(["X1.1"], tmp_path, opener=boom, sleep=lambda s: None)
    assert not (tmp_path / "X1.1.gb").exists()


def test_fetch_then_cached_mode(tmp_path: Path):
    calls = []

    class Resp(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *a):  # noqa: ANN002
            return False

    def opener(url, timeout):  # noqa: ANN001
        calls.append(url)
        return Resp(GOOD.encode())
    fetch_all(["X1.1"], tmp_path, opener=opener, sleep=lambda s: None)
    assert len(calls) == 1 and "tool=proboscidea_atlas" in calls[0]
    fetch_all(["X1.1"], tmp_path, opener=opener, sleep=lambda s: None)   # cached: no second request
    assert len(calls) == 1
    assert verify_cache(["X1.1"], tmp_path)["X1.1"]["bytes"] == len(GOOD)
    (tmp_path / "X1.1.gb").write_text(GOOD.replace("acgt", "tttt"))
    with pytest.raises(FetchError, match="hash differs"):
        verify_cache(["X1.1"], tmp_path)
    with pytest.raises(FetchError, match="not in cache"):
        verify_cache(["Y9.1"], tmp_path)
