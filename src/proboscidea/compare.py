"""Pairwise identity, distances and variant sites on aligned sequences.

Denominators are explicit. For each pair of sequences every alignment column falls in
exactly one category:
  both_gap    both sequences have a gap        -> ignored (column belongs to other taxa)
  gap         exactly one sequence has a gap   -> not comparable (indel), counted separately
  ambiguous   a non-gap, non-standard symbol   -> not comparable, counted separately
  compared    both carry a standard symbol     -> the denominator for identity
identity = n_identical / n_compared and p-distance = 1 - identity. If n_compared == 0 the
identity is undefined (None), never 0 or 1.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass

from .translate import AMINO_ACIDS, UNAMBIGUOUS, GeneticCode

NT = UNAMBIGUOUS
AA = AMINO_ACIDS
PURINES = frozenset("AG")


@dataclass(frozen=True)
class PairStats:
    n_columns: int
    n_compared: int
    n_identical: int
    n_different: int
    n_gap: int
    n_ambiguous: int
    n_both_gap: int
    identity: float | None
    p_distance: float | None
    transitions: int | None = None
    transversions: int | None = None
    k2p: float | None = None

    def as_dict(self) -> dict:
        return asdict(self)


def classify_column(a: str, b: str, alphabet: frozenset[str]) -> str:
    if a == "-" and b == "-":
        return "both_gap"
    if a == "-" or b == "-":
        return "gap"
    if a not in alphabet or b not in alphabet:
        return "ambiguous"
    return "compared"


def pairwise(a: str, b: str, kind: str) -> PairStats:
    """Pairwise statistics for two aligned sequences. kind is 'nt' or 'aa'."""
    if len(a) != len(b):
        raise ValueError("sequences are not aligned (different lengths)")
    alphabet = NT if kind == "nt" else AA
    a, b = a.upper(), b.upper()
    counts = {"both_gap": 0, "gap": 0, "ambiguous": 0, "compared": 0}
    ident = ts = tv = 0
    for x, y in zip(a, b):
        cat = classify_column(x, y, alphabet)
        counts[cat] += 1
        if cat == "compared":
            if x == y:
                ident += 1
            elif kind == "nt":
                if (x in PURINES) == (y in PURINES):
                    ts += 1
                else:
                    tv += 1
    n = counts["compared"]
    identity = ident / n if n else None
    stats = dict(
        n_columns=len(a), n_compared=n, n_identical=ident, n_different=n - ident,
        n_gap=counts["gap"], n_ambiguous=counts["ambiguous"], n_both_gap=counts["both_gap"],
        identity=identity, p_distance=(1 - identity) if identity is not None else None,
    )
    if kind == "nt":
        stats.update(transitions=ts, transversions=tv, k2p=kimura_2p(ts, tv, n))
    return PairStats(**stats)


def kimura_2p(transitions: int, transversions: int, n: int) -> float | None:
    """Kimura (1980) two-parameter distance; None if undefined (n == 0 or saturated)."""
    if n == 0:
        return None
    p, q = transitions / n, transversions / n
    w1, w2 = 1 - 2 * p - q, 1 - 2 * q
    if w1 <= 0 or w2 <= 0:
        return None
    return -0.5 * math.log(w1) - 0.25 * math.log(w2)


def codon_difference_class(c1: str, c2: str, code: GeneticCode) -> str | None:
    """'identical', 'synonymous' or 'nonsynonymous' for two complete codons; None if not comparable."""
    if "-" in c1 or "-" in c2 or not set(c1) <= NT or not set(c2) <= NT:
        return None
    if c1 == c2:
        return "identical"
    return "synonymous" if code.codon(c1) == code.codon(c2) else "nonsynonymous"


def codon_pair_counts(a: str, b: str, code: GeneticCode) -> dict[str, int]:
    """Counts of codon pairs by class. Observed counts only: this is not a dN/dS estimate."""
    out = {"identical": 0, "synonymous": 0, "nonsynonymous": 0, "not_comparable": 0, "both_gap": 0}
    for i in range(0, len(a), 3):
        c1, c2 = a[i : i + 3], b[i : i + 3]
        if c1 == "---" and c2 == "---":
            out["both_gap"] += 1
            continue
        cls = codon_difference_class(c1, c2, code)
        out[cls or "not_comparable"] += 1
    return out


@dataclass
class VariantSite:
    gene: str
    nt_col: int                  # 1-based column in the codon alignment
    codon_col: int               # 1-based column in the protein alignment
    codon_pos: int               # 1, 2 or 3
    states: dict[str, str]       # accession -> base ('-' gap, IUPAC kept as-is)
    codons: dict[str, str]
    residues: dict[str, str]
    n_states: int                # distinct unambiguous bases among comparable records
    codon_class: str             # synonymous | nonsynonymous | uncertain (gap/ambiguity present)
    ingroup_variable: bool
    group_states: dict[str, list[str]]
    pattern: str


def describe_pattern(group_states: dict[str, list[str]], focal: str, contrast: tuple[str, ...]) -> str:
    """Neutral description of how one sampled group relates to others at one site.

    'focal_fixed_distinct' means: every sampled record of the focal group carries one state,
    and that state is absent from all sampled records of the contrast groups. This describes
    the sampled records only; it does not claim the state is fixed in the species.
    """
    f = group_states.get(focal, [])
    others = {s for g in contrast for s in group_states.get(g, [])}
    if len(f) == 1 and others and f[0] not in others:
        return "focal_fixed_distinct"
    if len(f) > 1:
        return "focal_polymorphic"
    if not f:
        return "focal_missing"
    return "shared_with_contrast"


def variant_sites(gene: str, codon_aln: dict[str, str], protein_aln: dict[str, str],
                  groups: dict[str, str], ingroup: set[str], code: GeneticCode) -> list[VariantSite]:
    accs = list(codon_aln)
    length = len(codon_aln[accs[0]])
    sites: list[VariantSite] = []
    for i in range(length):
        col = {a: codon_aln[a][i] for a in accs}
        bases = {b for b in col.values() if b in NT}
        if len(bases) < 2:
            continue
        cc = i // 3
        codons = {a: codon_aln[a][3 * cc : 3 * cc + 3] for a in accs}
        residues = {a: protein_aln[a][cc] for a in accs}
        complete = [c for c in codons.values() if "-" not in c and set(c) <= NT]
        if len(complete) != len(accs):
            klass = "uncertain"
        else:
            aas = {code.codon(c) for c in complete}
            klass = "synonymous" if len(aas) == 1 else "nonsynonymous"
        gstates: dict[str, list[str]] = {}
        for a in accs:
            if col[a] in NT:
                gstates.setdefault(groups[a], [])
                if col[a] not in gstates[groups[a]]:
                    gstates[groups[a]].append(col[a])
        gstates = {g: sorted(v) for g, v in gstates.items()}
        ingroup_bases = {col[a] for a in accs if a in ingroup and col[a] in NT}
        sites.append(VariantSite(
            gene=gene, nt_col=i + 1, codon_col=cc + 1, codon_pos=i % 3 + 1, states=col, codons=codons,
            residues=residues, n_states=len(bases), codon_class=klass,
            ingroup_variable=len(ingroup_bases) > 1, group_states=gstates,
            pattern=describe_pattern(gstates, "mammoth", ("asian", "african")),
        ))
    return sites


def aa_variant_columns(protein_aln: dict[str, str], groups: dict[str, str]) -> list[dict]:
    accs = list(protein_aln)
    out = []
    for i in range(len(protein_aln[accs[0]])):
        col = {a: protein_aln[a][i] for a in accs}
        states = {r for r in col.values() if r in AA}
        if len(states) < 2:
            continue
        gstates: dict[str, list[str]] = {}
        for a in accs:
            if col[a] in AA:
                gstates.setdefault(groups[a], [])
                if col[a] not in gstates[groups[a]]:
                    gstates[groups[a]].append(col[a])
        gstates = {g: sorted(v) for g, v in gstates.items()}
        out.append({"codon_col": i + 1, "residues": col, "group_states": gstates,
                    "pattern": describe_pattern(gstates, "mammoth", ("asian", "african"))})
    return out
