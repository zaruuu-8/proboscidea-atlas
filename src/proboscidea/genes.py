"""Standardised names for the 13 mitochondrial protein-coding genes.

GenBank submitters use many spellings for the same gene (COX1, COI, CO1, cox1 ...).
Orthology here is assigned by *annotation name*, never by assuming that coordinates
line up across species. This is valid for vertebrate mitogenomes because the 13
protein-coding genes are single-copy and their identity is unambiguous; the
pipeline still checks that each record has exactly one CDS per canonical gene.
"""

from __future__ import annotations

import re

# Canonical HGNC-style symbols, in the conventional order around the mammalian mitogenome.
CANONICAL_GENES: tuple[str, ...] = (
    "MT-ND1",
    "MT-ND2",
    "MT-CO1",
    "MT-CO2",
    "MT-ATP8",
    "MT-ATP6",
    "MT-CO3",
    "MT-ND3",
    "MT-ND4L",
    "MT-ND4",
    "MT-ND5",
    "MT-ND6",
    "MT-CYB",
)

_GENE_ALIASES: dict[str, str] = {}
for canonical, aliases in {
    "MT-ND1": ["nd1", "nad1", "nadh1", "mtnd1"],
    "MT-ND2": ["nd2", "nad2", "nadh2", "mtnd2"],
    "MT-CO1": ["co1", "coi", "cox1", "coxi", "mtco1", "cox-1"],
    "MT-CO2": ["co2", "coii", "cox2", "coxii", "mtco2"],
    "MT-ATP8": ["atp8", "atpase8", "mtatp8", "a8"],
    "MT-ATP6": ["atp6", "atpase6", "mtatp6", "a6"],
    "MT-CO3": ["co3", "coiii", "cox3", "coxiii", "mtco3"],
    "MT-ND3": ["nd3", "nad3", "nadh3", "mtnd3"],
    "MT-ND4L": ["nd4l", "nad4l", "nadh4l", "mtnd4l"],
    "MT-ND4": ["nd4", "nad4", "nadh4", "mtnd4"],
    "MT-ND5": ["nd5", "nad5", "nadh5", "mtnd5"],
    "MT-ND6": ["nd6", "nad6", "nadh6", "mtnd6"],
    "MT-CYB": ["cytb", "cob", "cyb", "mtcyb", "cytochromeb"],
}.items():
    for alias in aliases:
        _GENE_ALIASES[alias] = canonical

# Product-name patterns, used only when /gene is absent or unrecognised.
_PRODUCT_PATTERNS: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"^nadh dehydrogenase subunit 4l$"), "MT-ND4L"),
    (re.compile(r"^nadh dehydrogenase subunit (\d)$"), "MT-ND{0}"),
    (re.compile(r"^cytochrome c oxidase subunit (i{1,3}|[123])$"), "MT-CO{0}"),
    (re.compile(r"^atp synthase f0 subunit (6|8)$"), "MT-ATP{0}"),
    (re.compile(r"^atp synthase subunit (6|8)$"), "MT-ATP{0}"),
    (re.compile(r"^cytochrome b$"), "MT-CYB"),
]
_ROMAN = {"i": "1", "ii": "2", "iii": "3"}


def _squash(name: str) -> str:
    name = name.strip().lower()
    if name.startswith("mt-"):
        name = name[3:]
    return re.sub(r"[\s_\-]", "", name)


def canonical_gene(gene: str | None, product: str | None = None) -> str | None:
    """Return the canonical symbol for a CDS, or None if it cannot be assigned.

    The /gene qualifier is tried first, then /product. Unknown names return None so the
    caller can report them; nothing is guessed.
    """
    if gene:
        hit = _GENE_ALIASES.get(_squash(gene))
        if hit:
            return hit
    if product:
        text = re.sub(r"\s+", " ", product.strip().lower())
        for pattern, template in _PRODUCT_PATTERNS:
            m = pattern.match(text)
            if m:
                if not m.groups():
                    return template
                value = _ROMAN.get(m.group(1), m.group(1))
                result = template.format(value)
                return result if result in CANONICAL_GENES else None
    return None
