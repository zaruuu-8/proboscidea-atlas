"""Extraction of protein-coding sequences from GenBank feature tables.

Coordinates: Biopython uses 0-based, half-open positions internally. Everything written
to disk or shown in the UI is converted to 1-based, inclusive (GenBank convention) by
`to_display()`. A CDS is extracted through its own location object, so reverse-strand
genes (e.g. MT-ND6) are reverse-complemented and joins across the circular origin are
concatenated in transcription order.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from Bio.SeqFeature import AfterPosition, BeforePosition, CompoundLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from .genes import canonical_gene
from .translate import Translation, compare_to_qualifier, translate_cds


def to_display(pos0: int) -> int:
    """0-based internal position -> 1-based display coordinate."""
    return pos0 + 1


@dataclass
class CdsRecord:
    accession: str
    gene: str                         # canonical symbol
    raw_gene: str
    raw_product: str
    location: str                     # GenBank-style 1-based location string
    parts: list[tuple[int, int, int]]  # (start_1based, end_1based, strand) in transcription order
    strand: int
    codon_start: int
    transl_table: str
    partial_5: bool
    partial_3: bool
    nt: str                           # full CDS (after codon_start trim)
    positions0: list[int]             # 0-based genomic position of each nt in `nt`
    translation: Translation
    qualifier_check: dict[str, object]
    protein_id: str = ""
    notes: list[str] = field(default_factory=list)
    issues: list[str] = field(default_factory=list)

    @property
    def sense_positions0(self) -> list[int]:
        """Genomic positions of the translated codons only (incomplete stops excluded)."""
        return self.positions0[: len(self.translation.sense_nt)]


def genbank_location_string(feature: SeqFeature) -> str:
    def part(p) -> str:  # noqa: ANN001
        start, end = int(p.start) + 1, int(p.end)
        lt = "<" if isinstance(p.start, BeforePosition) else ""
        gt = ">" if isinstance(p.end, AfterPosition) else ""
        s = f"{lt}{start}..{gt}{end}"
        return f"complement({s})" if p.strand == -1 else s

    loc = feature.location
    parts = loc.parts if isinstance(loc, CompoundLocation) else [loc]
    body = ",".join(part(p) for p in parts)
    return f"join({body})" if len(parts) > 1 else body


_TRANSL_EXCEPT = re.compile(r"\(pos:(?:complement\()?(\d+)(?:\.\.(\d+))?\)?,aa:TERM\)")


def transl_except_term_positions(feature: SeqFeature) -> set[int]:
    """1-based genomic positions declared as a terminator by /transl_except=(pos:..,aa:TERM)."""
    out: set[int] = set()
    for value in feature.qualifiers.get("transl_except", []):
        for m in _TRANSL_EXCEPT.finditer(value.replace(" ", "")):
            a = int(m.group(1))
            b = int(m.group(2) or a)
            out.update(range(min(a, b), max(a, b) + 1))
    return out


def extract_cds(feature: SeqFeature, record: SeqRecord) -> CdsRecord | None:
    q = feature.qualifiers
    raw_gene = q.get("gene", [""])[0]
    raw_product = q.get("product", [""])[0]
    gene = canonical_gene(raw_gene, raw_product)
    if gene is None:
        return None
    loc = feature.location
    parts_obj = loc.parts if isinstance(loc, CompoundLocation) else [loc]
    parts = [(int(p.start) + 1, int(p.end), int(p.strand or 1)) for p in parts_obj]
    strands = {p[2] for p in parts}

    nt_full = str(feature.extract(record.seq)).upper()
    pos_full = [int(p) for p in loc]  # Biopython iterates in transcription order (descending on minus strand)
    if len(nt_full) != len(pos_full):
        raise AssertionError(f"{record.id} {gene}: extracted length != position count")

    codon_start = int(q.get("codon_start", ["1"])[0])
    trim = codon_start - 1
    nt, positions0 = nt_full[trim:], pos_full[trim:]
    table = q.get("transl_table", ["2"])[0]
    remainder = len(nt) % 3
    trailing_pos = {p + 1 for p in positions0[len(positions0) - remainder :]} if remainder else set()
    tr = translate_cds(nt, int(table), annotated_terminal_stop=bool(trailing_pos) and trailing_pos <= transl_except_term_positions(feature))
    check = compare_to_qualifier(tr.protein, q.get("translation", [None])[0])

    first, last = parts_obj[0], parts_obj[-1]
    partial_5 = isinstance(first.start, BeforePosition) if parts[0][2] == 1 else isinstance(first.end, AfterPosition)
    partial_3 = isinstance(last.end, AfterPosition) if parts[-1][2] == 1 else isinstance(last.start, BeforePosition)

    cds = CdsRecord(
        accession=record.id,
        gene=gene,
        raw_gene=raw_gene,
        raw_product=raw_product,
        location=genbank_location_string(feature),
        parts=parts,
        strand=parts[0][2] if len(strands) == 1 else 0,
        codon_start=codon_start,
        transl_table=table,
        partial_5=partial_5,
        partial_3=partial_3,
        nt=nt,
        positions0=positions0,
        translation=tr,
        qualifier_check=check,
        protein_id=q.get("protein_id", [""])[0],
        notes=list(q.get("note", [])),
    )
    if len(strands) != 1:
        cds.issues.append("mixed-strand compound location")
    if partial_5 or partial_3:
        cds.issues.append("partial feature")
    if tr.internal_stops:
        cds.issues.append(f"internal stop codon(s) at codon {tr.internal_stops}")
    if not tr.start_is_canonical_start:
        cds.issues.append(f"start codon {tr.start_codon} is not a table-{table} initiation codon")
    if tr.stop_status.startswith("unexpected"):
        cds.issues.append(f"unexplained trailing bases ({tr.stop_status})")
    if tr.stop_status.startswith("transl_except"):
        cds.notes.append(f"terminal stop declared by /transl_except ({tr.stop_status})")
    if tr.ambiguous_codons:
        cds.issues.append(f"{tr.ambiguous_codons} codon(s) contain ambiguous bases")
    if check["status"] not in {"match", "no_qualifier"}:
        cds.issues.append(f"translation differs from GenBank /translation qualifier ({check['status']})")
    return cds


def extract_all_cds(record: SeqRecord) -> tuple[dict[str, CdsRecord], list[str]]:
    """Return {canonical_gene: CdsRecord} and a list of problems (unassigned or duplicated genes)."""
    found: dict[str, CdsRecord] = {}
    problems: list[str] = []
    for f in record.features:
        if f.type != "CDS":
            continue
        c = extract_cds(f, record)
        if c is None:
            problems.append(
                f"{record.id}: CDS {f.qualifiers.get('gene', ['?'])[0]!r}/"
                f"{f.qualifiers.get('product', ['?'])[0]!r} not assigned to a canonical gene"
            )
            continue
        if c.gene in found:
            problems.append(f"{record.id}: gene {c.gene} annotated more than once")
            continue
        found[c.gene] = c
    return found, problems
