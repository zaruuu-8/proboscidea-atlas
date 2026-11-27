"""Translation with the vertebrate mitochondrial genetic code (NCBI table 2).

Differences from the standard code (table 1) that matter here:
  * ATA codes for Met (standard: Ile)
  * TGA codes for Trp (standard: stop)
  * AGA and AGG are stop codons (standard: Arg)
  * ATT, ATC, ATA, ATG and GTG can act as initiation codons; GenBank renders the
    initiator residue as M regardless of the codon.

Many mitochondrial genes end in an *incomplete* stop codon (T or TA) that becomes TAA
only after polyadenylation of the mRNA. Those trailing bases are not a codon and are
excluded from the translated, aligned region.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import product

from Bio.Data import CodonTable

UNAMBIGUOUS = frozenset("ACGT")
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
    "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


@dataclass(frozen=True)
class GeneticCode:
    table_id: int
    forward: dict[str, str]
    stops: frozenset[str]
    starts: frozenset[str]

    @classmethod
    def from_ncbi(cls, table_id: int) -> GeneticCode:
        t = CodonTable.unambiguous_dna_by_id[table_id]
        return cls(table_id, dict(t.forward_table), frozenset(t.stop_codons), frozenset(t.start_codons))

    def codon(self, codon: str) -> str:
        """Translate one codon: amino acid or '*' for stop.

        A codon with IUPAC ambiguity codes is translated only if every possible resolution
        gives the same residue (e.g. TGY -> C); otherwise 'X'. This mirrors NCBI behaviour.
        """
        codon = codon.upper()
        if len(codon) != 3 or any(b not in IUPAC for b in codon):
            return "X"
        options = {self._one("".join(c)) for c in product(*(IUPAC[b] for b in codon))}
        return options.pop() if len(options) == 1 else "X"

    def _one(self, codon: str) -> str:
        return "*" if codon in self.stops else self.forward[codon]


@dataclass
class Translation:
    protein: str                 # translated sense codons, initiator rendered as M, no stop
    sense_nt: str                # nucleotides of the translated codons only (len == 3 * len(protein))
    start_codon: str
    start_is_canonical_start: bool
    stop_status: str             # complete:TAA | incomplete:T | incomplete:TA | absent | unexpected_trailing:XX
    internal_stops: list[int] = field(default_factory=list)   # 1-based codon indices
    ambiguous_codons: int = 0

    @property
    def ok(self) -> bool:
        return (
            not self.internal_stops
            and self.start_is_canonical_start
            and not self.stop_status.startswith("unexpected")
        )


def translate_cds(nt: str, table_id: int = 2, annotated_terminal_stop: bool = False) -> Translation:
    """Translate a CDS nucleotide string (already oriented 5'->3' and trimmed for codon_start).

    `annotated_terminal_stop` is set when the GenBank feature carries a /transl_except TERM
    covering the trailing bases: the submitter explicitly declared them a terminator, so they
    are accepted (and reported as such) even if they are not T/TA.
    """
    code = GeneticCode.from_ncbi(table_id)
    nt = nt.upper()
    remainder = len(nt) % 3
    body, trailing = (nt[: len(nt) - remainder], nt[len(nt) - remainder :]) if remainder else (nt, "")

    codons = [body[i : i + 3] for i in range(0, len(body), 3)]
    stop_status = "absent"
    if trailing:
        # Polyadenylation completes T -> TAA and TA -> TAA. Anything else is not explained.
        if trailing in {"T", "TA"}:
            stop_status = f"incomplete:{trailing}"
        elif annotated_terminal_stop:
            stop_status = f"transl_except:{trailing}"
        else:
            stop_status = f"unexpected_trailing:{trailing}"
    elif codons and code.codon(codons[-1]) == "*":
        stop_status = f"complete:{codons[-1]}"
        codons = codons[:-1]

    residues: list[str] = []
    internal_stops: list[int] = []
    ambiguous = 0
    for i, c in enumerate(codons):
        aa = code.codon(c)
        if not set(c) <= UNAMBIGUOUS:
            ambiguous += 1
        if i == 0 and c in code.starts:
            aa = "M"
        if aa == "*":
            internal_stops.append(i + 1)
        residues.append(aa)

    start = codons[0] if codons else ""
    return Translation(
        protein="".join(residues),
        sense_nt="".join(codons),
        start_codon=start,
        start_is_canonical_start=start in code.starts,
        stop_status=stop_status,
        internal_stops=internal_stops,
        ambiguous_codons=ambiguous,
    )


def compare_to_qualifier(ours: str, qualifier: str | None) -> dict[str, object]:
    """Compare our translation with the GenBank /translation qualifier."""
    if qualifier is None:
        return {"status": "no_qualifier", "mismatches": []}
    mismatches = [i + 1 for i, (a, b) in enumerate(zip(ours, qualifier)) if a != b]
    if len(ours) != len(qualifier):
        return {"status": "length_mismatch", "mismatches": mismatches, "ours": len(ours), "theirs": len(qualifier)}
    return {"status": "match" if not mismatches else "mismatch", "mismatches": mismatches}
