"""Protein alignment (MAFFT), codon back-translation and alignment<->genome coordinate maps.

Why align proteins and then back-translate? Indels in coding sequences almost always come
in multiples of three. Aligning nucleotides directly can open gaps that break codons and
create spurious frame-shifted "differences". Aligning amino acids and threading the original
codons back onto that alignment keeps every codon intact, so synonymous/non-synonymous
classification and codon-position-aware models remain valid.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

from .translate import GeneticCode

MAFFT_ARGS = ["--localpair", "--maxiterate", "1000", "--amino", "--thread", "1", "--quiet"]


def mafft_path() -> str:
    path = os.environ.get("MAFFT") or shutil.which("mafft")
    if not path:
        raise RuntimeError("MAFFT not found on PATH (install: brew install mafft / apt-get install mafft)")
    return path


def mafft_version() -> str:
    out = subprocess.run([mafft_path(), "--version"], capture_output=True, text=True)
    return (out.stderr or out.stdout).strip()


def read_fasta(text: str) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in seqs:
                raise ValueError(f"duplicate FASTA id {name}")
            seqs[name] = ""
        elif name is None:
            raise ValueError("FASTA sequence before header")
        else:
            seqs[name] += line
    return seqs


def write_fasta(seqs: dict[str, str], width: int = 60) -> str:
    out = []
    for k, s in seqs.items():
        out.append(f">{k}")
        out.extend(s[i : i + width] for i in range(0, len(s), width))
    return "\n".join(out) + "\n"


def align_proteins(proteins: dict[str, str]) -> dict[str, str]:
    """Align with MAFFT L-INS-i (accurate iterative refinement; suited to <200 sequences)."""
    with tempfile.TemporaryDirectory() as tmp:
        inp = Path(tmp) / "in.fa"
        inp.write_text(write_fasta(proteins))
        res = subprocess.run([mafft_path(), *MAFFT_ARGS, str(inp)], capture_output=True, text=True, check=True)
    aligned = {k: v.upper() for k, v in read_fasta(res.stdout).items()}
    if list(aligned) != list(proteins):
        raise RuntimeError("MAFFT changed sequence order or ids")
    for k in proteins:
        if aligned[k].replace("-", "") != proteins[k].upper():
            raise RuntimeError(f"MAFFT output for {k} does not ungap to the input protein")
    if len({len(v) for v in aligned.values()}) != 1:
        raise RuntimeError("aligned sequences differ in length")
    return aligned


def backtranslate(protein_aln: dict[str, str], sense_nt: dict[str, str], table_id: int = 2) -> dict[str, str]:
    """Thread original codons onto a protein alignment; '-' becomes '---'.

    Every codon is re-translated and checked against its aligned residue, so a mismatch
    between protein and CDS (wrong frame, wrong record) raises instead of passing silently.
    """
    code = GeneticCode.from_ncbi(table_id)
    out: dict[str, str] = {}
    for k, aln in protein_aln.items():
        nt = sense_nt[k]
        if len(nt) != 3 * len(aln.replace("-", "")):
            raise ValueError(f"{k}: CDS length {len(nt)} is not 3 x protein length")
        codons, i, first = [], 0, True
        for aa in aln:
            if aa == "-":
                codons.append("---")
                continue
            c = nt[3 * i : 3 * i + 3]
            expected = code.codon(c)
            ok = expected == aa or (first and aa == "M" and c in code.starts)
            if not ok:
                raise ValueError(f"{k}: codon {i + 1} {c} translates to {expected}, alignment has {aa}")
            codons.append(c)
            i += 1
            first = False
        out[k] = "".join(codons)
    return out


@dataclass(frozen=True)
class MapRow:
    gene: str
    accession: str
    aln_codon_col: int        # 1-based column in the protein / codon alignment
    residue_index: int        # 1-based residue number in this record's protein
    codon: str
    residue: str
    g1: int                   # 1-based genomic coordinate of codon position 1..3
    g2: int
    g3: int
    strand: int


def coordinate_map(gene: str, protein_aln: dict[str, str], codon_aln: dict[str, str],
                   sense_positions0: dict[str, list[int]], strands: dict[str, int]) -> list[MapRow]:
    """Map every non-gap aligned codon to its original genomic coordinates."""
    rows: list[MapRow] = []
    for acc, aln in protein_aln.items():
        pos = sense_positions0[acc]
        r = 0
        for col, aa in enumerate(aln, start=1):
            if aa == "-":
                continue
            g = pos[3 * r : 3 * r + 3]
            codon = codon_aln[acc][3 * (col - 1) : 3 * col]
            rows.append(MapRow(gene, acc, col, r + 1, codon, aa, g[0] + 1, g[1] + 1, g[2] + 1, strands[acc]))
            r += 1
    return rows
