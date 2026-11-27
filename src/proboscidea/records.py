"""Specimen manifest, GenBank parsing and record-level QC."""

from __future__ import annotations

import hashlib
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

VALID_ROLES = {"analysis", "excluded_duplicate", "sensitivity"}


@dataclass(frozen=True)
class ManifestRecord:
    accession: str            # accession.version, pinned
    species: str
    common_name: str
    group: str
    role: str
    specimen_id: str
    note: str = ""
    derived_from: str = ""
    synonyms: tuple[str, ...] = ()
    reference_doi: str = ""
    pubmed: str = ""
    reference_text: str = ""

    @property
    def base_accession(self) -> str:
        return self.accession.split(".")[0]


@dataclass(frozen=True)
class Manifest:
    schema_version: int
    reference: str
    primary_outgroup: str
    genetic_code: int
    records: tuple[ManifestRecord, ...]

    def by_role(self, *roles: str) -> list[ManifestRecord]:
        return [r for r in self.records if r.role in roles]

    def get(self, accession: str) -> ManifestRecord:
        for r in self.records:
            if r.accession == accession:
                return r
        raise KeyError(accession)


class ManifestError(ValueError):
    pass


def load_manifest(path: Path) -> Manifest:
    data = tomllib.loads(path.read_text())
    recs = []
    for raw in data["record"]:
        raw = dict(raw)
        raw["synonyms"] = tuple(raw.get("synonyms", ()))
        recs.append(ManifestRecord(**raw))
    m = Manifest(data["schema_version"], data["reference"], data["primary_outgroup"], data["genetic_code"], tuple(recs))
    validate_manifest(m)
    return m


def validate_manifest(m: Manifest) -> None:
    accs = [r.accession for r in m.records]
    if len(set(accs)) != len(accs):
        raise ManifestError("duplicate accession in manifest")
    for r in m.records:
        if "." not in r.accession:
            raise ManifestError(f"{r.accession}: accession must be version-pinned (ACCESSION.VERSION)")
        if r.role not in VALID_ROLES:
            raise ManifestError(f"{r.accession}: unknown role {r.role!r}")
    # One biological individual may contribute at most one analysis record.
    seen: dict[str, str] = {}
    for r in m.by_role("analysis", "sensitivity"):
        if r.specimen_id in seen:
            raise ManifestError(
                f"specimen {r.specimen_id} used twice ({seen[r.specimen_id]}, {r.accession}); "
                "duplicated individuals must not be counted as independent evidence"
            )
        seen[r.specimen_id] = r.accession
    analysis = {r.accession for r in m.by_role("analysis")}
    if m.reference not in analysis or m.primary_outgroup not in analysis:
        raise ManifestError("reference and primary outgroup must be analysis records")


def sequence_sha256(seq: str) -> str:
    return hashlib.sha256(seq.upper().encode()).hexdigest()


@dataclass
class RecordQC:
    accession: str
    organism: str
    length: int
    topology: str
    locus_date: str
    taxon_id: str
    title: str
    sha256: str
    ambiguous_bases: int
    n_cds: int
    transl_tables: list[str]
    complete_genome: bool
    issues: list[str] = field(default_factory=list)


def read_genbank(path: Path) -> SeqRecord:
    return SeqIO.read(path, "genbank")


def record_qc(rec: SeqRecord, expected: ManifestRecord) -> RecordQC:
    seq = str(rec.seq).upper()
    source = next((f for f in rec.features if f.type == "source"), None)
    organism = rec.annotations.get("organism", "")
    taxon = ""
    if source is not None:
        for x in source.qualifiers.get("db_xref", []):
            if x.startswith("taxon:"):
                taxon = x.split(":", 1)[1]
    cds = [f for f in rec.features if f.type == "CDS"]
    tables = sorted({t for f in cds for t in f.qualifiers.get("transl_table", [])})
    qc = RecordQC(
        accession=rec.id,
        organism=organism,
        length=len(seq),
        topology=rec.annotations.get("topology", ""),
        locus_date=rec.annotations.get("date", ""),
        taxon_id=taxon,
        title=rec.description,
        sha256=sequence_sha256(seq),
        ambiguous_bases=sum(1 for b in seq if b not in "ACGT"),
        n_cds=len(cds),
        transl_tables=tables,
        complete_genome="complete genome" in rec.description.lower(),
    )
    if rec.id != expected.accession:
        qc.issues.append(f"version mismatch: manifest {expected.accession}, record {rec.id}")
    if organism != expected.species:
        qc.issues.append(f"organism mismatch: manifest {expected.species!r}, record {organism!r}")
    if qc.topology != "circular":
        qc.issues.append(f"topology is {qc.topology!r}, expected circular")
    if not qc.complete_genome:
        qc.issues.append("title does not state 'complete genome'")
    if tables and tables != ["2"]:
        qc.issues.append(f"unexpected transl_table values {tables}")
    return qc


def find_duplicate_sequences(qcs: list[RecordQC]) -> list[tuple[str, str]]:
    """Pairs of records whose full sequences are byte-identical (same SHA-256)."""
    out = []
    for i, a in enumerate(qcs):
        for b in qcs[i + 1 :]:
            if a.sha256 == b.sha256:
                out.append((a.accession, b.accession))
    return out
