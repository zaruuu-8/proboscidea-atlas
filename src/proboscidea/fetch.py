"""Retrieve GenBank flat files from NCBI E-utilities (EFetch) with a local, hashed cache.

* NCBI asks clients without an API key to stay at or below 3 requests/second; we wait
  0.4 s between requests.
* `tool` identifies the software. An e-mail address is optional and read only from the
  NCBI_EMAIL environment variable, so it is never written to the repository.
* The analysis step never touches the network: it reads only the cache. A missing or
  version-mismatched cache entry is a hard error, never a silent substitution.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import UTC, datetime
from pathlib import Path

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
TOOL = "proboscidea_atlas"
MIN_INTERVAL_S = 0.4


class FetchError(RuntimeError):
    pass


def cache_path(cache_dir: Path, accession: str) -> Path:
    return cache_dir / f"{accession}.gb"


def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate_genbank_text(text: str, accession: str) -> None:
    if not text.startswith("LOCUS"):
        raise FetchError(f"{accession}: response is not a GenBank flat file (starts {text[:40]!r})")
    version_line = next((ln for ln in text.splitlines() if ln.startswith("VERSION")), "")
    if accession not in version_line.split():
        raise FetchError(f"{accession}: VERSION line is {version_line.strip()!r}; pinned version not returned")
    if not text.rstrip().endswith("//"):
        raise FetchError(f"{accession}: GenBank record is truncated")


def fetch_one(accession: str, timeout: float = 60.0, opener=urllib.request.urlopen) -> str:  # noqa: ANN001
    params = {"db": "nuccore", "id": accession, "rettype": "gb", "retmode": "text", "tool": TOOL}
    if os.environ.get("NCBI_EMAIL"):
        params["email"] = os.environ["NCBI_EMAIL"]
    if os.environ.get("NCBI_API_KEY"):
        params["api_key"] = os.environ["NCBI_API_KEY"]
    url = f"{EFETCH}?{urllib.parse.urlencode(params)}"
    try:
        with opener(url, timeout=timeout) as resp:
            text = resp.read().decode("utf-8")
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        raise FetchError(f"{accession}: network error contacting NCBI EFetch: {exc}") from exc
    validate_genbank_text(text, accession)
    return text


def load_log(cache_dir: Path) -> dict:
    p = cache_dir / "fetch_log.json"
    return json.loads(p.read_text()) if p.exists() else {}


def fetch_all(accessions: list[str], cache_dir: Path, refresh: bool = False,
              opener=urllib.request.urlopen, sleep=time.sleep) -> dict[str, dict]:  # noqa: ANN001
    """Download every accession not already cached (or all, with refresh). Returns the log."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    log = load_log(cache_dir)
    first = True
    for acc in accessions:
        path = cache_path(cache_dir, acc)
        if path.exists() and not refresh:
            validate_genbank_text(path.read_text(), acc)
            continue
        if not first:
            sleep(MIN_INTERVAL_S)
        first = False
        text = fetch_one(acc, opener=opener)
        path.write_text(text)
        log[acc] = {
            "file": path.name,
            "sha256": file_sha256(path),
            "bytes": path.stat().st_size,
            "retrieved_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "source": f"{EFETCH}?db=nuccore&id={acc}&rettype=gb&retmode=text",
        }
    (cache_dir / "fetch_log.json").write_text(json.dumps(log, indent=2, sort_keys=True) + "\n")
    return log


def verify_cache(accessions: list[str], cache_dir: Path) -> dict[str, dict]:
    """Offline check: every record present, pinned version, hash equal to the fetch log."""
    log = load_log(cache_dir)
    problems = []
    for acc in accessions:
        path = cache_path(cache_dir, acc)
        if not path.exists():
            problems.append(f"{acc}: not in cache ({path}); run `make fetch`")
            continue
        try:
            validate_genbank_text(path.read_text(), acc)
        except FetchError as exc:
            problems.append(str(exc))
        entry = log.get(acc)
        if entry is None:
            problems.append(f"{acc}: missing from fetch_log.json")
        elif entry["sha256"] != file_sha256(path):
            problems.append(f"{acc}: cached file hash differs from fetch_log.json (file modified?)")
    if problems:
        raise FetchError("cache verification failed:\n  " + "\n  ".join(problems))
    return {a: log[a] for a in accessions}
