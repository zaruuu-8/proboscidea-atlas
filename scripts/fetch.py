"""Download (or verify) the GenBank records listed in config/specimens.toml.

  uv run python scripts/fetch.py            # download anything missing from the cache
  uv run python scripts/fetch.py --refresh  # re-download everything
  uv run python scripts/fetch.py --offline  # verify the cache only, no network
"""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from proboscidea.fetch import FetchError, fetch_all, verify_cache  # noqa: E402
from proboscidea.records import load_manifest  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--offline", action="store_true")
    args = ap.parse_args()
    m = load_manifest(ROOT / "config" / "specimens.toml")
    accs = [r.accession for r in m.records]
    accs += sorted({r.derived_from for r in m.records if r.derived_from} - set(accs))
    cache = ROOT / "data" / "raw" / "genbank"
    try:
        if not args.offline:
            fetch_all(accs, cache, refresh=args.refresh)
        log = verify_cache(accs, cache)
    except FetchError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    for a in accs:
        print(f"{a:14s} {log[a]['bytes']:>7d} B  sha256 {log[a]['sha256'][:16]}  retrieved {log[a]['retrieved_utc']}")
    print(f"OK: {len(accs)} records verified in {cache.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
