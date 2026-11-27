# data/

`raw/genbank/` holds the verified snapshot of every NCBI record used: 9 manifest records and 3
RefSeq source records used only for provenance checks, 464 KB in total. `raw/genbank/fetch_log.json`
records each file's SHA-256, size, retrieval time (UTC) and EFetch URL.

* Refresh from NCBI: `make fetch` (downloads only missing files) or `uv run python scripts/fetch.py --refresh`.
* Verify offline: `make fetch-offline`. The analysis refuses to run if any file is missing, has the wrong
  version or differs from its logged hash. It never substitutes other data.
* Licence: NCBI places no restrictions on use or redistribution of GenBank data; cite the original
  submitters (see `SOURCES.md`).

No derived data live here. All analysis outputs are under `artifacts/runs/<run_id>/`.
