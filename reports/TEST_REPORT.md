# Test report

Executed on 2026-11-27, macOS 26.5.1 (Apple Silicon), Python 3.12, Node 26, MAFFT 7.526, IQ-TREE 2.4.0.
Run under test: `run-6ccf42709d62`. Everything below was actually run; nothing is projected.

## Summary

| Check | Command | Result |
|---|---|---|
| Python unit + integration tests | `make test-py` | **59 passed** |
| Frontend unit, contract and UI tests | `make test-ui` | **34 passed** (3 files) |
| Type-check + production build | `make build` | passed (JS 215 KB, 69 KB gzip) |
| Determinism (two full runs) | `make verify` | 112 artifact files reproduced; time stamps excluded |
| Clean clone end to end | `git clone` → `make setup fetch-offline analyze verify test build` | all passed; same run id; only time-stamped files differ from the commit |
| Lint | `uv run ruff check src tests scripts` | passed |
| Browser QA | built-in browser at 1440×900 and 390×844 | see below |
| CI on GitHub | `.github/workflows/ci.yml` | **not yet run** (the repository has not been pushed) |

## Python tests (`tests/`)

* `test_translate.py` (synthetic): table 2 vs table 1 (ATA, TGA, AGA, AGG); IUPAC resolution (TGY→C, YTR→L, ATR→M in
  table 2 but X in table 1); alternative start codons; complete, incomplete (T, TA), `transl_except` and unexplained 3′
  ends; internal stops; comparison with `/translation`.
* `test_cds.py` (synthetic): forward and reverse-strand extraction with transcription-order coordinates; join across
  the circular origin; `codon_start`; partial features; `/transl_except` parsing; duplicate/unassigned genes; gene aliases.
* `test_compare_align.py` (synthetic): identity denominators with gaps and ambiguity; all-gap and no-comparable-site
  cases give undefined identity; K2P against a hand calculation and saturation; table-2 codon classes; back-translation
  checks; reverse-strand coordinate map; variant patterns; MAFFT order and ungapping.
* `test_phylo_records_fetch.py` (synthetic): Newick parsing and malformed input; rooting of trifurcating and nested
  outgroups; Robinson–Foulds; NJ recovers an additive 4-taxon tree exactly; duplicate specimens and unpinned
  accessions rejected; failed fetch writes nothing; cached mode makes no second request; tampered cache detected.
* `test_real_run.py` (real data): all 104 translations equal GenBank; hand-checked CDS (ND6 location, EF588275.2 TGY
  codon, NC_000934.1 ND3 `transl_except`); duplicate specimen detected and excluded; **every** coordinate-map codon
  equals the raw genome bases; **every** variant row round-trips to its alignment column and reference coordinate;
  all 546 per-gene identity rows recompute from the FASTA; tree leaves equal the records; supports equal IQ-TREE's
  own treefile; bundle equals TSV; manifest hashes match the files.

## Frontend tests (`app/src/test/`)

* `science.test.ts` (synthetic): Newick, tree layout, cladogram, root-edge shortening, scale bar, circular geometry,
  lane packing, variable columns, site details, TSV export, routing, heat bins.
* `realdata.test.ts` (published bundle): heatmap values and denominators equal `identity_matrix.tsv` for every
  scope, level and pair; tree labels equal the records and the Newick; displayed supports equal the Newick labels;
  site-drawer residues, codons and coordinates equal the FASTA and `coordinate_map.tsv` (MT-ND6, MT-CO1, MT-ND4);
  a filtered variant export equals the matching TSV rows; every downloadable file matches its SHA-256.
* `ui.test.tsx` (app rendered against the real bundle with mocked `fetch`): failed fetch with working retry; HTTP 404
  message; missing gene file; unknown gene in the URL; finding text read from computed queries; excluded duplicate
  shown; keyboard selection of pipeline stages; genome-map arc (click and Enter) opens the right alignment; site drawer
  values and Escape to close; heatmap cell denominator; empty filter state and disabled export; per-gene tree table.

## Browser QA (manual, built-in browser)

Checked: every view renders with real data and no console errors; arc → alignment navigation; site drawer;
heatmap pair detail; dugong tree with disclosed shortened root edges; no horizontal page scroll at 390 px (alignment
scrolls inside its container with sticky labels). Defects found and fixed during QA: collapsed 1-decimal identity
ranges, clipped heatmap and pipeline node, upside-down ruler labels in codon view, deep links not scrolling to the
selected column, overflowing DOIs in specimen labels.

## Known gaps

* CI has not run yet; the Linux path is untested until the repository is pushed.
* No automated end-to-end browser test (Playwright) and no automated accessibility audit; keyboard and screen-reader
  behaviour was checked by component tests and manual inspection only.
* IQ-TREE `.log` files occasionally differ in a diagnostic line between runs; results are unaffected (see DECISIONS D12).
