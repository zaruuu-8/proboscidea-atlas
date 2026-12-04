# PLAN — Proboscidea Atlas

Milestones follow the brief's build sequence (A–D). Each has acceptance criteria that are checked by a
command, a test or a browser inspection, not by assertion. Status is updated in place as work lands.

## Milestone A — Data acquisition and curation

| Task | Acceptance criterion |
|---|---|
| Verify the candidate accessions against live NCBI records | accession.version, organism, length, topology and source record recorded in `SOURCES.md` |
| Detect duplicated specimens | RefSeq-to-source sequence identity checked by the pipeline (not by hand) and written to `records.tsv` |
| Choose outgroup | Published mastodon mitogenome (EF632344.1, Rohland et al. 2007) as primary; dugong (NC_003314.1) as a sensitivity outgroup |
| Choose loci | All 13 protein-coding genes, kept only where every analysis record has one unambiguous, translatable CDS |
| Fetch and cache | `make fetch` downloads via EFetch with rate limiting, pins versions, stores SHA-256; `make fetch-offline` checks the cache |

## Milestone B — Validated extraction, alignment and comparison

| Task | Acceptance criterion |
|---|---|
| CDS extraction | Reverse-strand, compound/circular and `codon_start` handling covered by synthetic unit tests |
| Translation (NCBI table 2) | Our translation equals the GenBank `/translation` qualifier for every extracted CDS, or the CDS is flagged |
| Protein alignment | MAFFT L-INS-i, single-threaded, version recorded |
| Codon alignment | Back-translation checked codon by codon against the protein alignment |
| Coordinate map | Every aligned codon maps to original 1-based genomic coordinates and strand; round-trip test against the raw GenBank sequence |
| Identity/distance | Explicit denominators; tested on hand-made alignments, including all-gap and no-comparable-site cases |
| Variants | Every row round-trips to the alignment column and the reference coordinate (tested on the real run) |

## Milestone C — Phylogeny and report

| Task | Acceptance criterion |
|---|---|
| Concatenated ML tree | IQ-TREE 2.4.0, gene partitions, ModelFinder, UFBoot + SH-aLRT, fixed seed, `-T 1`; Newick leaf set equals input set (tested) |
| Baseline | Neighbor-joining on K2P distances, labelled as such, with no support values |
| Per-gene trees | One IQ-TREE run per gene; monophyly queries computed from each tree |
| Sensitivity | Dugong-rooted tree compared with the mastodon-rooted tree (unrooted Robinson–Foulds on shared taxa) |
| Determinism | Two full runs produce identical artifact hashes (`make verify`) |
| Report | `reports/REPORT.md` built from actual numbers in the run bundle |

## Milestone D — Atlas, QA and deployment

| Task | Acceptance criterion |
|---|---|
| Static React + TypeScript app built from `bundle.json` | No hard-coded scientific numbers in components (data comes from the bundle) |
| Views | Overview with pipeline map, Genome Map, Alignment Explorer, Comparison, Evolution, Methods & Evidence |
| States | Loading, error/retry, missing-feature and empty-filter states exist and are tested |
| UI tests | Vitest: arc → gene, site drawer equals alignment, heatmap equals TSV, tree leaves equal records, export scope, failed fetch |
| Browser QA | Inspected at 1440 px and 390 px, keyboard navigation checked |
| CI | GitHub Actions workflow: Python tests, frontend tests, production build |
| Deployment | Static build verified locally; public deployment only with owner authorisation |

## Status (2026-11-27)

| Milestone | Status |
|---|---|
| A. Data acquisition and curation | Done. 12 records cached and hashed; duplicate specimen found and replaced |
| B. Extraction, alignment, comparison | Done. 104/104 translations match GenBank; all round-trip tests pass |
| C. Phylogeny and report | Done. ML, NJ, per-gene and dugong trees; `reports/REPORT.md`; determinism verified |
| D. Atlas, QA, deployment | Built, tested and browser-checked locally. **Not deployed**: needs the owner to push and choose a host |

Details of what was executed: `reports/TEST_REPORT.md`. Owner decisions D1 (specimens) and D2 (outgroups) accepted on 2026-12-04.
