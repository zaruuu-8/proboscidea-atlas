# Agent brief 03 — Proboscidea Atlas | Mammoth & Elephant Comparative Genomics

**Mission:** Build an interactive comparative genomics atlas of published mitochondrial sequences from woolly mammoths and modern elephants. Produce reproducible ortholog alignments, sequence differences and phylogenetic results with transparent evolutionary limitations. Target audience: Colossal Biosciences, Pioneer Labs, genomics and evolutionary biology laboratories. MVP: 2–3 weeks part-time on a laptop.

## 1. Research question and scope

How do curated mitochondrial protein-coding genes differ across woolly mammoth (Mammuthus primigenius), Asian elephant (Elephas maximus), African savanna elephant (Loxodonta africana), and an appropriate outgroup? Can a simple published-data analysis recover expected mitochondrial relationships with transparent uncertainty? Mitochondrial DNA is maternally inherited and represents one genomic compartment; it is not a substitute for nuclear whole-genome or species-tree inference. Do not claim cold adaptation, functional effects, de-extinction feasibility or causal phenotype links from isolated sequence differences. The project analyzes existing public sequences; no organism engineering, editing plans or experimental protocols.

## 2. Real datasets and provenance

Start from published reference sequences (verify current accession.version, organism, specimen/source, completeness and annotations before using):

| Candidate | NCBI accession | Role |
|---|---|---|
| Woolly mammoth | NC_007596 | Reference mitochondrial sequence |
| Asian elephant | NC_005129 | Modern comparator |
| African elephant | NC_000934 | Modern comparator |
| Mammoth additional record | DQ316067 | Within-lineage comparison |
| Asian elephant additional record | DQ316068 | Within-lineage comparison |
| African elephant additional record | DQ316069 | Within-lineage comparison |

Use a published complete mastodon mitochondrial record as outgroup if a verified suitable accession can be identified in the literature; otherwise use a justified more distant outgroup, e.g. a verified dugong record, and discuss sensitivity. Do not fabricate an accession. Reference paper: https://doi.org/10.1371/journal.pbio.0050207 ; mammoth genome record https://www.ncbi.nlm.nih.gov/nuccore/NC_007596 ; independent study https://pubmed.ncbi.nlm.nih.gov/16448217/ . NCBI E-utilities: https://www.ncbi.nlm.nih.gov/books/NBK25501/ . Biopython: https://biopython.org/wiki/Documentation .

- Download GenBank and FASTA for selected records via EFetch or official links. Respect rate limits, set contact email locally if required, cache. Version-pin actual accessions in manifest, record accession synonyms, specimen identifiers and references. Deduplicate sequences/specimens; reference and alternate IDs may represent the same individual. Do not count duplicated biological specimens as independent evidence. Store hashes, length, annotation release, taxon, provenance, completeness, ambiguity count and exclusions.
- MVP: start with 3–4 well-annotated mitochondrial protein-coding genes, e.g. MT-CO1, MT-CYB, MT-ND2 and MT-ATP6; expand to 13 if annotation quality and comparability allow. Extract orthologous CDS by standardized gene aliases from GenBank feature tables, respecting reverse strands, compound/circular features and codon start. If annotation absent, omit with explanation or use a reviewed homology-based workflow, never assume coordinates match across species.
- Translate using vertebrate mitochondrial genetic code (NCBI table 2, verify record qualifiers). Handle incomplete terminal stop codons and ambiguous bases explicitly. Validate internal stop codons, reading frames, overlapping mitochondrial genes, partial features and unusual annotation. Preserve per-feature original coordinates and strand. Record any excluded locus.

## 3. Analysis workflow

1. Source retrieval -> record/annotation QC -> ortholog selection -> translation -> alignment -> comparison -> phylogeny -> report.
2. Align amino-acid sequences using MAFFT (https://mafft.cbrc.jp/alignment/software/) or a documented equivalent. For codon-level comparisons backtranslate alignment with verified CDS mapping, preserve gaps and coordinate mapping. Store FASTA and column-wise mapping. Avoid naïve positional mismatch comparison of unaligned sequences. Use protein alignment for amino-acid changes and codon-aware nucleotide comparisons. Document ambiguous sites, terminal gaps and exclusion policy.
3. Compute pairwise identities with explicit denominator (comparable unambiguous aligned sites; report gaps/ambiguous separately) and distances with stated method. Produce observed substitutions at alignment positions and corresponding reference coordinates; distinguish synonymous/nonsynonymous where codons are confidently comparable. Report amino-acid difference and species observations, not 'mammoth-specific' unless defined within sampled records; use 'observed in sampled mammoth records' and discuss population sampling.
4. Phylogeny: primary option concatenate comparable ortholog alignments (prefer codon-aware nucleotide alignments), record locus boundaries and excluded columns, run maximum-likelihood inference with IQ-TREE (https://iqtree.github.io/doc/) and documented model choice/support method, seed and version. Use outgroup to root; display support as computed, not probabilities of truth. A simpler neighbor-joining baseline may be included but clearly distinguish method and support. Optional compare per-gene trees and sensitivity to outgroup/ambiguous sites; no circular validation by forcing topology. If IQ-TREE unavailable, document fallback to a justified simpler method and label it honestly. Do not infer divergence dates without calibrated method/data.
5. Produce `records.tsv`, `genes.tsv`, `alignments/`, `coordinate_map`, `variants.tsv`, `identity_matrix.tsv`, `tree.nwk`, support/locus metadata and a compact JSON bundle. Report actual findings and compare qualitatively with literature, including differences. Do not hardcode expected topology.

## 4. Interface — comparative genomics research atlas

Visual direction: natural history museum meets genome browser. Off-white paper, charcoal typography, forest green for navigation, restrained ochre/slate/violet species colors with labels and accessible contrast. Optional original simple species silhouettes (labelled illustrations), not fake specimen photos. Make data the centerpiece. Desktop split panel with genome overview and locus inspector; use sticky species labels and horizontal scrolling on small screens.

**Overview:** research question, accession cards with lengths and provenance, and interactive workflow nodes `NCBI → CDS extraction → orthologs → alignment → differences → tree`. Nodes show actual counts and QC. Show a small phylogeny and concise interpretation of what mitochondrial data can/cannot reveal.

**Genome Map:** circular mitochondrial reference map with feature arcs, strand and gene labels from actual GenBank coordinates; click a gene to open alignment. If circular map is difficult, use scientifically accurate linear feature track before polish. Clearly label the selected reference and coordinate origin (1-based display vs internal 0-based). Separate overlapping features/strands. No decorative fake genome tracks.

**Alignment Explorer:** multiple sequence alignment viewer with fixed species/specimen labels, columns, residue colors, consensus/variable sites, zoom/window controls and alignment-vs-reference coordinate mapping. Toggle AA/codon views where available; clicking a site opens a drawer with observed bases/amino acids, gaps/ambiguity, codon mapping and provenance. Render small windows efficiently. Filter to informative sites while maintaining coordinate semantics.

**Comparison:** pairwise identity heatmap with denominator counts, gene-level summary table, variant evidence explorer with sortable rows, gene/species filters, and downloadable selections. Show within-species variation only when independent records exist. Do not present a disease/adaptation score.

**Evolution:** interactive Newick phylogeny with branch lengths and computed supports where available, legend, outgroup explanation, and optional per-gene comparison. Use branch lengths proportional to inferred substitutions/site if supported; label cladogram otherwise. Display tree method/model and accessible textual alternative. Download actual Newick and alignment.

**Methods & Evidence:** data sources, accession versions, extraction rules, alignment parameters, code/manifest, limitations and a research report. Link each reference and gene to its real record.

## 5. Scientific and software verification

- Unit tests for reverse-strand CDS, circular/compound features, mitochondrial translation including ATA/TGA differences from standard code, incomplete stops, ambiguity, coordinate conversion and gap mapping. Fixture examples must be explicitly synthetic. Verify at least several extracted CDS and translations directly against GenBank qualifiers. Check identity calculations on manually known alignments including all-gap/no-comparable-site cases.
- Check that every variant row round-trips to alignment and original reference coordinate, and every gene belongs to a verified ortholog group. Validate no duplicate specimen IDs treated as independent. Parse Newick; leaf set must match input sequences; confirm support values are real, not generated by UI. Re-run deterministic pipeline and compare hashes or numeric tolerances.
- UI tests: selecting an arc opens correct gene, site details match alignment, heatmap values/denominators match TSV, tree labels match accession records, exports work, missing features and no data are handled. Test mobile and keyboard. Include tests for failed fetch and cached mode.

## 6. Build sequence

A: acquire records, curate specimen manifest and choose outgroup/loci. B: validated extraction, alignment and comparisons; review outputs with owner. C: tree inference and report. D: build linked atlas, QA and deploy. Optional extensions: additional independent specimens, published nuclear orthologs with Ensembl Compara (separate well-scoped analysis), gene-specific trees. No unverified functional predictions or claims of de-extinction readiness.

Portfolio success: a reviewer can click a mitochondrial gene, inspect the real aligned sequences, verify a reported difference at its source coordinate and reproduce the phylogeny. This demonstrates comparative genomics skills without pretending to recreate an extinct organism.

---

## Operating instructions for the implementation agent

You are the lead scientific software engineer, computational biology mentor, product designer and QA engineer for this independent portfolio project. Build a genuinely working, reproducible research application, not a landing page, slide deck, mock dashboard or collection of disconnected notebooks. The owner is a first-year BSc Biochemical Engineering student at the University of Szeged (Hungary), with programming/AI interests and a long-term goal of genomics, bioinformatics and AI-enabled drug discovery. They want evidence of scientific and software competence for academic laboratories, funded research internships and biotech startups. This is an independent educational project, not an institutional collaboration, clinical product or claim of affiliation. The owner must be able to explain every key scientific decision in an interview.

Work in English throughout the repository, UI and scientific report. Assume a Mac with Apple Silicon and 16 GB RAM; avoid paid APIs, mandatory GPUs, giant datasets and costly infrastructure. Prefer open data and permissively licensed dependencies. Do not require a paid LLM API. If an optional AI feature is proposed, keep it clearly separate from scientific computation and do not make it a dependency of the core experience.

### Working protocol

1. Inspect the repository and local environment before changes. Do not overwrite unrelated work. Create `PLAN.md` with milestones, `DECISIONS.md` with assumptions and trade-offs, and `SOURCES.md` with official URLs, dataset versions, access dates, licenses and citations. Verify all dataset/API details against official documentation and actual returned records; a suggested ID is not proof of suitability. Record unresolved issues explicitly.
2. Implement the smallest scientifically sound end-to-end pipeline first. Run it on genuine data and save a versioned result bundle. Use synthetic fixtures only for unit tests, never as the default research result. Do not invent numbers, sample sizes, biological observations, metrics, references or screenshots. If a download fails, show an error or use a previously verified, clearly labelled cached snapshot. Do not silently substitute fake data.
3. Validate the analysis before designing the presentation. Build the UI from real output contracts. Every graph, metric, diagram node and downloadable table must trace to a real analysis artifact. Keep calculation logic in tested modules, separate from rendering.
4. Build the application, inspect it in a browser, exercise all core flows, run tests, fix regressions and document actual limitations. Use incremental commits and stop for owner review at major scientific decisions; when a choice is reversible, choose a sensible default and record it. Do not claim completion of a step that was not executed.
5. Teach the owner along the way: explain the rationale, mathematical/statistical assumptions, what each input/output means, how to reproduce the result, and how to defend it in an interview. Include a short self-check quiz and an interview guide with questions and answers grounded in the actual implementation. Explicitly distinguish owner contributions from AI assistance in the repository.

### Engineering baseline (adapt only with a documented reason)

- Scientific core: Python 3.11/3.12 with locked compatible dependencies; project-specific R or command-line tools where necessary. Prefer small pure functions, typed data contracts, explicit validation and deterministic seeds. Use environment locks (`uv.lock`, `renv.lock`, or an equivalent reproducible environment). Test Apple Silicon installation; provide a Linux CI path. Docker is optional unless needed for scientific tools.
- Web frontend: React + TypeScript (Vite or Next.js), accessible components, Tailwind or a small tokenized CSS system, Plotly/ECharts/Vega-Lite as appropriate; use a specialized viewer where scientifically necessary. Keep dependencies minimal. Avoid unnecessary microservices.
- Data delivery: precompute the heavy science, publish compact JSON/CSV/Parquet-derived JSON bundles with a manifest and schema version; a static frontend is a valid production architecture. If live predictions or data fetches require a service, use FastAPI with typed inputs, resource bounds, rate limiting and caching. No untrusted arbitrary URL execution or arbitrary uploaded code. Never ship secrets. Build a clear offline demonstration path based on a real cached snapshot.
- Suggested repository: `src/` (science), `scripts/` (download/run), `app/` (frontend), `tests/`, `data/README.md`, `artifacts/manifest.json`, `reports/`, `docs/`, `.github/workflows/`, `README.md`, `LICENSE`, `CITATION.cff`. Ignore large raw data; retain retrieval scripts and hashes. Include only data excerpts/bundles whose redistribution is permitted; otherwise regenerate locally. Separate code license from data licenses.
- Expose reproducible commands such as `make setup`, `make fetch`, `make analyze`, `make test`, `make dev` (or documented equivalents); one clean-clone walkthrough must work. CI runs unit/integration tests and a production build. Make failures visible. Report tool versions, data hashes, configuration, date, run ID and output schema.

### Product and visual quality bar

Create a serious scientific workbench suitable for an EMBL/biotech research portfolio. Think instrument panel + editorial scientific report, not a generic SaaS template. The first screen should make the research question, dataset, primary finding or workflow, and key limitation legible within 10 seconds. A reviewer should reach an actual result within two clicks. Design at desktop 1440 px and test at 390 px mobile; complex charts may use clearly labelled horizontal scrolling. Include a visible Methods & Provenance area.

Use a coherent design system: restrained off-white or deep navy canvas, legible sans-serif typography, monospace for identifiers/units, one primary accent, 8-point spacing, crisp borders, minimal shadows, and purposeful data-density. Use accessible contrasts, redundant labels for color-coded states, keyboard navigation, focus states, reduced motion, meaningful alt text and chart descriptions. Scientific chart palettes must convey data semantics (e.g. diverging for signed effects). Include axis labels, units, thresholds, legends, sample sizes/denominators, source and figure captions. Do not use gratuitous glassmorphism, gradients, arbitrary score gauges or decorative molecules unrelated to data.

The signature component is an interactive pipeline map (SVG or React Flow): real data input -> real processing -> real output. Nodes expose input/output counts, status, parameters, evidence, and links to the underlying table or figure. For a cached analysis use `Computed snapshot`, not animated fake progress; if executing a job live, show real job states. Provide a useful table alternative. Each view needs loading, empty, missing-data, error and retry states as appropriate. Tooltips and filters must work; distinguish filtering displayed results from recomputing the science. Provide exports that match the selected data scope; do not merely render decorative download buttons.

### Portfolio deliverables and finish gate

- Public-facing GitHub repository (owner decides publication), polished README with research question, demo link, honest results, architecture diagram, methods, limits, citations, setup, reproduction commands and screenshots of the actual running app. Include a 60–90 second screen-recording script and three screenshots (hero/workflow, detailed result, evidence/validation). No fictitious endorsements or affiliations.
- A short research report in Markdown (and optionally rendered HTML/PDF), structured as abstract, question, data, methods, results with actual figures, limitations, next steps, references. Include a concise data dictionary, test report and reproducibility manifest. Add a model card where ML is used.
- A one-paragraph CV description and two bullets using measured outcomes only. Do not invent improvement percentages, scientific discoveries or publication status. Include a 5-minute walkthrough and interview prep.
- Done means: genuine source data, deterministic analysis or documented stochastic tolerance, tested core calculations, working UI and exports, error handling, reproducibility from a clean environment, CI passing, documented sources/licenses/limitations, and a browser-verified deployment or explicit deployment blocker. Never deploy or publish without owner authorization where credentials or external actions are required. Give the owner exact remaining steps if credentials are unavailable.

Prioritize scientific correctness > reproducibility > functional interaction > visual polish > optional features. Do not sacrifice any of the first four for an ambitious extension. End your work with a factual handover: commands executed, tests actually run, artifacts produced, metrics actually observed, known issues, and next steps.
