# Proboscidea Atlas

**A reproducible comparison of the mitochondrial protein-coding genes of woolly mammoths and modern elephants, built from published NCBI records, with an interactive atlas where every number traces back to a GenBank coordinate.**

![Overview of the atlas: research question, primary finding, ML tree and pipeline map](docs/screenshots/1-overview.png)

> Independent educational project. Not affiliated with, or endorsed by, any company or institution.
> It analyses existing public sequences only and makes no functional, adaptive or de-extinction claims.

## Research question

How do the 13 mitochondrial protein-coding genes differ among sampled woolly mammoth (*Mammuthus primigenius*), Asian
elephant (*Elephas maximus*) and African savanna elephant (*Loxodonta africana*) records, and which relationships does a
maximum-likelihood analysis of these genes recover, and with what support?

## Results (run `run-6ccf42709d62`)

| | |
|---|---|
| Records | 6 elephantid mitogenomes (2 per species, each an independent individual) + mastodon outgroup; dugong for sensitivity |
| Coding sequences | 104 CDS extracted; **104/104 translations identical to GenBank** under the vertebrate mitochondrial code |
| Alignment | 13 genes, 11,373 codon-alignment sites, 970 parsimony-informative |
| Identity (nt, concatenated) | mammoth–Asian 94.41–94.44%, mammoth–African 94.14–94.16%, Asian–African 94.09–94.12%, within species 99.74–99.96% |
| Phylogeny | ML (IQ-TREE 2, gene partitions) groups **mammoth + Asian elephant**: SH-aLRT 95.2 / UFBoot 99; the NJ baseline agrees |
| Gene-tree concordance | **7 of 13** single-gene trees recover that pairing, mostly with weak support |
| Outgroup sensitivity | Dugong rooting: same topology, support drops to 73.1 / 49 |
| Reproducibility | Two full runs are byte-identical (112 files); 59 Python + 34 frontend tests pass |

Curation findings that changed the design:

* The brief listed NC_005129 and DQ316068 as two Asian elephants. NCBI's RefSeq record states it was derived from
  DQ316068, and the sequences are identical. They are one animal, so DQ316068.1 is excluded and an independent
  record (EF588275.2) was added.
* Annotation boundaries differ between records. Both mammoths end MT-ND4 at an AGA stop where elephants have GGA (Gly),
  and NC_000934.1 annotates MT-ND5 and MT-ND3 with different ends from the other African elephant. These are
  reported as observations, not interpreted functionally.

These agree qualitatively with Krause et al. (2006), Rogaev et al. (2006) and Rohland et al. (2007): mitochondrial
genomes pair the mammoth with the Asian elephant, and the three lineages split within a short interval. The short
interval is consistent with the gene-tree discordance seen here. Full write-up: [reports/REPORT.md](reports/REPORT.md).

## What the atlas lets a reviewer do

| View | What it shows |
|---|---|
| **Overview** | Question, finding with support, limitations, specimen labels, and a clickable pipeline map with real counts per stage (table alternative included) |
| **Genome map** | Circular or linear map of NC_007596.2 from its GenBank features, strands and overlapping genes in separate lanes; click a gene to open its alignment |
| **Alignments** | Windowed protein/codon alignment with sticky specimen labels, variable-site filter, keyboard navigation and a site drawer listing every record's codon, residue number and 1-based genomic coordinates |
| **Comparison** | Identity / K2P heatmap with denominators, per-gene table, and a sortable, filterable variant table whose export matches the selected filters |
| **Evolution** | ML, NJ, dugong-rooted and 13 single-gene trees; phylogram or cladogram; supports exactly as computed by IQ-TREE; monophyly queries; text alternative |
| **Methods & evidence** | Records with hashes and provenance, extraction QC, software versions, limitations, every downloadable file with its SHA-256 |

![Alignment explorer: MT-ND4 C-terminus in codon view with the site drawer open](docs/screenshots/2-alignment-site.png)

![Comparison: pairwise identity heatmap with denominators](docs/screenshots/3-evidence.png)

## Architecture

```
NCBI EFetch ──► data/raw/genbank/*.gb  (version-pinned, SHA-256 in fetch_log.json)
                       │  scripts/fetch.py  (network only here)
                       ▼
config/specimens.toml ─► src/proboscidea/pipeline.py  (reads cache only)
   records.py   record QC, duplicate-specimen and RefSeq provenance checks
   cds.py       CDS extraction (strand, joins, codon_start, transl_except)
   translate.py NCBI table 2, incomplete stops, IUPAC-aware
   align.py     MAFFT L-INS-i → codon back-translation → coordinate maps
   compare.py   identity / K2P with denominators, variant sites, syn/nonsyn
   phylo.py     IQ-TREE 2 (partitioned ML, UFBoot, SH-aLRT), NJ, Newick, RF, monophyly queries
                       │
                       ▼
artifacts/runs/<run_id>/  TSV · FASTA · Newick · IQ-TREE reports · manifest.json (hashes, versions)
                       │  publish()
                       ▼
app/public/data/  bundle.json + genes/*.json + variants.json + files/ (index.json with SHA-256)
                       │
                       ▼
app/  React + TypeScript (Vite), static build; display, filtering and export only, no science
```

## Reproduce

Requirements: macOS (Apple Silicon) or Linux x86-64, [uv](https://docs.astral.sh/uv/), Node ≥ 20, MAFFT.

```bash
brew install mafft uv        # Linux: sudo apt-get install mafft; install uv from astral.sh
```

```bash
make setup          # Python env from uv.lock, IQ-TREE 2.4.0 (checksum-verified) into ./tools, npm ci
```

```bash
make fetch-offline  # verify the committed GenBank snapshot (no network)
```

```bash
make analyze        # full analysis (~10 s) and publish the bundle to the app
```

```bash
make verify         # re-run; all artifacts must be byte-identical
```

```bash
make test           # Python + frontend tests
```

```bash
make report         # figures and reports/REPORT.md from the latest run
```

```bash
make dev            # atlas at http://localhost:5173
```

`make fetch` re-downloads from NCBI (optionally `export NCBI_EMAIL=...` first; it is never written to disk).
`make build` produces a static site in `app/dist/` that can be hosted anywhere (it uses relative paths).

## Documentation

* [DECISIONS.md](DECISIONS.md): assumptions and trade-offs, including the ones that need owner review
* [SOURCES.md](SOURCES.md): records, versions, access dates, citations, licences
* [PLAN.md](PLAN.md): milestones and acceptance criteria
* [reports/REPORT.md](reports/REPORT.md): research report with figures · [reports/TEST_REPORT.md](reports/TEST_REPORT.md)
* [docs/DATA_DICTIONARY.md](docs/DATA_DICTIONARY.md): every output column
* [docs/MENTOR_GUIDE.md](docs/MENTOR_GUIDE.md): concepts, maths, quiz, interview Q&A, walkthrough, recording script, CV text
* [CONTRIBUTIONS.md](CONTRIBUTIONS.md): what the owner did and what AI assistance did

## Limitations

Mitochondrial DNA is one maternally inherited locus, so its tree is a gene tree, not the species tree. Two
individuals per species cannot show fixed differences. Ancient-DNA consensus sequences are used as published.
Support values are not probabilities of truth. No divergence dating, no dN/dS, no functional interpretation.

## Licence and citation

Code: MIT ([LICENSE](LICENSE)). Data: NCBI GenBank/RefSeq; cite the original studies in [SOURCES.md](SOURCES.md).
Citation metadata: [CITATION.cff](CITATION.cff).
