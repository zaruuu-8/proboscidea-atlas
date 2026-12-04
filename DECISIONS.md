# DECISIONS — assumptions, trade-offs and how to defend them

Each entry: the decision, why, what it costs, and how to reverse it. "Reversible" decisions were
taken as sensible defaults; D1 and D2 needed explicit owner acceptance and were accepted on 2026-12-04.

## D1. Specimens: one record per biological individual (accepted by owner, 2026-12-04)

**Finding.** The brief lists NC_005129 and DQ316068 as two Asian elephant records. NCBI's RefSeq
comment says NC_005129.2 "was derived from DQ316068", and the pipeline confirms the two sequences
are byte-identical (same SHA-256). They are one individual. Counting both would double one
elephant's evidence and fake within-species replication.

**Decision.** Keep the RefSeq (curated annotation) as the analysis record; keep DQ316068.1 in the
manifest as `excluded_duplicate` so the decision is visible. Add EF588275.2 (Thai Asian elephant,
Maikaew et al., unpublished 2007 submission) as a second independent Asian elephant. The other two
RefSeqs come from studies independent of the DQ3160xx records (NC_007596.2 ← DQ188829.2, Krause et
al. 2006; NC_000934.1 ← AJ224821.1, Hauf et al. 2000); the pipeline verifies each identity.

**Cost.** EF588275.2 has no peer-reviewed paper attached. Its annotation passes all QC (13 CDS,
translations equal GenBank; one ambiguous base, `Y`, in MT-ND1 codon 301).
**Reverse.** Set EF588275.2 `role = "excluded_duplicate"` (or remove it) in `config/specimens.toml`.

## D2. Outgroup: American mastodon, with dugong as sensitivity (accepted by owner, 2026-12-04)

EF632344.1 (*Mammut americanum*) is from the brief's reference paper (Rohland et al. 2007), which
used it for exactly this purpose. Mastodons (Mammutidae) diverged from elephantids long before the
mammoth/elephant split, close enough for a well-behaved alignment, far enough to be a clear
outgroup. The dugong (NC_003314.1, Sirenia) is much more distant and is used only to test how
rooting with a long branch changes the result. Its own alignments are kept under `sensitivity/`.

## D3. Loci: all 13 protein-coding genes

The MVP suggestion was 3–4 genes; all 13 passed QC in all 8 records, so all are used. A gene is
included only if every record has exactly one CDS assigned to it by name, with no internal stop,
no partial ends, a valid table-2 start codon, an explained 3' end and a translation identical to
the GenBank `/translation`. rRNAs, tRNAs and the control region are not analysed (different
alignment problems, no codon structure). **Cost:** fewer sites than a whole-mitogenome analysis.

## D4. Orthology by annotation name, never by coordinates

Gene identity comes from `/gene` (then `/product`) through an alias table (COX1 = COI = CO1 ...).
Coordinates differ between records by up to ~10 bp, so position-based matching would be wrong.
Valid here because the 13 mitochondrial protein-coding genes are single-copy.

## D5. Translation details

- NCBI table 2. The record's `/transl_table` is checked (all = 2).
- The initiator codon (ATT/ATC/ATA/ATG/GTG) is rendered M at position 1 only, as GenBank does.
- Incomplete stops (`T`, `TA`, completed by polyadenylation) are excluded from translation and alignment.
- A 3' remainder that is neither T nor TA is accepted only if `/transl_except=(pos:…,aa:TERM)`
  declares it. This happens once, in NC_000934.1 MT-ND3 (the stop is annotated 6 nt later than in
  DQ316069.1, the other African elephant). The resulting C-terminal length difference is an
  annotation-boundary discrepancy and shows up as terminal gaps, not as a substitution.
- IUPAC codes: a codon is translated only if every resolution gives the same residue (`TGY` → C),
  matching NCBI. The ambiguous **nucleotide** is still excluded from nucleotide comparisons.

## D6. Alignment: protein first, then codons

MAFFT L-INS-i (`--localpair --maxiterate 1000`, one thread) on proteins, then the original codons
are threaded back. Each codon is re-translated and checked against its aligned residue. This keeps
indels in multiples of three and avoids frame-breaking nucleotide gaps. MAFFT is deterministic for
this input; that is verified by `make verify`.

## D7. Identity denominators

Identity = identical / compared, where "compared" excludes columns with a gap in either sequence
and columns with an ambiguous symbol. Gaps and ambiguities are reported in their own columns, and
an empty comparison gives `None`, never 0 or 100%. Distances: p-distance and Kimura 2-parameter
(K2P is the simplest correction separating transitions from transversions, and mitochondrial DNA
is strongly transition-biased).

## D8. Synonymous / non-synonymous: observed counts only

Codon pairs are classified only when both codons are complete and unambiguous. No dN/dS is
reported: with 2 individuals per species and saturated third positions against the outgroup, a
ratio would invite functional over-interpretation that the data cannot support.

## D9. "Mammoth pattern" wording

`focal_fixed_distinct` means: both sampled mammoth records share a state that none of the four
sampled elephant records has. It describes **these 6 records**, not the species. With n = 2 per
species, a "fixed" state may simply be unsampled variation. The UI and report say "observed in
sampled mammoth records", never "mammoth-specific".

## D10. Phylogeny

- Concatenated codon alignment (stop codons excluded; no other columns removed; 33 columns contain
  a gap in at least one record and are treated as missing data by IQ-TREE).
- Gene partitions, ModelFinder per partition (BIC), edge-linked proportional branch lengths.
  Codon-position partitions were not used: with 7 taxa, 39 partitions would be over-parameterised.
- Support: SH-aLRT (1000) and ultrafast bootstrap (1000). These measure how consistently the data
  support a split; they are **not** the probability that a clade is true.
- Seed 20261127, `-T 1` (multi-threading can change floating-point order).
- Rooted on the outgroup edge after inference (`-o`), with the root placed at the middle of that edge for drawing.
- Baseline: neighbor-joining on K2P distances, no support values.
- Per-gene trees and a dugong-rooted tree are reported as sensitivity analyses. No topology is
  forced; all monophyly statements are queries evaluated on the inferred trees.
- No dating: no calibrations are used, so branch lengths are substitutions/site only.

**Known limitation.** MT-ATP8/MT-ATP6 and MT-ND4L/MT-ND4 overlap on the genome, so a few dozen
nucleotides appear in two partitions. This is common practice for concatenated mitochondrial
genes; it slightly overweights those sites.

## D11. Reference coordinates

Variant and genome-map coordinates refer to NC_007596.2 (mammoth RefSeq) in 1-based inclusive
GenBank convention. Internally Biopython uses 0-based half-open positions; conversion happens in
one function (`cds.to_display`) and is round-trip tested against the raw sequence.

## D12. Determinism tolerance

All TSV/FASTA/Newick/JSON outputs must be byte-identical across runs. IQ-TREE's reports are
compared after removing time stamps and printed model weights below 1e-300, which vary in their
last digits (subnormal floating-point noise for weights that are effectively zero). IQ-TREE `.log` files are a
diagnostic search trace; in one of roughly ten repeated runs a log line differed while every result file was identical.
A log difference is therefore printed as a warning, and only result files can fail `make verify`.

## D13. Data in the repository

The 12 GenBank flat files (464 KB) are committed as a verified, hashed snapshot so the analysis
runs offline. NCBI places no restrictions on use or redistribution of GenBank data (see
SOURCES.md). Third-party binaries (IQ-TREE) are not committed; a script installs a checksummed copy.

## D14. Privacy of artifacts

IQ-TREE logs record the host name and absolute paths. The pipeline runs IQ-TREE with relative
paths and redacts the host line, so published artifacts contain no machine-specific information.

## D15. Observations that are annotation-linked (reported, not over-interpreted)

- MT-ND4: both mammoth records have AGA (a stop in table 2) at the codon where the elephants and
  mastodon have GGA (Gly), so the annotated mammoth protein is 4 residues shorter
  (NC_007596.2:11529–11531). Because the CDS ends there, the difference appears as terminal gaps,
  not as a row in `variants.tsv`. G→A is the classic post-mortem damage substitution in ancient
  DNA, but two independently sequenced specimens sharing it argues against damage. No functional
  inference is made.
- MT-ND3 in NC_000934.1: see D5.
- MT-ND5 in NC_000934.1 starts at an ATA codon 9 nt upstream of the ATC start annotated in the
  other African elephant record (DQ316069.1, 11736) and in all other records, giving 3 extra
  N-terminal residues. Same pattern as ND3: the 1999/2000 annotation of this record draws gene
  boundaries differently. These are terminal gap columns, excluded from identity denominators.

Lesson for the owner: annotation boundaries are a data-quality issue in their own right. Two
records of the same species can differ at a gene end purely because of how they were annotated.
