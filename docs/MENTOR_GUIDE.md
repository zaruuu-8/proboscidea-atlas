# Mentor guide: understand, reproduce and defend this project

Written for the project owner. Read it alongside the code: each section names the module that implements it.
Numbers quoted here come from run `run-6ccf42709d62`; if you re-run with different inputs, read them from `reports/REPORT.md`.

---

## 1. The biology in five minutes

**Mitochondrial DNA (mtDNA).** A ~16.5–17 kb circular genome in each mitochondrion. In mammals it encodes 13 proteins
(all subunits of the respiratory chain: ND1–6 and ND4L for complex I, CYTB for complex III, CO1–3 for complex IV,
ATP6/ATP8 for ATP synthase), 22 tRNAs and 2 rRNAs, plus a non-coding control region (D-loop).

**Why mtDNA for mammoths?** Thousands of copies per cell survive far better in ancient bone than nuclear DNA, which
is why the first complete mammoth genomes (2006) were mitochondrial.

**Its limits, which you must state yourself before an interviewer does:**
- It is inherited only from the mother and does not recombine, so the whole molecule has **one** genealogy. A tree
  from it is a *gene tree*, which can differ from the *species tree* through incomplete lineage sorting or hybridisation.
- Two individuals per species tell you almost nothing about variation within a species.

**Genetic code table 2.** Vertebrate mitochondria read some codons differently from the "standard" code (table 1):
ATA = Met (not Ile), TGA = Trp (not stop), AGA/AGG = stop (not Arg). Get this wrong and every TGA becomes a fake
premature stop. `src/proboscidea/translate.py`, tested in `tests/test_translate.py`.

**Incomplete stop codons.** Several mitochondrial genes end in just `T` or `TA`. The full `TAA` stop is created only
after the mRNA is polyadenylated. Those trailing bases are not a codon, so the pipeline removes them before alignment.

## 2. Key decisions and how to defend them

| Decision | One-sentence defence |
|---|---|
| One record per individual (DQ316068 excluded) | NCBI says NC_005129.2 was derived from DQ316068 and the sequences are identical; counting both would fake replication. |
| Mastodon outgroup | Same family-level outgroup as the reference paper; close enough to align cleanly, clearly outside Elephantidae. |
| Dugong as sensitivity only | A very distant outgroup sits on a long branch and can distort rooting; I tested this rather than assuming it. |
| Orthology by gene name | The 13 mt protein genes are single-copy and well annotated; coordinates differ by up to ~10 bp between records, so position-matching would be wrong. |
| Align proteins, then thread codons | Keeps indels in multiples of three and every codon intact, so synonymous/non-synonymous calls stay valid. |
| Identity excludes gaps/ambiguity | An indel or an `N` is not evidence of identity or difference at that base; reporting the denominator lets anyone recompute it. |
| K2P distance | Corrects for multiple hits with separate transition/transversion rates; mtDNA is strongly transition-biased (603 vs 29 between NC_007596.2 and NC_005129.2). |
| Gene partitions + ModelFinder | Genes evolve at different rates and with different base composition; BIC penalises extra parameters. |
| SH-aLRT + UFBoot | Two different measures of branch support; agreement between them is more convincing than either alone. |
| No dN/dS, no dating | n = 2 per species, saturated third positions vs the outgroup, no calibrations: the numbers would be over-interpreted. |

## 3. The maths you should be able to write on a whiteboard

**Identity and p-distance.** For two aligned sequences, let *C* be the number of columns where both carry an unambiguous
symbol, and *I* the identical ones. identity = *I*/*C*, p = 1 − identity. Gap or ambiguous columns are not in *C*.
If *C* = 0 the identity is undefined. `compare.pairwise`.

**Kimura 2-parameter (1980).** With *P* = transitions/*C* and *Q* = transversions/*C*:
`d = −½ ln(1 − 2P − Q) − ¼ ln(1 − 2Q)`. It is undefined when a log argument ≤ 0 (saturation). Transitions are
A↔G and C↔T (purine↔purine, pyrimidine↔pyrimidine). `compare.kimura_2p`, hand-checked in `tests/test_compare_align.py`.

**Neighbor-joining (Saitou & Nei 1987).** Repeatedly join the pair minimising
`Q(i,j) = (n−2)·d(i,j) − Σₖd(i,k) − Σₖd(j,k)`. On additive distances it recovers the true tree exactly; the test uses a
textbook 4-taxon example. `phylo.neighbor_joining`.

**Maximum likelihood.** Choose the tree and branch lengths that maximise P(alignment | tree, model). The substitution
model (e.g. HKY+F+G4: transition/transversion ratio, empirical base frequencies, gamma-distributed rate variation with
4 categories) describes how bases change along branches.

**Ultrafast bootstrap (UFBoot).** Resamples alignment columns with replacement and asks how often a clade reappears.
95 is the recommended threshold for UFBoot, which is less conservative than the standard bootstrap's 70.
**SH-aLRT** tests whether a branch's likelihood gain is significant; ≥80 is the usual threshold. Neither is the
probability that a clade is true.

**Robinson–Foulds distance.** The number of bipartitions found in one unrooted tree but not the other. RF = 0 means same topology.

## 4. What the results say, and what they don't

- The concatenated ML tree groups mammoth with the Asian elephant (SH-aLRT 95.2 / UFBoot 99); NJ agrees (RF 0).
- Only 7 of 13 single-gene trees agree, mostly with weak support. **Interpretation:** the internal branch is short
  (~0.0099 substitutions/site), so single genes carry little signal for it and the concatenated analysis pools that signal.
  This matches the original papers' description of three lineages splitting within a short interval.
- Replacing the mastodon with the dugong keeps the topology but drops support to 73.1/49. **Interpretation:** outgroup
  choice matters when the internal branch is short.
- The MT-ND4 observation (AGA stop in both mammoths where elephants have GGA) is a fact about the sequences. Saying
  anything about protein function would be over-interpretation.

## 5. Reproduce it yourself

```bash
make setup         # uv sync, IQ-TREE 2.4.0 (checksummed), npm ci
make fetch-offline # verify the 12 cached GenBank files against their hashes
make analyze       # ~10 s on an M-series Mac
make verify        # second run must reproduce all 112 artifact files
make test          # 59 Python + 34 frontend tests
make report        # regenerate figures and REPORT.md from the run
make dev           # http://localhost:5173
```

Then break something on purpose to learn how the guards work: change `transl_table` handling to table 1 and watch the
tests fail; add DQ316068.1 as `role = "analysis"` in `config/specimens.toml` and watch the manifest validation refuse it.

## 6. Self-check quiz (answers at the end)

1. Why would translating MT-CO1 with the standard genetic code produce premature stops?
2. A CDS is 1,378 nt long. What do you expect at its 3′ end, and what does the pipeline do with it?
3. Why are NC_005129.2 and DQ316068.1 not two data points?
4. Pair X has identity 99.9% from 300 compared sites; pair Y 99.0% from 11,000. Which comparison would you trust more, and why must you report both numbers?
5. UFBoot = 99 for a clade. Does that mean a 99% chance the clade is correct?
6. Why could the dugong outgroup *lower* support for an ingroup node?
7. What does `focal_fixed_distinct` mean, and why is "mammoth-specific mutation" the wrong phrase?
8. Why align proteins rather than nucleotides for coding genes?
9. MT-ND6 is on the reverse strand. How does the coordinate map represent codon positions there?
10. What would you need to estimate divergence times, and why does this project not do it?

## 7. Interview questions and answers

**"Walk me through your pipeline."**
Records are version-pinned and fetched from NCBI with a hashed cache. Each record goes through QC, and RefSeq-to-source
identity is checked to catch duplicated individuals. All 13 protein-coding CDS are extracted by gene name with strand,
joins and codon_start handled, then translated with table 2, and every translation matched GenBank's own. Proteins are
aligned with MAFFT L-INS-i and the codons threaded back. I compute identities with explicit denominators, call variable
sites with reference coordinates, and build a gene-partitioned IQ-TREE ML tree with an NJ baseline, per-gene trees and
an outgroup-sensitivity tree. Everything is deterministic and tested, and the web atlas only displays these outputs.

**"What was the hardest data problem?"**
Two things. First, the brief's suggested Asian elephant records turned out to be the same individual, and I caught it
from the RefSeq provenance comment and a sequence hash. Second, annotation boundaries: one African elephant record
annotates ND5 three codons longer and ND3 with a `/transl_except` stop. I handled both explicitly and documented them
instead of silently trimming.

**"How do you know your code is right?"**
Synthetic unit tests cover the tricky cases (reverse strand, joins across the origin, table-2 codons, incomplete stops,
ambiguity, gap denominators, NJ on an additive tree). Integration tests check every one of the 104 translations against
GenBank, every aligned codon and every variant row against the raw genome sequence, and that tree supports equal
IQ-TREE's output. The UI tests compare displayed values with the TSVs. Two full runs give byte-identical outputs.

**"Your single-gene trees disagree. Is your result wrong?"**
No. It is expected when an internal branch is short relative to the per-gene signal; the weakly supported gene trees are
mostly noise around that branch. The concatenated tree is well supported, but it is still one locus, so I would not call
it the species tree without nuclear data.

**"What would you do next?"**
Add the 2025 Asian elephant mitogenomes for real within-species sampling, run an AU topology test of the three
alternative pairings, and do a separately scoped nuclear-ortholog analysis to contrast with the mitochondrial signal.

**"Why didn't you compute dN/dS?"**
With two individuals per species, saturated third positions against the outgroup and no hypothesis to test, a ratio
would mostly invite over-interpretation. I report observed synonymous and non-synonymous codon counts instead.

**"What did you do, and what did the AI do?"** See `CONTRIBUTIONS.md`. Answer honestly and specifically.

## 8. Five-minute walkthrough (talk track)

1. *(30 s)* Question and scope on the Overview: mitochondrial genes only, observed differences only.
2. *(45 s)* Specimen labels: point at the struck-through DQ316068.1 and explain the duplicate.
3. *(45 s)* Pipeline map: click CDS extraction (104 CDS, all matching GenBank), then Alignment.
4. *(60 s)* Genome map → click ND4 → codon view at column 455: the mammoth AGA stop. Open the site drawer to show the coordinates.
5. *(45 s)* Comparison: click the mammoth vs Asian elephant cell and show the denominator and the transition bias.
6. *(60 s)* Evolution: ML tree, then the per-gene table (7/13), then the dugong tree (73.1/49), and what that means.
7. *(15 s)* Methods: downloads with hashes, `make verify`, limitations.

## 9. 60–90 second screen-recording script

| Time | Screen | Voice-over |
|---|---|---|
| 0–10 s | Overview hero | "This atlas compares the 13 mitochondrial protein-coding genes of woolly mammoths and modern elephants, using only published NCBI records." |
| 10–22 s | Specimen labels | "Curation first: two of the suggested records were the same Asian elephant, so one was excluded and an independent animal added." |
| 22–35 s | Pipeline map, click nodes | "Every stage shows its real counts: 104 coding sequences, all translating exactly as in GenBank, 13 alignments, 2,007 variable sites." |
| 35–55 s | Genome map → ND4 → codon view, drawer | "Any difference can be traced to its source coordinate. Here both mammoths have a stop codon where elephants code glycine." |
| 55–75 s | Evolution, per-gene table, dugong | "The concatenated tree pairs mammoth with Asian elephant, but only 7 of 13 genes agree, and a distant outgroup weakens support." |
| 75–90 s | Methods, downloads | "Everything is reproducible: one command re-runs the analysis and must produce byte-identical files." |

## 10. CV text (measured outcomes only)

**Paragraph.** Built *Proboscidea Atlas*, a reproducible comparative-genomics pipeline and interactive web atlas for
published mitochondrial genomes of woolly mammoths and elephants (Python, Biopython, MAFFT, IQ-TREE 2, React/TypeScript).
The pipeline curates version-pinned NCBI records, extracts and translates all 13 mitochondrial protein-coding genes,
builds codon-aware alignments with genome-coordinate maps, and infers partitioned maximum-likelihood phylogenies with
per-gene and outgroup-sensitivity analyses.

**Bullets.**
- Detected that two NCBI records suggested as independent Asian elephants were the same individual (identical sequence,
  RefSeq provenance) and replaced one; validated all 104 coding-sequence translations against GenBank annotations.
- Recovered the mammoth–Asian elephant mitochondrial pairing (SH-aLRT 95.2 / UFBoot 99) across 11,373 codon sites,
  quantified gene-tree discordance (7 of 13 genes agree), and made the full analysis byte-for-byte reproducible with
  93 automated tests.

---

### Quiz answers

1. TGA means Trp in vertebrate mitochondria but stop in the standard code, so every Trp codon written TGA would read as a stop.
2. A length that is not a multiple of 3 (1,378 = 459×3 + 1) suggests an incomplete stop: the final `T` becomes TAA after
   polyadenylation. The pipeline excludes it from translation and alignment and records `incomplete:T`.
3. They are the same animal: NCBI's RefSeq comment says one was derived from the other, and the sequences are byte-identical.
4. Y. 300 sites is a small denominator (one difference changes the value by 0.33 points); the denominator tells the reader how much evidence is behind the percentage.
5. No. It means the clade appeared in about 99% of bootstrap-like replicates under the model: a measure of signal
   consistency, not of truth. Model misspecification can give high support to a wrong clade.
6. The long dugong branch attaches with much uncertainty, and the root position interacts with the short internal branch,
   adding noise exactly where the signal is weakest.
7. Both sampled mammoths share a base absent from all four sampled elephants. With n = 2 per species we cannot say the
   state is specific to, or fixed in, the species.
8. Protein alignment keeps gaps in whole codons and is more reliable at these divergences, because synonymous changes
   don't confuse it. Threading codons back keeps the nucleotide detail.
9. Codon positions map to descending genomic coordinates (g1 > g2 > g3), and the codon is the reverse complement of the
   genome bases. The round-trip test checks exactly that.
10. Calibrations (fossil or radiometric dates) and a clock model (e.g. BEAST, MCMCTree). Without them, branch lengths are only substitutions per site.
