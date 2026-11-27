# Mitochondrial protein-coding genes of woolly mammoths and modern elephants: a reproducible comparison of published records

*Independent educational project. Run `run-6ccf42709d62`, generated 2026-11-27T00:36:54Z by `scripts/build_report.py`; every number below is read from that run.*

## Abstract

Published mitochondrial genomes of two woolly mammoths, two Asian elephants and two African savanna elephants
were compared with an American mastodon outgroup across all 13 mitochondrial protein-coding genes
(11,373 aligned codon-alignment sites, 970 parsimony-informative). Curation found
that one suggested Asian elephant record duplicated another individual, so an independent record was substituted.
All 104 extracted coding sequences translate identically to their GenBank annotations under the vertebrate
mitochondrial code. Mammoth and Asian elephant records share 94.41%–94.44% nucleotide identity, compared with
94.14%–94.16% for mammoth versus African elephant. The concatenated maximum-likelihood tree recovers **woolly mammoth + Asian elephant** as sister lineages (SH-aLRT 95.2%, UFBoot 99%), with the African elephant records outside them. 7 of 13 single-gene trees recover
the same pairing, and replacing the mastodon with a distant dugong outgroup lowers support for it
(SH-aLRT 73.1%, UFBoot 49%). These results describe one maternally inherited locus in six individuals
and support no functional or adaptive conclusion.

## 1. Question

How do the 13 mitochondrial protein-coding genes differ among sampled woolly mammoth, Asian elephant and African savanna elephant records, and which relationships does a maximum-likelihood analysis of these genes recover, with what support?

Scope limits, fixed before analysis: mitochondrial DNA only (not a species tree); observed differences only
(no functional, adaptive or phenotypic inference); no divergence dating; no claims about de-extinction.

## 2. Data

| Record | Species | Length (bp) | Role | Study |
|---|---|---|---|---|
| [NC_007596.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_007596.2) | *Mammuthus primigenius* | 16,770 | analysis | doi:10.1038/nature04432 |
| [DQ316067.1](https://www.ncbi.nlm.nih.gov/nuccore/DQ316067.1) | *Mammuthus primigenius* | 16,842 | analysis | doi:10.1371/journal.pbio.0040073 |
| [NC_005129.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_005129.2) | *Elephas maximus* | 16,902 | analysis | doi:10.1371/journal.pbio.0040073 |
| [DQ316068.1](https://www.ncbi.nlm.nih.gov/nuccore/DQ316068.1) | *Elephas maximus* | 16,902 | excluded duplicate | doi:10.1371/journal.pbio.0040073 |
| [EF588275.2](https://www.ncbi.nlm.nih.gov/nuccore/EF588275.2) | *Elephas maximus* | 16,847 | analysis | Maikaew U. et al. The Study of Nucleotide Arrangement of Mitochondrial DNA in Thai Elephants. Unpublished GenBank submission (2007) |
| [NC_000934.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_000934.1) | *Loxodonta africana* | 16,866 | analysis | Hauf J. et al. (2000) The complete mitochondrial genome sequence of the African elephant. Zoology 102:184-195 |
| [DQ316069.1](https://www.ncbi.nlm.nih.gov/nuccore/DQ316069.1) | *Loxodonta africana* | 16,913 | analysis | doi:10.1371/journal.pbio.0040073 |
| [EF632344.1](https://www.ncbi.nlm.nih.gov/nuccore/EF632344.1) | *Mammut americanum* | 16,469 | analysis | doi:10.1371/journal.pbio.0050207 |
| [NC_003314.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_003314.1) | *Dugong dugon* | 16,850 | sensitivity | doi:10.1073/pnas.102164299 |

Curation decisions (details in `DECISIONS.md`):

* **Duplicate specimen.** NCBI states that NC_005129.2 was derived from DQ316068.1, and the pipeline found the two sequences
  identical (SHA-256). Both were suggested in the project brief as separate Asian elephant records. DQ316068.1 is retained
  only as an excluded duplicate, and EF588275.2 (an independent Thai Asian elephant) was added.
* **Provenance checks.** NC_007596.2 and NC_000934.1 are identical to their GenBank sources (DQ188829.2, AJ224821.1),
  which come from studies independent of the DQ3160xx records.
* **Outgroup.** EF632344.1 (*Mammut americanum*) is the outgroup used by Rohland et al. (2007). The dugong (NC_003314.1)
  is used only for an outgroup-sensitivity analysis.

## 3. Methods

1. **Retrieval.** NCBI EFetch, GenBank format, version-pinned, ≤3 requests/s, SHA-256 per file. The analysis reads only the cache.
2. **CDS extraction.** All CDS features assigned to the 13 canonical genes by name (aliases normalised), extracted through
   their own locations (reverse strand, joins, `codon_start`), translated with NCBI table 2. Incomplete
   stops (T/TA) excluded; IUPAC codes translated only when unambiguous at the amino-acid level; `/transl_except` honoured.
   A gene is included only if every record has one CDS without internal stops, partial ends or translation mismatches.
3. **Alignment.** MAFFT v7.526 L-INS-i on proteins (`--localpair --maxiterate 1000 --amino --thread 1 --quiet`); codons threaded back with
   per-codon verification; every aligned codon mapped to its original 1-based coordinates.
4. **Comparison.** Pairwise identity = identical/compared sites, excluding gap and ambiguous columns (reported separately);
   p-distance and Kimura 2-parameter distance; observed synonymous/non-synonymous codon differences (no dN/dS).
5. **Phylogeny.** IQ-TREE 2.4.0 on the concatenated codon alignment,
   one partition per gene, ModelFinder (BIC) per partition, 1000 ultrafast bootstrap and 1000 SH-aLRT replicates,
   seed 20261127, one thread, rooted on the mastodon. Baseline: neighbor-joining on K2P distances.
   Sensitivity: one tree per gene; dugong-rooted tree. Topologies are compared by Robinson–Foulds distance; no topology is constrained.
6. **Reproducibility.** `make verify` re-runs the whole pipeline and requires byte-identical outputs (time stamps excluded).

## 4. Results

### 4.1 Extraction and alignment

104 CDS were extracted from 8 records (13 per record); 104 translations are identical to the GenBank `/translation`
qualifier. All 13 genes passed QC. The protein alignments total 3,791 columns
(11 containing a gap). Annotation-boundary differences, not substitutions, explain the gaps:

* MT-ND4: both mammoth records carry AGA (a stop codon in table 2) at the codon where all elephants and the mastodon
  carry GGA (Gly), so the annotated mammoth protein is four residues shorter (NC_007596.2:11529–11531).
* NC_000934.1 (African elephant, annotated 1998–2000) starts MT-ND5 three codons upstream and ends MT-ND3 two codons
  downstream (via `/transl_except`) of the other African elephant record.

### 4.2 Pairwise identity (Figure 2)

| Comparison | Nucleotide identity (concatenated) | Compared sites (example pair) |
|---|---|---|
| Within mammoth | 99.74% | 11,340 |
| Within Asian elephant | 99.96% | 11,351 |
| Within African elephant | 99.90% | 11,355 |
| Mammoth vs Asian elephant | 94.41%–94.44% | 11,340 |
| Mammoth vs African elephant | 94.14%–94.16% | 11,340 |
| Asian vs African elephant | 94.09%–94.12% | 11,352 |

For the reference pair NC_007596.2 vs NC_005129.2: 632 differences, of which 603 transitions
and 29 transversions (K2P = 0.0589); 517 codons differ synonymously
and 101 non-synonymously. The strong transition bias is typical of mammalian mitochondrial DNA.

![Pairwise identity](figures/fig2_identity.png)

### 4.3 Variable sites (Figure 4)

2,007 nucleotide positions vary across the seven records; 1,000 vary among the six elephantid records.
384 protein alignment columns vary (164 among elephantids). At 302 nucleotide and 48 amino-acid
columns, both sampled mammoth records share a state that none of the four sampled elephants has; 70 of those
nucleotide sites lie in codon columns classified as non-synonymous across the seven records (the specific base change at
such a site need not itself alter the amino acid; the 48 amino-acid columns are the direct count). With two individuals per species these are observations about the
sampled records, not fixed species differences, and no functional effect is inferred.

![Variation per gene](figures/fig4_variation.png)

### 4.4 Phylogeny (Figures 1 and 3)

The concatenated maximum-likelihood tree recovers **woolly mammoth + Asian elephant** as sister lineages (SH-aLRT 95.2%, UFBoot 99%), with the African elephant records outside them. The model selected per gene was `TN+F+G4:MT_ND1,HKY+F+G4:MT_ND2,HKY+F+G4:MT_CO1,HKY+F+I:MT_CO2,HKY+F:MT_ATP8,HKY+F:MT_ATP6,HKY+F+G4:MT_CO3,HKY+F+G4:MT_ND3,HKY+F:MT_ND4L,HKY+F+G4:MT_ND4,HKY+F+I:MT_ND5,HKY+F+I:MT_ND6,HKY+F+I:MT_CYB`; log-likelihood -24347.5792.
The neighbor-joining baseline recovers the same pairing
(RF distance to the ML tree: 0). Each species' two records form a clade with 100/100 support.

![Concatenated ML tree](figures/fig1_ml_tree.png)

Single genes disagree. 7 of 13 gene trees recover woolly mammoth + Asian elephant;
the others favour a different pairing, mostly with low support:

| Gene | Pairing recovered | SH-aLRT / UFBoot | Parsimony-informative sites |
|---|---|---|---|
| MT-ND5 | woolly mammoth + Asian elephant | 90.1 / 92.0 | 166 |
| MT-ND4 | woolly mammoth + Asian elephant | 72.0 / 51.0 | 146 |
| MT-CYB | woolly mammoth + African elephant | 82.8 / 68.0 | 108 |
| MT-CO1 | woolly mammoth + African elephant | 59.8 / 54.0 | 98 |
| MT-ND2 | woolly mammoth + African elephant | 0.0 / 42.0 | 90 |
| MT-ND1 | Asian + African elephant | 81.4 / 77.0 | 83 |
| MT-CO3 | woolly mammoth + Asian elephant | 98.1 / 78.0 | 61 |
| MT-CO2 | woolly mammoth + Asian elephant | 64.8 / 54.0 | 53 |
| MT-ATP6 | woolly mammoth + Asian elephant | 92.5 / 92.0 | 49 |
| MT-ND6 | woolly mammoth + Asian elephant | 54.8 / 48.0 | 46 |
| MT-ND3 | woolly mammoth + African elephant | 0.0 / 39.0 | 37 |
| MT-ND4L | woolly mammoth + Asian elephant | 52.4 / 60.0 | 19 |
| MT-ATP8 | Asian + African elephant | 68.7 / 64.0 | 14 |

![Per-gene trees](figures/fig3_per_gene.png)

**Outgroup sensitivity.** With the dugong as the only outgroup, the same topology is recovered (RF = 0
on the six shared elephantids) but support for woolly mammoth + Asian elephant drops to SH-aLRT 73.1% / UFBoot 49%.
A very distant outgroup attaches by a long branch (here 3.41 substitutions/site in total)
and adds noise at the root of a short internal branch.

## 5. Comparison with the literature

The mitochondrial pairing of mammoth with the Asian elephant agrees with the mitogenome analyses of Krause et al. (2006)
and Rogaev et al. (2006), and with Rohland et al. (2007), who used the same mastodon record as outgroup and emphasised
that the three elephantid lineages split within a short interval (their calibrated estimates are about 7.6 and 6.7 million
years ago; this project does no dating). A short internal branch is consistent with the gene-tree discordance found
here. (Conclusions of the three studies were checked against their PubMed abstracts; read the full papers before citing.) This project goes beyond those studies only in its reproducibility tooling. It
re-analyses a subset of their data with current software and does not add new sequences.

## 6. Limitations

* One locus. mtDNA is inherited as a single maternal unit, so this is one gene tree, not the species tree.
* Small samples. Two individuals per species cannot establish fixed differences or within-species diversity.
* Ancient DNA. The mammoth sequences are published consensus sequences; post-mortem damage cannot be assessed from them.
* Annotation dependence. Genes are defined by the submitters' annotations, and boundaries differ between records (§4.1).
* Overlapping genes (ATP8/ATP6, ND4L/ND4) put a few nucleotides into two partitions.
* Support values are measures of signal in these data under the stated models, not probabilities that a clade is true.
* No dates and no functional analysis were attempted.

## 7. Next steps

1. Add more independent individuals, for example the 2025 set of Asian elephant mitogenomes (PQ720729–PQ720758), to describe within-species variation properly.
2. Codon-position partitioning and a site-heterogeneous model as further model-sensitivity checks.
3. A separate, well-scoped nuclear analysis (Ensembl Compara orthologs) to contrast mitochondrial and nuclear signal.
4. A topology test (e.g. AU test in IQ-TREE) of the three alternative elephantid pairings.

## References

See `SOURCES.md` for full citations, DOIs and data licences. Key studies: Krause et al. 2006 (doi:10.1038/nature04432);
Rogaev et al. 2006 (doi:10.1371/journal.pbio.0040073); Rohland et al. 2007 (doi:10.1371/journal.pbio.0050207);
Hauf et al. 2000 (Zoology 102:184–195); Arnason et al. 2002 (doi:10.1073/pnas.102164299); Katoh & Standley 2013 (MAFFT);
Minh et al. 2020 (IQ-TREE 2).
