# SOURCES — data, software, citations and licences

All records were retrieved and checked on **2026-11-27** via NCBI E-utilities EFetch
(`db=nuccore, rettype=gb`). Exact retrieval times and SHA-256 hashes of every file are in
`data/raw/genbank/fetch_log.json`; sequence hashes and QC results are in `records.tsv` of each run.

## Sequence records

| Accession.version | Organism | Length (bp) | Role | Study | Record |
|---|---|---|---|---|---|
| NC_007596.2 | *Mammuthus primigenius* | 16,770 | analysis, coordinate reference | RefSeq derived from DQ188829.2; Krause et al. 2006 | https://www.ncbi.nlm.nih.gov/nuccore/NC_007596.2 |
| DQ316067.1 | *Mammuthus primigenius* | 16,842 | analysis | Rogaev et al. 2006 | https://www.ncbi.nlm.nih.gov/nuccore/DQ316067.1 |
| NC_005129.2 | *Elephas maximus* | 16,902 | analysis | RefSeq derived from DQ316068.1; Rogaev et al. 2006 | https://www.ncbi.nlm.nih.gov/nuccore/NC_005129.2 |
| DQ316068.1 | *Elephas maximus* | 16,902 | excluded duplicate (identical to NC_005129.2) | Rogaev et al. 2006 | https://www.ncbi.nlm.nih.gov/nuccore/DQ316068.1 |
| EF588275.2 | *Elephas maximus* | 16,847 | analysis | Maikaew et al., unpublished submission (2007) | https://www.ncbi.nlm.nih.gov/nuccore/EF588275.2 |
| NC_000934.1 | *Loxodonta africana* | 16,866 | analysis | RefSeq derived from AJ224821.1; Hauf et al. 2000 | https://www.ncbi.nlm.nih.gov/nuccore/NC_000934.1 |
| DQ316069.1 | *Loxodonta africana* | 16,913 | analysis | Rogaev et al. 2006 | https://www.ncbi.nlm.nih.gov/nuccore/DQ316069.1 |
| EF632344.1 | *Mammut americanum* | 16,469 | primary outgroup | Rohland et al. 2007 | https://www.ncbi.nlm.nih.gov/nuccore/EF632344.1 |
| NC_003314.1 | *Dugong dugon* | 16,850 | sensitivity outgroup | RefSeq derived from AJ421723.1; Arnason et al. 2002 | https://www.ncbi.nlm.nih.gov/nuccore/NC_003314.1 |
| DQ188829.2, AJ224821.1, AJ421723.1 | — | — | provenance check only (RefSeq source records) | as above | NCBI nuccore |

Candidates considered but not used: NC_035800.1 / KY364233.1 and OP414586.1 / OP414587.1
(*Mammut americanum*): EF632344.1 was preferred because it is the record from the reference paper.
A 2025 set of Asian elephant mitogenomes (PQ720729–PQ720758) exists and is a natural extension (see README).

**Data licence.** NCBI: "NCBI itself places no restrictions on the use or distribution of the data
contained therein. Nor do we accept data when the submitter has requested restrictions on reuse or
redistribution." Some submitters may claim rights in their original data; cite the original studies.
Policy: https://www.ncbi.nlm.nih.gov/home/about/policies/

## Literature (DOIs and PubMed IDs verified against PubMed on 2026-11-27)

1. Krause J, Dear PH, Pollack JL, *et al.* (2006). Multiplex amplification of the mammoth mitochondrial genome and the evolution of Elephantidae. *Nature* 439:724–727. doi:10.1038/nature04432 · PMID 16362058
2. Rogaev EI, Moliaka YK, Malyarchuk BA, *et al.* (2006). Complete mitochondrial genome and phylogeny of Pleistocene mammoth *Mammuthus primigenius*. *PLoS Biol* 4(3):e73. doi:10.1371/journal.pbio.0040073 · PMID 16448217
3. Rohland N, Malaspinas A-S, Pollack JL, *et al.* (2007). Proboscidean mitogenomics: chronology and mode of elephant evolution using mastodon as outgroup. *PLoS Biol* 5(8):e207. doi:10.1371/journal.pbio.0050207 · PMID 17676977
4. Hauf J, Waddell PJ, Chalwatzis N, Joger U, Zimmermann FK (2000). The complete mitochondrial genome sequence of the African elephant (*Loxodonta africana*), phylogenetic relationships of Proboscidea to other mammals and D-loop heteroplasmy. *Zoology* 102:184–195. (No DOI/PMID listed in the GenBank record.)
5. Arnason U, Adegoke JA, Bodin K, *et al.* (2002). Mammalian mitogenomic relationships and the root of the eutherian tree. *PNAS* 99(12):8151–8156. doi:10.1073/pnas.102164299 · PMID 12034869

Methods references:

6. Katoh K, Standley DM (2013). MAFFT multiple sequence alignment software version 7. *Mol Biol Evol* 30:772–780. doi:10.1093/molbev/mst010
7. Minh BQ, Schmidt HA, Chernomor O, *et al.* (2020). IQ-TREE 2. *Mol Biol Evol* 37:1530–1534. doi:10.1093/molbev/msaa015
8. Kalyaanamoorthy S, *et al.* (2017). ModelFinder. *Nat Methods* 14:587–589. doi:10.1038/nmeth.4285
9. Hoang DT, *et al.* (2018). UFBoot2. *Mol Biol Evol* 35:518–522. doi:10.1093/molbev/msx281
10. Chernomor O, von Haeseler A, Minh BQ (2016). Terrace aware data structure for phylogenomic inference from supermatrices. *Syst Biol* 65:997–1008. doi:10.1093/sysbio/syw037
11. Guindon S, *et al.* (2010). New algorithms and methods to estimate maximum-likelihood phylogenies (SH-aLRT). *Syst Biol* 59:307–321. doi:10.1093/sysbio/syq010
12. Kimura M (1980). A simple method for estimating evolutionary rates of base substitutions. *J Mol Evol* 16:111–120. doi:10.1007/BF01731581
13. Saitou N, Nei M (1987). The neighbor-joining method. *Mol Biol Evol* 4:406–425. doi:10.1093/oxfordjournals.molbev.a040454
14. Cock PJA, *et al.* (2009). Biopython. *Bioinformatics* 25:1422–1423. doi:10.1093/bioinformatics/btp163

Methods DOIs 6–14 are standard citations quoted from the tools' own documentation and were not
re-checked against PubMed in this session. Verify them before formal submission.

## Software

| Tool | Version | Licence | Source |
|---|---|---|---|
| Python | 3.12 | PSF | python.org |
| Biopython | 1.88 | Biopython / BSD-3 | https://biopython.org |
| MAFFT | 7.526 | BSD | https://mafft.cbrc.jp/alignment/software/ (Homebrew / apt) |
| IQ-TREE | 2.4.0 (macOS-arm zip SHA-256 e3a2cc1f…0b81; Linux-intel tar.gz SHA-256 49c58e26…2f1b) | GPL-2.0 | https://github.com/iqtree/iqtree2/releases/tag/v2.4.0 |
| uv | 0.13.10 | Apache-2.0/MIT | https://docs.astral.sh/uv/ |
| NCBI E-utilities | — | public service | https://www.ncbi.nlm.nih.gov/books/NBK25501/ |

Exact versions used for a run are recorded in that run's `manifest.json`.
