# Data dictionary

All files are written by `src/proboscidea/pipeline.py` into `artifacts/runs/<run_id>/`. The published
copies live in `app/public/data/files/`. Coordinates are **1-based, inclusive** (GenBank convention) unless stated.
Missing values are empty cells.

## records.tsv: one row per manifest record

| Column | Meaning |
|---|---|
| accession | accession.version, pinned |
| species, common_name, group | taxon; group ∈ mammoth, asian, african, outgroup, distant_outgroup |
| role | `analysis`, `excluded_duplicate` or `sensitivity` (dugong tree only) |
| specimen_id | identifier of the biological individual; unique among analysis/sensitivity records |
| length_bp, topology, complete_genome | from the GenBank record |
| ambiguous_bases | count of non-ACGT symbols in the whole record |
| n_cds, transl_table | number of CDS features; distinct `/transl_table` values |
| sha256 | SHA-256 of the uppercase sequence (detects identical sequences) |
| derived_from, derived_from_identical | RefSeq source record and whether its sequence is identical |
| identical_to | other manifest records with the identical sequence |
| file_sha256, retrieved_utc | hash and retrieval time of the cached GenBank file |
| qc_issues | record-level QC problems (empty = none) |

## genes.tsv: one row per record × gene (8 × 13)

| Column | Meaning |
|---|---|
| gene | canonical symbol (MT-ND1 … MT-CYB) |
| raw_gene, product | original `/gene` and `/product` qualifiers |
| location, strand | GenBank location string; `+` or `-` |
| cds_nt | CDS length after `codon_start` trimming |
| sense_nt, protein_aa | translated nucleotides (stop excluded) and protein length |
| start_codon | first codon (rendered as M if a table-2 initiation codon) |
| stop_status | `complete:XXX`, `incomplete:T`/`incomplete:TA` (completed by polyadenylation), `transl_except:X` |
| ambiguous_codons | codons containing an IUPAC ambiguity code |
| genbank_translation_check | `match` if our translation equals the GenBank `/translation` |
| issues, notes | QC issues (blocking ones exclude a gene) and the submitter's `/note` |
| included_in_analysis | gene passed QC in every record |

## coordinate_map.tsv: one row per aligned, non-gap codon

`gene, accession, aln_codon_col` (1-based alignment column), `residue_index` (1-based position in that record's
protein), `codon, residue, g1, g2, g3` (genomic coordinates of codon positions 1–3 in that record), `strand`.
On the − strand g1 > g2 > g3 and the codon is the reverse complement of the genome bases.

## variants.tsv: one row per variable nucleotide column of the codon alignments

| Column | Meaning |
|---|---|
| variant_id | `GENE:nt<col>` |
| nt_col, codon_col, codon_pos | column in the codon alignment, the protein column, and position 1–3 within the codon |
| ref_accession, ref_pos, ref_strand, ref_base | coordinate in NC_007596.2 (empty if the reference has a gap); on − strand, ref_base is the coding-strand base |
| n_states | distinct unambiguous bases in the column |
| codon_class | `synonymous` / `nonsynonymous` across all complete codons in the column; `uncertain` if any codon has a gap or ambiguity |
| ingroup_variable | the column varies among the 6 mammoth/elephant records (mastodon ignored) |
| mammoth_pattern | `focal_fixed_distinct` (both mammoths share a base absent from all 4 elephants), `shared_with_contrast`, `focal_polymorphic`, `focal_missing` |
| base:/codon:/aa:<accession> | state of each record at this column |
| group_states | distinct bases per group |

`aa_variants.tsv` is the equivalent at protein-column level.

## identity_matrix.tsv: one row per scope × level × pair

`scope` (`concatenated` or a gene), `level` (`nt`, `aa`), `a, b`, `n_columns`, `n_compared` (denominator),
`n_identical`, `n_different`, `n_gap` (gap in exactly one), `n_ambiguous`, `n_both_gap`, `identity`, `p_distance`,
`transitions`, `transversions`, `k2p` (empty if undefined), and for nt: codon pair counts
`codons_identical/synonymous/nonsynonymous/not_comparable/both_gap` (observed counts, not dN/dS).

## gene_summary.tsv: one row per gene

Alignment sizes, gap columns, variable nucleotide/protein columns (all records and elephantids only), codon columns by
class, counts of `focal_fixed_distinct` sites, strand and reference location.

## Trees

* `tree.nwk`: concatenated ML tree, rooted on the mastodon edge; internal labels `SH-aLRT/UFBoot` exactly as written by IQ-TREE.
* `tree_nj.nwk`: neighbor-joining baseline (no support values).
* `sensitivity/tree_dugong.nwk`: dugong-rooted sensitivity tree.
* `trees/per_gene/<gene>.rooted.nwk`: single-gene ML trees.
* `trees/partitions.nex`, `trees/concat.iqtree`: partition definition and IQ-TREE's full report.

## bundle/ (web atlas)

`bundle.json` (schema_version 1) holds everything except the per-gene alignments (`genes/<gene>.json`, lazy-loaded) and
the variant table (`variants.json`, columns + rows). `files/index.json` lists every downloadable file with size and SHA-256.
