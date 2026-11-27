// Data contract for the analysis bundle (schema_version 1), written by src/proboscidea/pipeline.py.
// The UI never computes science; it only displays, filters and exports these values.

export type Group = "mammoth" | "asian" | "african" | "outgroup" | "distant_outgroup";

export interface RecordRow {
  accession: string; species: string; common_name: string; group: Group; role: string; specimen_id: string;
  length_bp: number; topology: string; complete_genome: boolean; ambiguous_bases: number; n_cds: number;
  transl_table: string; taxon_id: string; locus_date: string; title: string; sha256: string;
  derived_from: string; derived_from_identical: boolean | null; identical_to: string; synonyms: string;
  reference_doi: string; pubmed: string; reference_text: string; note: string; qc_issues: string;
  file_sha256: string; retrieved_utc: string; ncbi_url: string;
}

export interface GeneRow {
  gene: string; accession: string; raw_gene: string; product: string; location: string; strand: string;
  codon_start: number; transl_table: string; cds_nt: number; sense_nt: number; protein_aa: number;
  start_codon: string; stop_status: string; ambiguous_codons: number; genbank_translation_check: string;
  issues: string; notes: string; protein_id: string; included_in_analysis: boolean;
}

export interface GeneSummary {
  gene: string; aa_columns: number; nt_columns: number; aa_gap_columns: number; variable_nt_sites: number;
  variable_nt_sites_ingroup: number; variable_aa_columns: number; variable_aa_columns_ingroup: number;
  codon_cols_synonymous: number; codon_cols_nonsynonymous: number; codon_cols_uncertain: number;
  mammoth_fixed_distinct_nt: number; mammoth_fixed_distinct_aa: number; strand: string; ref_location: string;
}

export interface IdentityRow {
  scope: string; level: "nt" | "aa"; a: string; b: string; n_columns: number; n_compared: number;
  n_identical: number; n_different: number; n_gap: number; n_ambiguous: number; n_both_gap: number;
  identity: number | null; p_distance: number | null; transitions?: number | null; transversions?: number | null;
  k2p?: number | null; codons_identical?: number; codons_synonymous?: number; codons_nonsynonymous?: number;
  codons_not_comparable?: number; codons_both_gap?: number;
}

export interface PipelineNode {
  id: string; label: string; detail: string; inputs: number; outputs: number; status: string;
  evidence: string; metrics: Record<string, number | null>;
}

export interface TreeJson {
  name: string | null; length: number | null;
  support?: { sh_alrt?: number | null; ufboot?: number | null; support?: number | null };
  children?: TreeJson[];
}

export interface TreeQuery {
  query: string; taxa: string[]; monophyletic: boolean;
  support: { sh_alrt?: number | null; ufboot?: number | null } | null;
}

export interface TreeResult {
  method: string; newick: string; tree: TreeJson; outgroup: string; support?: string;
  queries: TreeQuery[]; model?: string | null; best_model_bic?: string | null; log_likelihood?: number | null;
  n_sites?: number | null; parsimony_informative?: number | null; seed?: number; command?: string;
  loci?: { gene: string; start: number; end: number; length: number }[];
  n_columns?: number; gap_columns?: number; excluded_columns?: string;
  partitions?: { id: number; name: string; sites: number; parsimony_informative: number; model: string | null; relative_rate: number | null }[];
  rf_vs_ml?: { rf: number; max_rf: number; n_shared_leaves: number };
  rf_vs_ml_shared_taxa?: { rf: number; max_rf: number; n_shared_leaves: number };
  distance_matrix?: { names: string[]; k2p: number[][] };
}

export interface PerGeneTree extends TreeResult {
  gene: string; rf_vs_concatenated: { rf: number; max_rf: number; n_shared_leaves: number };
}

export interface Feature {
  type: string; name: string; gene: string | null; product: string; parts: [number, number, number][]; strand: number;
}

export interface Bundle {
  schema_version: number; run_id: string; generated_utc: string; question: string;
  tools: Record<string, string>; parameters: Record<string, string | number>;
  reference: { accession: string; length: number; coordinate_system: string; features: Feature[] };
  records: RecordRow[]; genes_table: GeneRow[];
  loci_status: Record<string, { included: boolean; reasons: string[] }>;
  genes: string[]; gene_summary: GeneSummary[]; identity: IdentityRow[]; pipeline: PipelineNode[];
  trees: { concatenated: TreeResult; nj: TreeResult; per_gene: PerGeneTree[]; sensitivity_dugong: TreeResult };
  extraction_problems: string[];
  aa_variants: Record<string, string | number | boolean | null>[];
}

export interface GeneBundle {
  gene: string; accessions: string[]; protein: Record<string, string>; codon: Record<string, string>;
  coords: Record<string, ([number, number, number] | null)[]>; strand: Record<string, number>;
  location: Record<string, string>; stop_status: Record<string, string>; ambiguous_codons: Record<string, number>;
}

export interface VariantTable { columns: string[]; rows: (string | number | boolean | null)[][] }

export interface FileEntry { path: string; bytes: number; sha256: string }

export const SUPPORTED_SCHEMA = 1;
