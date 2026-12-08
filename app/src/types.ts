export interface AssayIdentity {
  assay_type: string;
  assay_category: string;
}

export interface StudyAssay extends AssayIdentity {
  original_seq_type: string | null;
  mapping_status: 'mapped' | 'reviewed' | 'partial' | 'unknown' | 'unmapped' | 'missing';
  components: AssayIdentity[];
  note?: string;
}

export interface Study {
  gse: string;
  title: string;
  sample_count: string;
  tag?: string;
  geo_species?: string;
  geo_experiment_type?: string;
  geo_release_status?: string;
  geo_overall_design?: string;
  seq_type?: string | null;
  assays?: StudyAssay[];
  assay_mapping_version?: string;
  study_category?: string | null;
  sample_types?: string;
  contain_treatment?: string | boolean;
  contain_cell_lines?: string | boolean;
  pephub_description?: string;
  organism_sample_counts?: Record<string, unknown>;
  sample_library_strategy?: {
    values?: Record<string, unknown>;
    geo_experiment_type_fallback?: string | string[];
  };
  library_strategy?: {values?: Record<string, unknown>};
  sample_instrument_model?: {values?: Record<string, unknown>};
}

export type SampleRecord = Record<string, unknown>;

export interface SimilarityEdge {
  source: string;
  target: string;
  similarity: number;
  shared_terms: string;
}

export interface SimilarityData {
  edges: SimilarityEdge[];
}
