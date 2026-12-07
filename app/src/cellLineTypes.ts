export interface ModelListEntry {
  depmap_model_id: string;
  sanger_model_id: string;
  model_name: string;
  origin_category: string | null;
  broad_oncotree_subtype: string | null;
  sanger_msi_status: string | null;
}

export interface ModelDetails extends ModelListEntry {
  reviewed_collection_site: string | null;
  broad_sample_collection_site: string | null;
  sanger_sample_site: string | null;
  broad_growth_pattern: string | null;
  sanger_growth_properties: string | null;
  broad_age_at_sampling: string | null;
  broad_sex: string | null;
  cellosaurus_id: string | null;
  rna_source: string | null;
  origin_review_note: string | null;
  origin_review_source: string | null;
}

interface ModelCount {
  label: string;
  models: number;
}

export interface CohortSummary {
  models: number;
  genes: number;
  origins: ModelCount[];
  rna_sources: ModelCount[];
  screens: ModelCount[];
}

export const originNames: Partial<Record<string, string>> = {
  Primary: 'Primary tumor',
  'Primary-derived': 'Derived from a primary-tumor line',
  Metastatic: 'Metastatic sample',
};

export interface CohortModel {
  depmap_model_id: string;
  model_name: string;
  ic50_screens: string[];
}

export interface CohortAuditModel extends CohortModel {
  prism_primary_values: number;
  reason?: string;
  source?: string;
}

export interface CohortAudit {
  catalog_models: number;
  colorectal_organoids: number;
  summary: CohortSummary;
  included: CohortModel[];
  excluded: Record<'no_rna' | 'no_response' | 'no_ic50' | 'identity', CohortAuditModel[]>;
}

export interface ModelList {
  items: ModelListEntry[];
  total: number;
}

export interface ExpressionRow {
  gene_id: string;
  gene_symbol: string | null;
  ensembl_gene_id: string | null;
  log2_tpm: number | null;
}

export interface DrugResponseRow {
  response_id: number;
  source: string;
  drug_id: string | null;
  drug_name: string;
  drug_name_original: string | null;
  possible_pubchem_matches?: { cid: number; name: string }[];
  target_annotation: string | null;
  pathway_name: string | null;
  mechanism: string | null;
  response_value: number;
  response_scale: string;
  auc: number | null;
}

export interface MeasurementPage<Row> {
  items: Row[];
  total: number;
  page: number;
  page_size: number;
}
