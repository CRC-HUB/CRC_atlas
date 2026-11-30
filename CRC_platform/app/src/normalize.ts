import type {Study} from './types';

export function catalogLabels(value?: string) {
  return [...new Set((value || '').split(';').map(item => item.trim()).filter(Boolean))];
}

const displayNames: Record<string, string> = {
  rna_seq_bulk: 'Bulk RNA-seq', single_cell_rna_seq: 'Single-cell RNA-seq',
  single_nucleus_rna_seq: 'Single-nucleus RNA-seq', 'bulk_rna_seq(nCounter)': 'NanoString nCounter',
  mirna_seq: 'miRNA-seq', small_rna_seq: 'Small RNA-seq', ncrna_seq: 'ncRNA-seq',
  trna_seq: 'tRNA-seq', circrna_seq: 'circRNA-seq', long_read_rna_seq: 'Long-read RNA-seq',
  cell_line: 'Cell line', healthy_normal: 'Healthy normal', adjacent_normal: 'Adjacent normal',
  metastasis_unspecified: 'Metastasis (site unspecified)', multiomics: 'Multiomics',
};

export function catalogLabel(value: string) {
  if (displayNames[value]) return displayNames[value];
  const label = value.replace(/_seq$/, '-seq').replace(/_/g, ' ');
  return label.charAt(0).toUpperCase() + label.slice(1);
}

export function catalogFlag(value: Study['contain_treatment']) {
  switch (String(value).trim().toLowerCase()) {
    case 'true': return 'Yes';
    case 'false': return 'None identified';
    default: return 'Not reported';
  }
}

export function titleForStudy(record: Study) {
  return (record.title || record.pephub_description || '').replace(/^Data from \[GEO[^\n]*\n/i, '').trim() || 'Untitled study';
}

// The source sometimes contains comma-separated organisms or the genus-only
// label "Homo". Treat that label as human for this explorer, per project rules.
export function speciesForStudy(record: Study) {
  const reported = record.geo_species == null
    ? Object.keys(record.organism_sample_counts || {})
    : record.geo_species.split(';');
  return [...new Set(reported
    .flatMap(value => value.split(',').map(item => item.trim()).filter(Boolean))
    .map(value => /^homo(?:\s+sapiens)?$/i.test(value) ? 'Homo sapiens' : value))];
}

export function strategiesForStudy(record: Study) {
  if (record.geo_experiment_type != null) {
    return [...new Set(record.geo_experiment_type.split(';').map(value => value.trim()).filter(Boolean))];
  }
  const keys = (field: {values?: Record<string, unknown>} | undefined) => Object.keys(field?.values || {});
  const fallback = record.sample_library_strategy?.geo_experiment_type_fallback || [];
  const values = [...keys(record.sample_library_strategy), ...(Array.isArray(fallback) ? fallback : [fallback]), ...keys(record.library_strategy)];
  return [...new Set(values.map(value => /^spatial\s+transcriptomics?$/i.test(value.trim()) ? 'Spatial transcriptomics' : value))];
}
