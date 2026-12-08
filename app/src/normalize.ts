import type {Study} from './types';

export function catalogLabels(value?: string | null) {
  return [...new Set((value || '').split(';').map(item => item.trim()).filter(Boolean))];
}

export const browseSampleGroups = [
  {id: 'cell_line', name: 'Cell lines', description: 'Established cell lines grown in culture.'},
  {id: 'biospecimen', name: 'Biospecimens', description: 'Tissue, blood and cells isolated from human or animal specimens.'},
  {id: 'organoid', name: 'Organoids', description: 'Three-dimensional cultures that model tissue structure and function.'},
  {id: 'xenograft', name: 'Xenografts', description: 'Tumor or cell grafts grown in another species.'},
  {id: 'spheroid', name: 'Spheroids', description: 'Three-dimensional aggregates of cultured cells.'},
  {id: 'immune_cells', name: 'Immune cells', description: 'Profiled immune populations, such as T cells or macrophages.'},
] as const;

export type BrowseSampleType = typeof browseSampleGroups[number]['id'];
const biospecimenTypes = new Set(['biospecimen', 'biopsy', 'intestinal_tissue', 'skeletal_muscle',
  'normal_tissue', 'stromal', 'epithelial', 'endothelial_cells']);
// The intestinal and stromal labels in these records refer to cultured cell lines.
const culturedCellLabels = new Map([['GSE154057', 'intestinal_tissue'], ['GSE198382', 'stromal']]);

export function browseSampleTypes(study: Study): BrowseSampleType[] {
  const culturedLabel = culturedCellLabels.get(study.gse.trim().toUpperCase());
  const types = catalogLabels(study.sample_types)
    .filter(type => type !== culturedLabel)
    .map(type => biospecimenTypes.has(type) ? 'biospecimen' : type);
  return browseSampleGroups.filter(group => types.includes(group.id)).map(group => group.id);
}

const displayNames: Record<string, string> = {
  cell_line: 'Cell line', healthy_normal: 'Healthy normal', adjacent_normal: 'Adjacent normal',
  metastasis_unspecified: 'Metastasis (site unspecified)',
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
