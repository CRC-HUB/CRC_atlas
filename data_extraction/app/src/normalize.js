// The source sometimes contains comma-separated organisms or the genus-only
// label "Homo". Treat that label as human for this explorer, per project rules.
export function speciesForStudy(record) {
  return [...new Set(Object.keys(record.organism_sample_counts || {})
    .flatMap(value => value.split(',').map(item => item.trim()).filter(Boolean))
    .map(value => /^homo(?:\s+sapiens)?$/i.test(value) ? 'Homo sapiens' : value))];
}

export function strategiesForStudy(record) {
  const keys = field => Object.keys(field?.values || {});
  const fallback = record.sample_library_strategy?.geo_experiment_type_fallback || [];
  const values = [...keys(record.sample_library_strategy), ...(Array.isArray(fallback) ? fallback : [fallback]), ...keys(record.library_strategy)];
  return [...new Set(values.map(value => /^spatial\s+transcriptomics?$/i.test(value.trim()) ? 'Spatial transcriptomics' : value))];
}
