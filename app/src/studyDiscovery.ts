import categoryCatalog from './assets/study-categories.json' with {type: 'json'};
import type {AssayIdentity, Study, StudyAssay} from './types';

export const studyCategories = categoryCatalog;

export function categoriesForStudy(study: Study): string[] {
  const names = new Set((study.study_category ?? '').split(';').map(name => name.trim()));
  return studyCategories.filter(category => names.has(category.name)).map(category => category.id);
}

export const discoveryDefaults = {
  search: '', studyCategory: '', assayCategory: '', specificAssay: '', treatment: '', cellLines: '',
  species: '', strategy: '', minimum: '', maximum: '',
};
export type DiscoveryFilters = typeof discoveryDefaults;

export interface DiscoveryRow {
  study: Study;
  title: string;
  species: string[];
  strategy: string[];
  assayMemberships: AssayIdentity[];
  assayNames: string[];
  specimens: string[];
  categoryIds: string[];
  treatment: string;
  cellLines: string;
  keywords: string;
}

export interface AssayCategoryChoice {
  name: string;
  count: number;
  types: {name: string; count: number}[];
}

export const specializedRNA = 'specialized-rna';
const specializedRNACategories = new Set([
  'Non-coding RNA profiling',
  'Transcription dynamics',
  'RNA metabolism and modifications',
  'RNA–protein interactions',
  'Translatomics',
]);

export const assayShortcuts = [
  {value: '', label: 'All assays'},
  {value: 'Bulk gene expression', label: 'Bulk gene expression'},
  {value: 'Single-cell transcriptomics', label: 'Single-cell transcriptomics'},
  {value: 'Spatial transcriptomics', label: 'Spatial transcriptomics'},
  {value: specializedRNA, label: 'Specialized RNA assays'},
  {value: 'Multi-omics', label: 'Multi-omics'},
] as const;
type AssayShortcut = (typeof assayShortcuts)[number]['value'];

export const searchable = (text: string) => text.toLowerCase().replace(/[-_\u2010-\u2015]+/g, ' ');

export function distinctStudies(studies: readonly Study[]) {
  const seen = new Set<string>();
  return studies.filter(study => {
    const accession = study.gse.trim().toUpperCase();
    if (!accession || seen.has(accession)) return false;
    seen.add(accession);
    return true;
  });
}

export function assayMemberships(assays: readonly StudyAssay[] = []): AssayIdentity[] {
  const byType = new Map<string, AssayIdentity>();
  for (const assignment of assays) {
    for (const assay of [assignment, ...assignment.components]) {
      byType.set(assay.assay_type, assay);
    }
  }
  return [...byType.values()];
}

function inAssayCategory(category: string, selection: string) {
  return selection === specializedRNA ? specializedRNACategories.has(category) : category === selection;
}

export function assayFacets(
  rows: readonly Pick<DiscoveryRow, 'study' | 'assayMemberships'>[],
  matchingRows: readonly Pick<DiscoveryRow, 'study'>[] = rows,
) {
  const matching = new Set(matchingRows.map(row => row.study.gse.trim().toUpperCase()));
  const specialized = new Set<string>();
  const categories = new Map<string, {studies: Set<string>; types: Map<string, Set<string>>}>();
  for (const row of rows) {
    const accession = row.study.gse.trim().toUpperCase();
    const matches = matching.has(accession);
    for (const {assay_category: category, assay_type: type} of row.assayMemberships) {
      const group = categories.get(category) ?? {studies: new Set<string>(), types: new Map<string, Set<string>>()};
      const studiesForType = group.types.get(type) ?? new Set<string>();
      if (matches) {
        group.studies.add(accession);
        studiesForType.add(accession);
        if (inAssayCategory(category, specializedRNA)) specialized.add(accession);
      }
      group.types.set(type, studiesForType);
      categories.set(category, group);
    }
  }
  const choices: AssayCategoryChoice[] = [...categories].sort(([a], [b]) => a.localeCompare(b)).map(([name, group]) => ({
    name,
    count: group.studies.size,
    types: [...group.types].sort(([a], [b]) => a.localeCompare(b)).map(([name, studies]) => ({
      name,
      count: studies.size,
    })),
  }));
  return {categories: choices, all: matching.size, specialized: specialized.size};
}

export function assayShortcutCount(value: AssayShortcut, facets: ReturnType<typeof assayFacets>) {
  if (value === '') return facets.all;
  if (value === specializedRNA) return facets.specialized;
  return facets.categories.find(category => category.name === value)?.count ?? 0;
}

export function selectedAssayShortcut(category: string) {
  if (inAssayCategory(category, specializedRNA)) return specializedRNA;
  return assayShortcuts.find(shortcut => shortcut.value === category)?.value;
}

export function applyAssayShortcut(filters: DiscoveryFilters, category: AssayShortcut) {
  return {...filters, assayCategory: category, specificAssay: ''};
}

export function specificAssayGroups(choices: readonly AssayCategoryChoice[], category: string) {
  return choices.filter(choice => inAssayCategory(choice.name, category));
}

export function changeAssayCategory(filters: DiscoveryFilters, category: string, choices: readonly AssayCategoryChoice[]) {
  const available = specificAssayGroups(choices, category);
  const compatible = available.some(group => group.types.some(type => type.name === filters.specificAssay));
  const specificAssay = compatible ? filters.specificAssay : '';
  return {...filters, assayCategory: category, specificAssay};
}

export function filterStudies(rows: readonly DiscoveryRow[], filters: DiscoveryFilters, sampleTypes: readonly string[]) {
  const min = filters.minimum === '' ? 0 : Number(filters.minimum);
  const max = filters.maximum === '' ? Infinity : Number(filters.maximum);
  const hasBounds = filters.minimum !== '' || filters.maximum !== '';
  const invalid = [filters.minimum, filters.maximum].some(value =>
    value !== '' && (!/^\d+$/.test(value) || !Number.isSafeInteger(Number(value))));
  const rangeError = invalid ? 'Enter a whole number of samples, zero or higher.'
    : min > max ? 'The minimum sample count must be at most the maximum.' : '';
  if (rangeError) return {filtered: [], matchingNonAssay: [], rangeError};

  const query = searchable(filters.search).trim().split(/\s+/).filter(Boolean);
  const matchingNonAssay = rows.filter(row => {
    const reported = (row.study.sample_count ?? '').trim();
    return (!hasBounds || (/^\d+$/.test(reported) && Number(reported) >= min && Number(reported) <= max))
      && (!filters.studyCategory || row.categoryIds.includes(filters.studyCategory))
      && query.every(term => row.keywords.includes(term))
      && sampleTypes.every(type => row.specimens.includes(type))
      && (!filters.treatment || row.treatment === filters.treatment)
      && (!filters.cellLines || row.cellLines === filters.cellLines)
      && (!filters.species || row.species.includes(filters.species))
      && (!filters.strategy || row.strategy.includes(filters.strategy));
  });
  const filtered = filters.assayCategory ? matchingNonAssay.filter(row => row.assayMemberships.some(assay =>
    inAssayCategory(assay.assay_category, filters.assayCategory)
    && (!filters.specificAssay || assay.assay_type === filters.specificAssay))) : matchingNonAssay;
  return {filtered, matchingNonAssay, rangeError};
}
