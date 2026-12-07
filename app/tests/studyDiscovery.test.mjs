import assert from 'node:assert/strict';
import {test} from 'node:test';
import {
  applyAssayShortcut, assayFacets, assayMemberships, assayShortcutCount, assayShortcuts,
  changeAssayCategory, discoveryDefaults, distinctStudies, filterStudies, searchable,
  selectedAssayShortcut, specializedRNA, specificAssayGroups,
} from '../src/studyDiscovery.ts';

const bulk = {assay_type: 'Bulk RNA-seq', assay_category: 'Bulk gene expression'};
const ribo = {assay_type: 'Ribo-seq', assay_category: 'Translatomics'};
const disome = {assay_type: 'Disome-seq', assay_category: 'Translatomics'};
const single = {assay_type: 'Single-cell RNA-seq', assay_category: 'Single-cell transcriptomics'};
const protein = {assay_type: 'Cell-surface protein profiling', assay_category: 'Other or unclassified'};
const cite = {assay_type: 'CITE-seq', assay_category: 'Multi-omics'};
const mirna = {assay_type: 'miRNA-seq', assay_category: 'Non-coding RNA profiling'};
const missing = {assay_type: 'Assay not reported', assay_category: 'Other or unclassified'};
const unknown = {assay_type: 'Unknown assay', assay_category: 'Other or unclassified'};
const unmapped = {assay_type: 'Unclassified assay', assay_category: 'Other or unclassified'};

function assignment(assay, components = [], status = 'mapped') {
  return {...assay, original_seq_type: assay.assay_type, mapping_status: status, components};
}

function studyRow(gse, assays, fields = {}) {
  return {
    study: {gse, title: 'CRC testing', sample_count: '12', assays},
    title: 'CRC testing', assayMemberships: assayMemberships(assays), assayNames: assays.map(a => a.assay_type),
    species: ['Homo sapiens'], strategy: ['Expression profiling by high throughput sequencing'],
    specimens: ['liver_metastasis', 'normal_tissue'], treatment: 'Yes', cellLines: 'None identified',
    keywords: searchable(`${gse} CRC treatment Ribo-seq`),
    ...fields,
  };
}

const rows = [
  studyRow('GSE1', [assignment(bulk), assignment(ribo), assignment(disome)]),
  studyRow('GSE2', [assignment(cite, [single, protein], 'reviewed'), assignment(single)]),
  studyRow('GSE3', [assignment(ribo)], {specimens: ['normal_tissue'], treatment: 'None identified'}),
  studyRow('GSE4', [assignment(missing, [], 'missing')]),
  studyRow('GSE5', [assignment(unknown, [], 'unknown')]),
  studyRow('GSE6', [assignment(unmapped, [], 'unmapped')]),
];

const getCategory = (choices, assay) => choices.find(choice => choice.name === assay.assay_category);
const choose = (assay, specificAssay = assay.assay_type) => ({
  ...discoveryDefaults, assayCategory: assay.assay_category, specificAssay,
});
const gseList = results => results.filtered.map(row => row.study.gse);

test('counts each accession once per category and assay', () => {
  const duplicates = [...rows, studyRow('gse1', [assignment(ribo), assignment(disome)])];
  const {categories: choices} = assayFacets(duplicates);
  assert.equal(getCategory(choices, ribo).count, 2);
  assert.deepEqual(getCategory(choices, ribo).types, [
    {name: 'Disome-seq', count: 1}, {name: 'Ribo-seq', count: 2},
  ]);
  assert.equal(getCategory(choices, single).count, 1);
  assert.equal(getCategory(choices, protein).count, 4);
  assert.equal(distinctStudies(duplicates.map(row => row.study)).length, rows.length);
});

test('changing the category repopulates choices and clears only an incompatible assay', () => {
  const {categories: choices} = assayFacets(rows);
  const initial = {...choose(disome), search: 'CRC'};
  assert.equal(changeAssayCategory(initial, ribo.assay_category, choices).specificAssay, disome.assay_type);
  const next = changeAssayCategory(initial, cite.assay_category, choices);
  assert.equal(next.specificAssay, '');
  assert.equal(next.search, 'CRC');
  assert.deepEqual(getCategory(choices, cite).types, [{name: 'CITE-seq', count: 1}]);
  assert.equal(changeAssayCategory(initial, '', choices).specificAssay, '');
});

test('filtering keeps separate assays and finds multi-omics through its components', () => {
  assert.deepEqual(gseList(filterStudies(rows, choose(ribo, ''), [])), ['GSE1', 'GSE3']);
  assert.deepEqual(gseList(filterStudies(rows, choose(disome), [])), ['GSE1']);
  for (const assay of [cite, single, protein]) {
    assert.deepEqual(gseList(filterStudies(rows, choose(assay), [])), ['GSE2']);
  }
  assert.deepEqual(gseList(filterStudies(rows, choose(cite, bulk.assay_type), [])), []);
});

test('missing, unknown and unclassified studies can be filtered individually', () => {
  assert.deepEqual(gseList(filterStudies(rows, choose(missing, ''), [])), ['GSE2', 'GSE4', 'GSE5', 'GSE6']);
  for (const [assay, accession] of [[missing, 'GSE4'], [unknown, 'GSE5'], [unmapped, 'GSE6']]) {
    assert.deepEqual(gseList(filterStudies(rows, choose(assay), [])), [accession]);
  }
});

test('assay filters combine with keywords, sample types, flags, species, experiment and sample bounds', () => {
  const combined = {
    ...choose(ribo), search: 'CRC ribo_seq', treatment: 'Yes', cellLines: 'None identified',
    species: 'Homo sapiens', strategy: 'Expression profiling by high throughput sequencing',
    minimum: '10', maximum: '12',
  };
  const specimens = ['liver_metastasis', 'normal_tissue'];
  assert.deepEqual(gseList(filterStudies(rows, combined, specimens)), ['GSE1']);
  for (const alternate of [
    {search: 'liver _not_in_keywords'}, {treatment: 'None identified'}, {cellLines: 'Yes'},
    {species: 'Mus musculus'}, {strategy: 'Expression profiling by array'}, {maximum: '11'},
  ]) {
    assert.deepEqual(gseList(filterStudies(rows, {...combined, ...alternate}, specimens)), []);
  }
  assert.deepEqual(gseList(filterStudies(rows, combined, [...specimens, 'organoid'])), []);
});

test('reset restores all studies and invalid ranges give the existing error states', () => {
  assert.deepEqual(gseList(filterStudies(rows, discoveryDefaults, [])), rows.map(row => row.study.gse));
  assert.match(filterStudies(rows, {...discoveryDefaults, minimum: '-1'}, []).rangeError, /whole number/);
  assert.match(filterStudies(rows, {...discoveryDefaults, minimum: '13', maximum: '12'}, []).rangeError, /at most/);
});

test('shortcuts and dropdown selections share their assay state', () => {
  const choices = assayFacets(rows).categories;
  assert.equal(assayShortcuts.length, 6);
  const initial = {...choose(disome), treatment: 'Yes', search: 'CRC', species: 'Homo sapiens'};
  const specialized = applyAssayShortcut(initial, specializedRNA);
  assert.equal(specialized.assayCategory, specializedRNA);
  assert.equal(specialized.specificAssay, '');
  const narrowed = changeAssayCategory({...specialized, specificAssay: disome.assay_type},
    ribo.assay_category, choices);
  assert.equal(narrowed.specificAssay, disome.assay_type);
  assert.equal(selectedAssayShortcut(narrowed.assayCategory), specializedRNA);
  const bulkScope = changeAssayCategory(narrowed, bulk.assay_category, choices);
  assert.equal(bulkScope.specificAssay, '');
  assert.equal(selectedAssayShortcut(bulkScope.assayCategory), bulk.assay_category);
  assert.equal(selectedAssayShortcut(protein.assay_category), undefined);
  const all = applyAssayShortcut(narrowed, '');
  assert.deepEqual(all, {...initial, assayCategory: '', specificAssay: ''});
  assert.deepEqual(gseList(filterStudies(rows, all, ['liver_metastasis'])),
    ['GSE1', 'GSE2', 'GSE4', 'GSE5', 'GSE6']);
});

test('Specialized RNA is a distinct union of all five scientific categories', () => {
  const otherSpecialized = [
    {assay_type: 'GRO-seq', assay_category: 'Transcription dynamics'},
    {assay_type: 'SLAM-seq', assay_category: 'RNA metabolism and modifications'},
    {assay_type: 'RIP-seq', assay_category: 'RNA–protein interactions'},
  ];
  const overlapping = [
    studyRow('GSE1', [assignment(ribo), assignment(disome), assignment(mirna)]),
    studyRow('GSE2', [assignment(mirna)]),
    ...otherSpecialized.map((assay, index) => studyRow(`GSE${index + 3}`, [assignment(assay)])),
    studyRow('GSE6', [assignment(bulk)]),
  ];
  const duplicate = studyRow('gse1', [assignment(ribo), assignment(mirna)]);
  const facets = assayFacets([...overlapping, duplicate]);
  assert.equal(facets.all, 6);
  assert.equal(facets.specialized, 5);
  assert.equal(assayShortcutCount(specializedRNA, facets), 5);
  const groups = specificAssayGroups(facets.categories, specializedRNA);
  assert.equal(groups.length, 5);
  assert.equal(groups.reduce((total, group) => total + group.count, 0), 6);
  const selected = applyAssayShortcut(discoveryDefaults, specializedRNA);
  assert.deepEqual(gseList(filterStudies(overlapping, selected, [])),
    ['GSE1', 'GSE2', 'GSE3', 'GSE4', 'GSE5']);
  assert.deepEqual(gseList(filterStudies(overlapping, {...selected, specificAssay: mirna.assay_type}, [])),
    ['GSE1', 'GSE2']);
  assert.deepEqual(gseList(filterStudies(overlapping, {...selected, specificAssay: bulk.assay_type}, [])), []);
});

test('contextual card, category, and assay counts use the same non-assay cohort', () => {
  const catalog = [
    rows[0],
    studyRow('GSE7', [assignment(mirna)]),
    studyRow('GSE8', [assignment(ribo)], {treatment: 'None identified'}),
    studyRow('GSE9', [assignment(ribo)], {specimens: ['liver_metastasis']}),
    rows[1],
  ];
  const filters = {
    ...choose(disome), search: 'ribo_seq', treatment: 'Yes', cellLines: 'None identified',
    species: 'Homo sapiens', strategy: 'Expression profiling by high throughput sequencing',
    minimum: '10', maximum: '12',
  };
  const specimens = ['liver_metastasis', 'normal_tissue'];
  const result = filterStudies(catalog, filters, specimens);
  const facets = assayFacets(catalog, result.matchingNonAssay);
  assert.deepEqual(gseList(result), ['GSE1']);
  assert.equal(assayShortcutCount('', facets), 3);
  assert.equal(assayShortcutCount(bulk.assay_category, facets), getCategory(facets.categories, bulk).count);
  assert.equal(assayShortcutCount(specializedRNA, facets), 2);
  assert.equal(getCategory(facets.categories, mirna).count, 1);
  assert.equal(getCategory(facets.categories, cite).count, 1);
  assert.deepEqual(getCategory(facets.categories, ribo).types, [
    {name: 'Disome-seq', count: 1}, {name: 'Ribo-seq', count: 1},
  ]);
  const alternative = filterStudies(catalog, choose(mirna, ''), specimens);
  assert.notEqual(assayFacets(catalog, alternative.matchingNonAssay).all, facets.all);
  const sameContext = filterStudies(catalog, {...filters, assayCategory: cite.assay_category, specificAssay: ''}, specimens);
  assert.deepEqual(assayFacets(catalog, sameContext.matchingNonAssay), facets);
  for (const alternate of [
    {search: 'no match'}, {treatment: 'unavailable'}, {cellLines: 'Yes'},
    {species: 'Mus musculus'}, {strategy: 'Expression profiling by array'},
    {minimum: '13', maximum: '15'}, {maximum: '11'},
  ]) {
    const noMatches = filterStudies(catalog, {...filters, ...alternate}, specimens);
    const zero = assayFacets(catalog, noMatches.matchingNonAssay);
    assert.equal(zero.all, 0);
    assert.equal(zero.specialized, 0);
    assert.deepEqual(getCategory(zero.categories, mirna).types, [{name: 'miRNA-seq', count: 0}]);
    assert.equal(zero.categories.length, facets.categories.length);
  }
  const invalid = filterStudies(catalog, {...filters, minimum: '15'}, specimens);
  assert.ok(invalid.rangeError);
  assert.equal(assayFacets(catalog, invalid.matchingNonAssay).all, 0);
});
