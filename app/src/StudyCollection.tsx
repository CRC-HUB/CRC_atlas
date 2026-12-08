import {useMemo, useRef, useState} from 'react';
import {Activity, ArrowUpRight, ChartNoAxesColumn, ChevronLeft, ChevronRight, Combine,
  FileText, Grid2X2, Layers, Scan, Search, X} from 'lucide-react';
import LandingHero from './LandingHero';
import {followLocalLink, studyHref} from './navigation';
import {browseSampleGroups, browseSampleTypes, catalogFlag, catalogLabel, catalogLabels, speciesForStudy, strategiesForStudy, titleForStudy} from './normalize';
import type {BrowseSampleType} from './normalize';
import {applyAssayShortcut, assayFacets, assayMemberships, assayShortcutCount, assayShortcuts, changeAssayCategory,
  categoriesForStudy, discoveryDefaults, distinctStudies, filterStudies, searchable, studyCategories, selectedAssayShortcut, specializedRNA,
  specificAssayGroups} from './studyDiscovery';
import type {Study} from './types';
import {Status} from './ui';
import './StudyCollection.css';

const pageSize = 10;
const shortcutIcons = {
  '': Layers,
  'Bulk gene expression': ChartNoAxesColumn,
  'Single-cell transcriptomics': Scan,
  'Spatial transcriptomics': Grid2X2,
  [specializedRNA]: Activity,
  'Multi-omics': Combine,
};

function countedAssayOption({name, count}: {name: string; count: number}) {
  return <option key={name} value={name}>{name} ({count.toLocaleString()})</option>;
}

export default function StudyCollection({studies, uniqueSampleCount, loading, error, onOpenStudy}: {
  studies: Study[];
  uniqueSampleCount: number | string;
  loading: boolean;
  error?: string;
  onOpenStudy: (study: Study) => void;
}) {
  const [filters, setFilters] = useState(discoveryDefaults);
  const [sampleTypes, setSampleTypes] = useState<BrowseSampleType[]>([]);
  const [page, setPage] = useState(1);
  const resultHeading = useRef<HTMLHeadingElement>(null);
  const rows = useMemo(() => distinctStudies(studies).map(study => {
    const title = titleForStudy(study);
    const species = speciesForStudy(study);
    const strategy = strategiesForStudy(study);
    const rawAssays = catalogLabels(study.seq_type);
    const memberships = assayMemberships(study.assays);
    const assayNames = [...new Set(study.assays?.map(assay => assay.assay_type) ?? rawAssays.map(catalogLabel))];
    const rawSpecimens = catalogLabels(study.sample_types);
    const specimens = browseSampleTypes(study);
    const treatment = catalogFlag(study.contain_treatment);
    const cellLines = catalogFlag(study.contain_cell_lines);
    const keywords = searchable([study.gse, title, study.geo_overall_design, ...species, ...strategy,
      ...rawAssays, ...rawSpecimens, ...rawSpecimens.map(catalogLabel),
      ...browseSampleGroups.filter(group => specimens.includes(group.id)).map(group => group.name),
      ...memberships.flatMap(assay => [assay.assay_type, assay.assay_category])].join(' '));
    return {study, title, species, strategy, assayMemberships: memberships, assayNames, specimens,
      categoryIds: categoriesForStudy(study), treatment, cellLines, keywords};
  }), [studies]);
  const species = useMemo(() => [...new Set(rows.flatMap(row => row.species))].sort(), [rows]);
  const strategies = useMemo(() => [...new Set(rows.flatMap(row => row.strategy))].sort(), [rows]);
  const sampleTypeCounts = useMemo(() => {
    const counts = new Map<string, number>();
    for (const row of rows) {
      for (const type of row.specimens) counts.set(type, (counts.get(type) ?? 0) + 1);
    }
    return counts;
  }, [rows]);
  const topicCounts = useMemo(() => {
    const counts = new Map<string, number>();
    for (const row of rows) {
      if (!sampleTypes.every(type => row.specimens.includes(type))) continue;
      for (const id of row.categoryIds) counts.set(id, (counts.get(id) ?? 0) + 1);
    }
    return counts;
  }, [rows, sampleTypes]);
  const selectedSampleGroup = sampleTypes.length === 1
    ? browseSampleGroups.find(group => group.id === sampleTypes[0]) : undefined;
  const hasFilters = Object.values(filters).some(Boolean) || sampleTypes.length > 0;
  const {filtered, matchingNonAssay, rangeError} = useMemo(
    () => filterStudies(rows, filters, sampleTypes), [rows, filters, sampleTypes],
  );
  const facets = useMemo(() => assayFacets(rows, matchingNonAssay), [rows, matchingNonAssay]);
  const specificGroups = specificAssayGroups(facets.categories, filters.assayCategory);
  const specialtyGroups = specificAssayGroups(facets.categories, specializedRNA);
  const selectedShortcut = selectedAssayShortcut(filters.assayCategory);
  const specificCount = filters.assayCategory === specializedRNA ? facets.specialized : specificGroups[0]?.count ?? 0;
  const pages = Math.max(1, Math.ceil(filtered.length / pageSize));
  const currentPage = Math.min(page, pages);
  const start = (currentPage - 1) * pageSize;

  function updateFilter(key: keyof typeof discoveryDefaults, value: string) {
    setFilters(current => ({...current, [key]: value}));
    setPage(1);
  }

  function updateAssayCategory(value: string) {
    setFilters(current => changeAssayCategory(current, value, facets.categories));
    setPage(1);
  }

  function chooseShortcut(value: (typeof assayShortcuts)[number]['value']) {
    setFilters(current => applyAssayShortcut(current, value));
    setPage(1);
  }

  function toggleSample(value: string) {
    const type = browseSampleGroups.find(group => group.id === value)?.id;
    if (!type) return;
    setSampleTypes(current => current.includes(type) ? current.filter(item => item !== type) : [...current, type]);
    setPage(1);
  }

  function browseSampleType(id: BrowseSampleType | '') {
    setFilters(discoveryDefaults);
    setSampleTypes(id ? [id] : []);
    setPage(1);
    resultHeading.current?.focus({preventScroll: true});
    resultHeading.current?.scrollIntoView({block: 'start'});
  }

  return <>
    <LandingHero studyCount={rows.length} sampleCount={uniqueSampleCount}
      humanCount={rows.filter(row => row.species.includes('Homo sapiens')).length}
      countsReady={!loading && !error} sampleTypeCounts={sampleTypeCounts} selected={sampleTypes}
      onBrowse={browseSampleType}/>
    <section className="collection study-catalog" id="collection-results" aria-labelledby="collection-title">
      <header className="section-head">
        <div className="collection-heading">
          <h2 id="collection-title" tabIndex={-1} ref={resultHeading}>
            {selectedSampleGroup?.name ?? (sampleTypes.length ? 'Study results' : 'All studies')}
          </h2>
          {sampleTypes.length > 0 && <button type="button" className="category-clear" onClick={() => browseSampleType('')}>
            <X size={15} aria-hidden="true"/> All sample types
          </button>}
        </div>
        {!loading && !error && <span className="result-count" aria-live="polite">
          {filtered.length.toLocaleString()} {filtered.length === 1 ? 'study' : 'studies'}
        </span>}
      </header>
      {sampleTypes.length > 0 && !loading && !error && <div className="catalog-topics">
        <p id="catalog-topic-label">Research topic</p>
        <div className="catalog-topic-options" role="group" aria-labelledby="catalog-topic-label">
          <button type="button" aria-pressed={!filters.studyCategory}
            onClick={() => updateFilter('studyCategory', '')}>All topics</button>
          {studyCategories.map(({id, name}) => {
            const count = topicCounts.get(id) ?? 0;
            return <button key={id} type="button" disabled={!count && filters.studyCategory !== id}
              aria-pressed={filters.studyCategory === id} onClick={() => updateFilter('studyCategory', id)}>
              {name} <span>{count.toLocaleString()}</span>
            </button>;
          })}
        </div>
      </div>}
      <div className="collection-searchbar">
        <label className="search">
          <Search size={18} aria-hidden="true"/>
          <input type="search" value={filters.search} onChange={event => updateFilter('search', event.target.value)}
            placeholder="Search by GSE, title, or study design" aria-label="Search studies"/>
        </label>
      </div>
      <details className="catalog-refine">
        <summary>Filter studies</summary>
        <div className="study-discovery">
          {!loading && !error && <div className="assay-shortcuts" role="group" aria-label="Assay shortcuts">
            {assayShortcuts.map(({value, label}) => {
              const Icon = shortcutIcons[value];
              return <button className="assay-shortcut" type="button" key={value}
                aria-pressed={value === selectedShortcut} onClick={() => chooseShortcut(value)}>
                <span className="assay-shortcut-icon"><Icon size={17} aria-hidden="true"/></span>
                <span className="assay-shortcut-copy">
                  <span>{label}</span>
                  <strong>{assayShortcutCount(value, facets).toLocaleString()}</strong>
                </span>
              </button>;
            })}
          </div>}
          <div className="filters study-search-target">
            <div className="discovery-fields discovery-assays">
              <label className="select"><span>Assay category</span>
                <select value={filters.assayCategory} onChange={event => updateAssayCategory(event.target.value)}>
                  <option value="">All categories ({facets.all.toLocaleString()})</option>
                  {facets.categories.filter(category => selectedAssayShortcut(category.name) !== specializedRNA)
                    .map(countedAssayOption)}
                  <optgroup label="Specialized RNA assays">
                    <option value={specializedRNA}>All specialized RNA assays ({facets.specialized.toLocaleString()})</option>
                    {specialtyGroups.map(countedAssayOption)}
                  </optgroup>
                </select>
              </label>
              <label className="select"><span>Specific assay</span>
                <select value={filters.specificAssay} disabled={!specificGroups.length}
                  onChange={event => updateFilter('specificAssay', event.target.value)}>
                  <option value="">{filters.assayCategory
                    ? `All assays in selection (${specificCount.toLocaleString()})` : 'Choose a category first'}</option>
                  {filters.assayCategory === specializedRNA
                    ? specificGroups.map(group => <optgroup label={group.name} key={group.name}>
                      {group.types.map(countedAssayOption)}
                    </optgroup>)
                    : specificGroups[0]?.types.map(countedAssayOption)}
                </select>
              </label>
            </div>
            <div className="discovery-fields discovery-samples">
              <label className="select"><span>Sample type</span>
                <select value="" onChange={event => toggleSample(event.target.value)}>
                  <option value="">{sampleTypes.length ? 'Add another type' : 'All sample types'}</option>
                  {browseSampleGroups.filter(group => !sampleTypes.includes(group.id)).map(({id, name}) =>
                    <option key={id} value={id}>{name}</option>)}
                </select>
              </label>
              {(['treatment', 'cellLines'] as const).map(key => <label key={key} className="select">
                <span>{key === 'treatment' ? 'Treatment' : 'Cell lines'}</span>
                <select value={filters[key]} onChange={event => updateFilter(key, event.target.value)}>
                  <option value="">Any</option>
                  <option value="Yes">Included</option><option>None identified</option>
                </select>
              </label>)}
            </div>
            {sampleTypes.length > 0 ? <div className="selected-specimens">
              <span>Study includes {sampleTypes.length === 1 ? '' : 'all of'}</span>
              {browseSampleGroups.filter(group => sampleTypes.includes(group.id)).map(({id, name}) =>
                <button type="button" key={id} onClick={() => toggleSample(id)} aria-label={`Remove ${name}`}>
                  {name} <X size={13} aria-hidden="true"/>
                </button>)}
            </div> : <label className="select topic-select"><span>Research topic</span>
              <select value={filters.studyCategory} onChange={event => updateFilter('studyCategory', event.target.value)}>
                <option value="">All topics</option>
                {studyCategories.map(({id, name}) => <option key={id} value={id}>{name}</option>)}
              </select>
            </label>}
            <details className="discovery-more"><summary>More filters
              {[filters.species, filters.strategy, filters.minimum, filters.maximum].some(Boolean) && ' (active)'}
            </summary><div className="discovery-fields">
            <label className="select"><span>Species</span>
              <select value={filters.species} onChange={event => updateFilter('species', event.target.value)}>
                <option value="">All species</option>{species.map(item => <option key={item}>{item}</option>)}
              </select>
            </label>
            <label className="select"><span>Experiment type</span>
              <select value={filters.strategy} onChange={event => updateFilter('strategy', event.target.value)}>
                <option value="">All experiment types</option>{strategies.map(item => <option key={item}>{item}</option>)}
              </select>
            </label>
            {(['minimum', 'maximum'] as const).map(key => <label className="select sample-bound" key={key}>
              <span>{key === 'minimum' ? 'Min samples' : 'Max samples'}</span>
              <input type="number" min="0" step="1" placeholder="Any" value={filters[key]}
                aria-label={key === 'minimum' ? 'Minimum samples' : 'Maximum samples'} aria-invalid={Boolean(rangeError)}
                aria-describedby={rangeError ? 'sample-range-error' : undefined} onChange={event => updateFilter(key, event.target.value)}/>
            </label>)}
            </div></details>
            {hasFilters && <button className="clear" type="button" onClick={() => {
              setFilters(discoveryDefaults); setSampleTypes([]); setPage(1);
            }}>Clear filters</button>}
          </div>
        </div>
      </details>
      {loading ? <Status kind="loading" title="Loading study collection"/>
        : error ? <Status kind="error" title="Unable to load study collection">{error}</Status>
        : rangeError ? <Status kind="error" title={rangeError} id="sample-range-error"/>
        : !filtered.length ? <Status kind="empty" title="No studies found">Try a different search or filter.</Status>
        : <>
          <div className="table-wrap" role="region" aria-label="Study results" tabIndex={0}>
            <table className="study-table">
              <thead><tr><th scope="col">Study</th>
                <th scope="col">Sample types</th><th scope="col">Assay</th><th scope="col">Samples</th></tr></thead>
              <tbody>{filtered.slice(start, start + pageSize).map(row => <tr key={row.study.gse}>
                <td><a className="study-cell" href={studyHref(row.study.gse)}
                  onClick={event => followLocalLink(event, () => onOpenStudy(row.study))}>
                  <span className="study-icon"><FileText size={17} aria-hidden="true"/></span>
                  <span><span className="accession">{row.study.gse} <ArrowUpRight size={13} aria-hidden="true"/></span>
                    <span className="study-title">{row.title}</span>
                    <span className="study-context">{[...row.species, ...(row.treatment === 'Yes' ? ['Treatment'] : []),
                      ...(row.cellLines === 'Yes' ? ['Cell lines'] : [])].join(' · ')}</span></span>
                </a></td>
                <td><div className="badges">{row.specimens.length ? row.specimens.map(item =>
                  <span className="badge" key={item}>{catalogLabel(item)}</span>) : 'Not reported'}</div></td>
                <td>{row.assayNames.join(', ') || 'Not reported'}
                  <span className="study-context">{row.strategy.join(', ')}</span></td>
                <td><span className="sample-number">{row.study.sample_count || '—'}</span></td>
              </tr>)}</tbody>
            </table>
          </div>
          <div className="pagination">
            <span aria-live="polite">Showing <b>{start + 1}–{Math.min(start + pageSize, filtered.length)}</b> of <b>{filtered.length.toLocaleString()}</b> studies</span>
            <div><button type="button" disabled={currentPage === 1} onClick={() => setPage(currentPage - 1)} aria-label="Previous page"><ChevronLeft size={16}/></button>
              <span>{currentPage} of {pages}</span>
              <button type="button" disabled={currentPage >= pages} onClick={() => setPage(currentPage + 1)} aria-label="Next page"><ChevronRight size={16}/></button></div>
          </div>
        </>}
    </section>
  </>;
}
