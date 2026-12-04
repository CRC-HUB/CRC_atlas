import {lazy, Suspense, useMemo, useRef, useState} from 'react';
import {Activity, ArrowUpRight, ChartNoAxesColumn, ChevronLeft, ChevronRight, Combine, Database, Dna,
  FileText, FlaskConical, Grid2X2, Layers, Scan, Search, X} from 'lucide-react';
import LandingHero from './LandingHero';
import {followLocalLink, studyHref} from './navigation';
import {catalogFlag, catalogLabel, catalogLabels, speciesForStudy, strategiesForStudy, titleForStudy} from './normalize';
import {applyAssayShortcut, assayFacets, assayMemberships, assayShortcutCount, assayShortcuts, changeAssayCategory,
  discoveryDefaults, distinctStudies, filterStudies, searchable, selectedAssayShortcut, specializedRNA,
  specificAssayGroups} from './studyDiscovery';
import type {Study} from './types';
import {MetricCard, Status} from './ui';
import './StudyCollection.css';

const FileReview = lazy(() => import('./FileReview'));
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
  const [sampleTypes, setSampleTypes] = useState<string[]>([]);
  const [page, setPage] = useState(1);
  const [chosen, setChosen] = useState<string[]>([]);
  const [review, setReview] = useState<string[] | null>(null);
  const searchInput = useRef<HTMLInputElement>(null);
  const rows = useMemo(() => distinctStudies(studies).map(study => {
    const title = titleForStudy(study);
    const species = speciesForStudy(study);
    const strategy = strategiesForStudy(study);
    const rawAssays = catalogLabels(study.seq_type);
    const memberships = assayMemberships(study.assays);
    const assayNames = [...new Set(study.assays?.map(assay => assay.assay_type) ?? rawAssays.map(catalogLabel))];
    const specimens = catalogLabels(study.sample_types);
    const treatment = catalogFlag(study.contain_treatment);
    const cellLines = catalogFlag(study.contain_cell_lines);
    const keywords = searchable([study.gse, title, study.geo_overall_design, ...species, ...strategy,
      ...rawAssays, ...specimens, ...specimens.map(catalogLabel),
      ...memberships.flatMap(assay => [assay.assay_type, assay.assay_category])].join(' '));
    return {study, title, species, strategy, assayMemberships: memberships, assayNames, specimens, treatment, cellLines, keywords};
  }), [studies]);
  const species = useMemo(() => [...new Set(rows.flatMap(row => row.species))].sort(), [rows]);
  const strategies = useMemo(() => [...new Set(rows.flatMap(row => row.strategy))].sort(), [rows]);
  const specimens = useMemo(() => [...new Set(rows.flatMap(row => row.specimens))]
    .sort((a, b) => catalogLabel(a).localeCompare(catalogLabel(b))), [rows]);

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

  function toggleSample(type: string) {
    if (!type) return;
    setSampleTypes(current => current.includes(type) ? current.filter(item => item !== type) : [...current, type]);
    setPage(1);
  }

  function focusSearch() {
    const input = searchInput.current;
    if (!input) return;
    input.focus({preventScroll: true});
    const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
    input.scrollIntoView({behavior: reduce ? 'instant' : 'smooth', block: 'center'});
  }

  function select(gse: string, checked: boolean) {
    setChosen(current => checked ? [...current, gse] : current.filter(id => id !== gse));
  }

  return <>
    <div className="study-intro">
      <LandingHero onSearch={focusSearch}/>
      {!loading && !error && <div className="metrics">
        <MetricCard label="Curated studies" value={rows.length} icon={Database} note="GEO series in this atlas"/>
        <MetricCard label="Unique samples" value={uniqueSampleCount} icon={FlaskConical} tone="indigo" note="One per saved GEO sample ID"/>
        <MetricCard label="Human studies" value={rows.filter(row => row.species.includes('Homo sapiens')).length}
          icon={Dna} tone="amber" note="Includes mixed-species studies"/>
      </div>}
    </div>
    <section className="collection study-catalog" aria-labelledby="collection-title">
      <header className="section-head">
        <h2 id="collection-title">Explore studies</h2>
        {!loading && !error && <span className="result-count" aria-live="polite">
          {filtered.length.toLocaleString()} {filtered.length === 1 ? 'study' : 'studies'}
        </span>}
      </header>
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
          <label className="search">
            <Search size={18} aria-hidden="true"/>
            <input ref={searchInput} type="search" value={filters.search} onChange={event => updateFilter('search', event.target.value)}
              placeholder="Search by GSE, title, or study design" aria-label="Search studies"/>
          </label>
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
                {specimens.filter(item => !sampleTypes.includes(item)).map(item =>
                  <option key={item} value={item}>{catalogLabel(item)}</option>)}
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
          {sampleTypes.length > 0 && <div className="selected-specimens">
            <span>Study includes {sampleTypes.length === 1 ? '' : 'all of'}</span>
            {sampleTypes.map(type => <button type="button" key={type} onClick={() => toggleSample(type)}
              aria-label={`Remove ${catalogLabel(type)}`}>{catalogLabel(type)} <X size={13} aria-hidden="true"/></button>)}
          </div>}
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
      <div className="file-toolbar">
        <span aria-live="polite">{chosen.length} selected</span>
        <button type="button" disabled={!chosen.length} onClick={() => setReview([...chosen])}>Review GEO files</button>
        {chosen.length > 0 && <button type="button" onClick={() => setChosen([])}>Clear selection</button>}
      </div>
      {loading ? <Status kind="loading" title="Loading study collection"/>
        : error ? <Status kind="error" title="Unable to load study collection">{error}</Status>
        : rangeError ? <Status kind="error" title={rangeError} id="sample-range-error"/>
        : !filtered.length ? <Status kind="empty" title="No studies found">Try a different search or filter.</Status>
        : <>
          <div className="table-wrap" role="region" aria-label="Study results" tabIndex={0}>
            <table className="study-table">
              <thead><tr><th scope="col"><span className="sr-only">Select</span></th><th scope="col">Study</th>
                <th scope="col">Sample types</th><th scope="col">Assay</th><th scope="col">Samples</th></tr></thead>
              <tbody>{filtered.slice(start, start + pageSize).map(row => <tr key={row.study.gse}>
                <td><input type="checkbox" aria-label={`Select ${row.study.gse}`} checked={chosen.includes(row.study.gse)}
                  onChange={event => select(row.study.gse, event.target.checked)}/></td>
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
    {review && <Suspense fallback={<Status kind="loading" title="Opening GEO file review"/>}>
      <FileReview accessions={review} onClose={() => setReview(null)}/>
    </Suspense>}
  </>;
}
