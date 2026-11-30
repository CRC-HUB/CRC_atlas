import {lazy, Suspense, useMemo, useRef, useState} from 'react';
import {ArrowUpRight, ChevronLeft, ChevronRight, Database, Dna, FileText, FlaskConical, Search, X} from 'lucide-react';
import LandingHero from './LandingHero';
import {catalogFlag, catalogLabel, catalogLabels, speciesForStudy, strategiesForStudy, titleForStudy} from './normalize';
import type {Study} from './types';
import {MetricCard, Status} from './ui';
import './StudyCollection.css';

const FileReview = lazy(() => import('./FileReview'));
const pageSize = 10;
const defaults = {search: '', assay: '', treatment: '', cellLines: '', species: '', strategy: '', minimum: '', maximum: ''};
const searchable = (text: string) => text.toLowerCase().replace(/[-_]/g, ' ');

export default function StudyCollection({studies, uniqueSampleCount, loading, error, onOpenStudy}: {
  studies: Study[];
  uniqueSampleCount: number | string;
  loading: boolean;
  error?: string;
  onOpenStudy: (study: Study) => void;
}) {
  const [filters, setFilters] = useState(defaults);
  const [sampleTypes, setSampleTypes] = useState<string[]>([]);
  const [page, setPage] = useState(1);
  const [chosen, setChosen] = useState<string[]>([]);
  const [review, setReview] = useState<string[] | null>(null);
  const searchInput = useRef<HTMLInputElement>(null);
  const rows = useMemo(() => studies.map(study => {
    const title = titleForStudy(study);
    const species = speciesForStudy(study);
    const strategy = strategiesForStudy(study);
    const assays = catalogLabels(study.seq_type);
    const specimens = catalogLabels(study.sample_types);
    const treatment = catalogFlag(study.contain_treatment);
    const cellLines = catalogFlag(study.contain_cell_lines);
    const keywords = searchable([study.gse, title, study.geo_overall_design, ...species, ...strategy,
      ...assays, ...specimens, ...assays.map(catalogLabel), ...specimens.map(catalogLabel)].join(' '));
    return {study, title, species, strategy, assays, specimens, treatment, cellLines, keywords};
  }), [studies]);
  const species = useMemo(() => [...new Set(rows.flatMap(row => row.species))].sort(), [rows]);
  const strategies = useMemo(() => [...new Set(rows.flatMap(row => row.strategy))].sort(), [rows]);
  const assays = useMemo(() => [...new Set(rows.flatMap(row => row.assays))]
    .sort((a, b) => catalogLabel(a).localeCompare(catalogLabel(b))), [rows]);
  const specimens = useMemo(() => [...new Set(rows.flatMap(row => row.specimens))]
    .sort((a, b) => catalogLabel(a).localeCompare(catalogLabel(b))), [rows]);

  const min = filters.minimum === '' ? 0 : Number(filters.minimum);
  const max = filters.maximum === '' ? Infinity : Number(filters.maximum);
  const hasBounds = filters.minimum !== '' || filters.maximum !== '';
  const invalid = [filters.minimum, filters.maximum].some(value =>
    value !== '' && (!/^\d+$/.test(value) || !Number.isSafeInteger(Number(value))));
  const rangeError = invalid ? 'Enter a whole number of samples, zero or higher.'
    : min > max ? 'The minimum sample count must be at most the maximum.' : '';
  const query = searchable(filters.search).trim().split(/\s+/).filter(Boolean);
  const hasFilters = Object.values(filters).some(Boolean) || sampleTypes.length > 0;
  const filtered = rangeError ? [] : rows.filter(row => {
    const reported = (row.study.sample_count ?? '').trim();
    return (!hasBounds || (/^\d+$/.test(reported) && Number(reported) >= min && Number(reported) <= max))
      && query.every(term => row.keywords.includes(term))
      && sampleTypes.every(type => row.specimens.includes(type))
      && (!filters.assay || row.assays.includes(filters.assay))
      && (!filters.treatment || row.treatment === filters.treatment)
      && (!filters.cellLines || row.cellLines === filters.cellLines)
      && (!filters.species || row.species.includes(filters.species))
      && (!filters.strategy || row.strategy.includes(filters.strategy));
  });
  const pages = Math.max(1, Math.ceil(filtered.length / pageSize));
  const currentPage = Math.min(page, pages);
  const start = (currentPage - 1) * pageSize;

  function updateFilter(key: keyof typeof defaults, value: string) {
    setFilters(current => ({...current, [key]: value}));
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
        <MetricCard label="Curated studies" value={studies.length} icon={Database} note="GEO series in this atlas"/>
        <MetricCard label="Unique samples" value={uniqueSampleCount} icon={FlaskConical} tone="indigo" note="One per saved GEO sample ID"/>
        <MetricCard label="Human studies" value={rows.filter(row => row.species.includes('Homo sapiens')).length}
          icon={Dna} tone="amber" note="Includes mixed-species studies"/>
      </div>}
    </div>
    <section className="collection study-catalog" aria-labelledby="collection-title">
      <header className="section-head">
        <div><h2 id="collection-title">Explore studies</h2><p>Find studies that match your research question.</p></div>
        {!loading && !error && <span className="result-count" aria-live="polite">
          {filtered.length.toLocaleString()} {filtered.length === 1 ? 'study' : 'studies'}
        </span>}
      </header>
      <div className="filters study-search-target">
        <label className="search">
          <Search size={18} aria-hidden="true"/>
          <input ref={searchInput} type="search" value={filters.search} onChange={event => updateFilter('search', event.target.value)}
            placeholder="Search by GSE, title, or study design" aria-label="Search studies"/>
        </label>
        <div className="discovery-fields">
          <label className="select"><span>Sample type</span>
            <select value="" onChange={event => toggleSample(event.target.value)}>
              <option value="">{sampleTypes.length ? 'Add another type' : 'All sample types'}</option>
              {specimens.filter(item => !sampleTypes.includes(item)).map(item =>
                <option key={item} value={item}>{catalogLabel(item)}</option>)}
            </select>
          </label>
          <label className="select"><span>Assay</span>
            <select value={filters.assay} onChange={event => updateFilter('assay', event.target.value)}>
              <option value="">All assays</option>
              {assays.map(item => <option key={item} value={item}>{catalogLabel(item)}</option>)}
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
          setFilters(defaults); setSampleTypes([]); setPage(1);
        }}>Clear filters</button>}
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
                <td><button className="study-cell" type="button" onClick={() => onOpenStudy(row.study)}>
                  <span className="study-icon"><FileText size={17} aria-hidden="true"/></span>
                  <span><span className="accession">{row.study.gse} <ArrowUpRight size={13} aria-hidden="true"/></span>
                    <span className="study-title">{row.title}</span>
                    <span className="study-context">{[...row.species, ...(row.treatment === 'Yes' ? ['Treatment'] : []),
                      ...(row.cellLines === 'Yes' ? ['Cell lines'] : [])].join(' · ')}</span></span>
                </button></td>
                <td><div className="badges">{row.specimens.length ? row.specimens.map(item =>
                  <span className="badge" key={item}>{catalogLabel(item)}</span>) : 'Not reported'}</div></td>
                <td>{row.assays.map(catalogLabel).join(', ') || 'Not reported'}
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
