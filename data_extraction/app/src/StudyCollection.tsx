import {lazy, Suspense, useMemo, useRef, useState} from 'react';
import {ArrowUpRight, ChevronLeft, ChevronRight, Database, Dna, FileText, FlaskConical, Search} from 'lucide-react';
import LandingHero from './LandingHero';
import {speciesForStudy, strategiesForStudy, titleForStudy} from './normalize';
import type {Study} from './types';
import {MetricCard, Status} from './ui';
import './StudyCollection.css';

const FileReview = lazy(() => import('./FileReview'));
const pageSize = 10;
const defaults = {search: '', species: '', strategy: '', minimum: '', maximum: ''};

export default function StudyCollection({studies, loading, error, onOpenStudy}: {
  studies: Study[];
  loading: boolean;
  error?: string;
  onOpenStudy: (study: Study) => void;
}) {
  const [filters, setFilters] = useState(defaults);
  const [page, setPage] = useState(1);
  const [chosen, setChosen] = useState<string[]>([]);
  const [review, setReview] = useState<string[] | null>(null);
  const searchInput = useRef<HTMLInputElement>(null);
  const rows = useMemo(() => studies.map(study => ({
    study, title: titleForStudy(study), species: speciesForStudy(study), strategy: strategiesForStudy(study),
  })), [studies]);
  const species = useMemo(() => [...new Set(rows.flatMap(row => row.species))].sort(), [rows]);
  const strategies = useMemo(() => [...new Set(rows.flatMap(row => row.strategy))].sort(), [rows]);

  const min = filters.minimum === '' ? 0 : Number(filters.minimum);
  const max = filters.maximum === '' ? Infinity : Number(filters.maximum);
  const hasBounds = filters.minimum !== '' || filters.maximum !== '';
  const invalid = [filters.minimum, filters.maximum].some(value =>
    value !== '' && (!/^\d+$/.test(value) || !Number.isSafeInteger(Number(value))));
  const rangeError = invalid ? 'Enter a whole number of samples, zero or higher.'
    : min > max ? 'The minimum sample count must be at most the maximum.' : '';
  const query = filters.search.trim().toLowerCase();
  const filtered = rangeError ? [] : rows.filter(row => {
    const reported = (row.study.sample_count ?? '').trim();
    return (!hasBounds || (/^\d+$/.test(reported) && Number(reported) >= min && Number(reported) <= max))
      && (!query || [row.study.gse, row.title, ...row.species, ...row.strategy].join(' ').toLowerCase().includes(query))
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
        <MetricCard label="Reported samples" value={studies.reduce((sum, study) => sum + (Number(study.sample_count) || 0), 0)}
          icon={FlaskConical} tone="indigo" note="Across all collected studies"/>
        <MetricCard label="Human studies" value={rows.filter(row => row.species.includes('Homo sapiens')).length}
          icon={Dna} tone="amber" note="Includes mixed-species studies"/>
      </div>}
    </div>
    <section className="collection study-catalog" aria-labelledby="collection-title">
      <header className="section-head">
        <div><h2 id="collection-title">Study collection</h2><p>Search by accession or title, or narrow the collection by sample characteristics.</p></div>
        {!loading && !error && <span className="result-count">
          {filtered.length.toLocaleString()} {filtered.length === 1 ? 'study' : 'studies'}
        </span>}
      </header>
      <div className="filters study-search-target">
        <label className="search">
          <Search size={18} aria-hidden="true"/>
          <input ref={searchInput} type="search" value={filters.search} onChange={event => updateFilter('search', event.target.value)}
            placeholder="Search by GSE, title, or keyword" aria-label="Search studies"/>
        </label>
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
        {Object.values(filters).some(Boolean) && <button className="clear" type="button" onClick={() => {
          setFilters(defaults); setPage(1);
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
                <th scope="col">Species</th><th scope="col">Experiment type</th><th scope="col">Samples</th></tr></thead>
              <tbody>{filtered.slice(start, start + pageSize).map(row => <tr key={row.study.gse}>
                <td><input type="checkbox" aria-label={`Select ${row.study.gse}`} checked={chosen.includes(row.study.gse)}
                  onChange={event => select(row.study.gse, event.target.checked)}/></td>
                <td><button className="study-cell" type="button" onClick={() => onOpenStudy(row.study)}>
                  <span className="study-icon"><FileText size={17} aria-hidden="true"/></span>
                  <span><span className="accession">{row.study.gse} <ArrowUpRight size={13} aria-hidden="true"/></span>
                    <span className="study-title">{row.title}</span></span>
                </button></td>
                <td><div className="species">{row.species.length ? row.species.map(item => <span key={item}>{item}</span>) : 'Not reported'}</div></td>
                <td><div className="badges">{row.strategy.length ? row.strategy.slice(0, 2).map(item =>
                  <span className="badge" key={item}>{item}</span>) : <span className="muted">Not reported</span>}
                  {row.strategy.length > 2 && <span className="badge" title={row.strategy.slice(2).join(', ')}>+{row.strategy.length - 2}</span>}</div></td>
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
