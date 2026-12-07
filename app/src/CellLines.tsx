import { useDeferredValue, useEffect, useRef, useState, type ComponentType, type FormEvent, type ReactNode } from 'react';
import { ArrowDown, ArrowLeft, ArrowRight, ArrowUpRight, ChevronLeft, ChevronRight, Search } from 'lucide-react';
import type { CohortSummary, DrugResponseRow, ExpressionRow, MeasurementPage, ModelDetails, ModelList } from './cellLineTypes';
import { originNames } from './cellLineTypes';
import { PageHeader, Status } from './ui';
import { cohortSelectionHash, drugResponsePredictionHash } from './WorkspaceNavigation';
import modelMetadataArtwork from './assets/cohort-model-metadata.webp';
import geneExpressionArtwork from './assets/cohort-gene-expression.webp';
import drugResponseArtwork from './assets/cohort-drug-response.webp';
import './CellLines.css';

const api = '/api/cell-lines';
const origins = ['Primary', 'Primary-derived', 'Metastatic'];
const sources = ['GDSC2', 'CCLE', 'PRISM', 'CTRPv2'];
const screenSources: Partial<Record<string, string>> = {
  GDSC2: 'https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/',
  CCLE: 'https://pubmed.ncbi.nlm.nih.gov/22460905/',
  PRISM: 'https://depmap.org/repurposing/',
  CTRPv2: 'https://pmc.ncbi.nlm.nih.gov/articles/PMC13168506/',
};
const valueOrDash = (value: string | null | undefined) => value ?? '—';
const number = (value: number | null) => value == null ? '—' : Number(value.toPrecision(6)).toString();

type PayloadResult<T> = { status: 'success'; data: T } | { status: 'error'; error: string };
type PayloadState<T> = PayloadResult<T> | { status: 'loading' };

function usePayload<T>(path: string): PayloadState<T> {
  const [request, setRequest] = useState<{ path: string; result: PayloadResult<T> }>();
  useEffect(() => {
    const controller = new AbortController();
    async function load() {
      try {
        const response = await fetch(path, { signal: controller.signal });
        if (!response.ok) {
          const payload: unknown = await response.json().catch(() => null);
          const error = payload && typeof payload === 'object' && 'error' in payload ? payload.error : null;
          throw new Error(typeof error === 'string' && error ? error : 'Unable to load cell-line data.');
        }
        const data = await response.json() as T;
        if (!controller.signal.aborted) setRequest({ path, result: { status: 'success', data } });
      } catch (error) {
        if (!controller.signal.aborted) {
          const message = error instanceof Error ? error.message : 'Unable to load cell-line data.';
          setRequest({ path, result: { status: 'error', error: message } });
        }
      }
    }
    load();
    return () => controller.abort();
  }, [path]);
  return request?.path === path ? request.result : { status: 'loading' };
}

function QueryState({ state }: { state: PayloadState<unknown> }) {
  if (state.status === 'error') return <Status kind="error" title={state.error} />;
  if (state.status === 'loading') return <Status kind="loading" title="Loading cell-line data" />;
  return null;
}

interface FilterProps {
  label: string;
  value: string;
  onChange: (value: string) => void;
}

function TextSearch({ label, value, onChange }: FilterProps) {
  return <label className="search">
    <Search size={17} aria-hidden="true" />
    <input type="search" aria-label={label} placeholder={label} value={value}
      onChange={event => onChange(event.target.value)} />
  </label>;
}

function SelectFilter({ label, value, choices, onChange }: FilterProps & { choices: readonly string[] }) {
  return <label className="select">
    <span>{label}</span>
    <select value={value} onChange={event => onChange(event.target.value)}>
      <option value="">All</option>
      {choices.map(choice => <option key={choice}>{choice}</option>)}
    </select>
  </label>;
}

function Pagination({ data, setPage }: { data: MeasurementPage<unknown>; setPage: (page: number) => void }) {
  const pages = Math.max(1, Math.ceil(data.total / data.page_size));
  if (pages === 1) return null;
  return <div className="pagination">
    <span>{((data.page - 1) * data.page_size + 1).toLocaleString()}–{Math.min(data.page * data.page_size, data.total).toLocaleString()} of {data.total.toLocaleString()}</span>
    <div>
      <button type="button" disabled={data.page <= 1} onClick={() => setPage(data.page - 1)} aria-label="Previous page"><ChevronLeft size={16} /></button>
      <span className="page-number">{data.page} / {pages}</span>
      <button type="button" disabled={data.page >= pages} onClick={() => setPage(data.page + 1)} aria-label="Next page"><ChevronRight size={16} /></button>
    </div>
  </div>;
}

function SourceLink({ url, children }: { url: string; children: ReactNode }) {
  return <a href={url} target="_blank" rel="noreferrer">{children}</a>;
}

function CohortSource({ title, artwork, children }: { title: string; artwork: string; children: ReactNode }) {
  return <section className="cell-flow-source">
    <div className="cell-flow-source-copy">
      <h4>{title}</h4>
      {children}
    </div>
    <img className="cell-flow-source-art" src={artwork} alt="" width={560} height={560} decoding="async" />
  </section>;
}

function CohortArrows() {
  return <span className="cell-flow-arrows" aria-hidden="true">
    <span className="cell-flow-arrow" />
    <span className="cell-flow-arrow" />
    <span className="cell-flow-arrow" />
  </span>;
}

function CohortOverview() {
  const state = usePayload<CohortSummary>(api + '/summary');
  if (state.status !== 'success') return <QueryState state={state} />;
  const { data } = state;
  return <section className="cell-cohort" aria-labelledby="cell-cohort-title">
    <header className="cell-cohort-header">
      <h2 id="cell-cohort-title">How this cohort was built</h2>
    </header>
    <figure className="cell-workflow" aria-labelledby="cell-cohort-title">
      <section className="cell-flow-inputs" aria-labelledby="cell-flow-inputs-title">
        <h3 className="cell-flow-label" id="cell-flow-inputs-title">Source datasets</h3>
        <div className="cell-flow-sources">
          <CohortSource title="Model metadata" artwork={modelMetadataArtwork}>
            <p><SourceLink url="https://doi.org/10.25452/figshare.plus.27993248.v1">Broad DepMap 24Q4</SourceLink> supplied the starting model list. <SourceLink url="https://cellmodelpassports.sanger.ac.uk/documentation">Sanger Cell Model Passports</SourceLink> added model IDs and sample annotations.</p>
          </CohortSource>
          <CohortSource title="Gene expression" artwork={geneExpressionArtwork}>
            <p><SourceLink url="https://depmap.sanger.ac.uk/documentation/datasets/expression/">Merged Sanger/Broad RNA-seq</SourceLink> with {data.genes.toLocaleString()} gene rows per line on the log₂(TPM + 1) scale.</p>
            <p className="cell-flow-rna-sources">{data.rna_sources.map(row => `${row.models} ${row.label}`).join(' · ')}</p>
          </CohortSource>
          <CohortSource title="Drug response" artwork={drugResponseArtwork}>
            <p>Cell lines with an IC50 by screen</p>
            <ul className="cell-flow-screens" aria-label="Cell lines by drug screen">
              {data.screens.map(row => {
                const source = screenSources[row.label];
                return <li key={row.label}>
                  {source ? <SourceLink url={source}>{row.label}</SourceLink> : row.label}
                  <b>{row.models}</b>
                </li>;
              })}
            </ul>
          </CohortSource>
        </div>
      </section>
      <CohortArrows />
      <section className="cell-flow-step">
        <p className="cell-flow-label">Record linkage</p>
        <h3>Match by model ID</h3>
        <p>Join the datasets using DepMap and Sanger model IDs.</p>
        <p className="cell-flow-criteria">Keep colorectal cell lines with both RNA-seq and a numeric IC50.</p>
      </section>
      <CohortArrows />
      <a className="cell-flow-result cell-flow-result-link" href={cohortSelectionHash}
        aria-labelledby="cell-flow-result-label cell-flow-result-title cell-flow-result-action">
        <p className="cell-flow-label" id="cell-flow-result-label">Final cohort</p>
        <h3 id="cell-flow-result-title"><strong>{data.models.toLocaleString()}</strong> colorectal cell lines</h3>
        <h4>Sample origin</h4>
        <dl className="cell-flow-origins">
          {data.origins.map(row => <div key={row.label}>
            <dt>{originNames[row.label] ?? row.label}</dt>
            <dd>{row.models.toLocaleString()}</dd>
          </div>)}
        </dl>
        <span className="cell-flow-result-action" id="cell-flow-result-action">
          View cohort selection <ArrowRight size="1em" aria-hidden="true" />
        </span>
      </a>
    </figure>
    <p className="cell-cohort-note"><SourceLink url="https://www.cellosaurus.org/CVCL_2917">HCC-56</SourceLink> was excluded because Cellosaurus identifies it as a derivative of the gastric cancer line HSC-57.</p>
  </section>;
}

interface DirectoryFilters {
  q: string;
  origin: string;
  msi: string;
}

interface DirectoryProps {
  onSelect: (modelId: string) => void;
  filters: DirectoryFilters;
  setFilters: (filters: DirectoryFilters) => void;
}

function CellLineDirectory({ onSelect, filters, setFilters }: DirectoryProps) {
  const { q, origin, msi } = filters;
  const search = useDeferredValue(q);
  const state = usePayload<ModelList>(`${api}?${new URLSearchParams({ q: search, origin, msi })}`);
  const data = state.status === 'success' ? state.data : null;
  const update = (key: keyof DirectoryFilters, value: string) => setFilters({ ...filters, [key]: value });
  const directoryHeading = useRef<HTMLHeadingElement>(null);

  function scrollToDirectory() {
    const heading = directoryHeading.current;
    if (!heading) return;
    const reduceMotion = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
    heading.focus({ preventScroll: true });
    heading.scrollIntoView({ behavior: reduceMotion ? 'instant' : 'smooth', block: 'start' });
  }

  return <>
    <div className="cell-intro">
      <PageHeader title="Cell lines" className="cell-heading"
        description="Explore colorectal cell-line metadata, gene expression, and drug response."
        aside={<div className="cell-heading-actions">
          <a className="cell-directory-jump cell-prediction-link" href={drugResponsePredictionHash}>
            Drug response prediction <ArrowRight size="1em" aria-hidden="true" />
          </a>
          <button type="button" className="cell-directory-jump" onClick={scrollToDirectory}>
            Browse cell lines <ArrowDown size="1em" aria-hidden="true" />
          </button>
        </div>} />
      {state.status !== 'error' && <CohortOverview />}
    </div>
    <section className="collection cell-data" aria-labelledby="cell-directory">
      <div className="section-head">
        <div><h2 id="cell-directory" ref={directoryHeading} tabIndex={-1}>Browse cell lines</h2>
          {data && <p role="status">{data.items.length} of {data.total} cell lines</p>}
        </div>
      </div>
      <div className="filters cell-filters">
        <TextSearch label="Search cell lines by name or ID" value={q} onChange={value => update('q', value)} />
        <SelectFilter label="Sample origin" value={origin} choices={origins} onChange={value => update('origin', value)} />
        <SelectFilter label="MSI status" value={msi} choices={['MSI', 'MSS', 'Unknown']} onChange={value => update('msi', value)} />
      </div>
      <QueryState state={state} />
      {data?.items.length ? <div className="table-wrap" role="region" aria-label="Cell line results" tabIndex={0}>
        <table className="sample-table cell-table">
          <thead><tr><th>Cell line</th><th>DepMap ID</th><th>Sample origin</th><th>Tumor subtype</th><th>MSI status</th></tr></thead>
          <tbody>{data.items.map(model => <tr key={model.depmap_model_id}>
            <td><button type="button" className="cell-model-link" onClick={() => onSelect(model.depmap_model_id)}>
              {model.model_name}<ArrowUpRight size={13} aria-hidden="true" />
            </button></td>
            <td>{model.depmap_model_id}</td><td>{valueOrDash(model.origin_category)}</td>
            <td>{valueOrDash(model.broad_oncotree_subtype)}</td><td>{model.sanger_msi_status ?? 'Unknown'}</td>
          </tr>)}</tbody>
        </table>
      </div> : data && <Status kind="empty" title="No matching cell lines" />}
    </section>
  </>;
}

type MeasurementKind = 'expression' | 'drug-responses';

interface MeasurementsProps<Row> {
  modelId: string;
  kind: MeasurementKind;
  Table: ComponentType<{ rows: Row[] }>;
}

function Measurements<Row>({ modelId, kind, Table }: MeasurementsProps<Row>) {
  const isExpression = kind === 'expression';
  const [query, setQuery] = useState('');
  const [search, setSearch] = useState('');
  const [source, setSource] = useState('');
  const [page, setPage] = useState(1);
  const params = new URLSearchParams({ q: search, page: String(page) });
  if (!isExpression) params.set('source', source);
  const state = usePayload<MeasurementPage<Row>>(`${api}/${modelId}/${kind}?${params}`);
  const data = state.status === 'success' ? state.data : null;

  function submit(event: FormEvent<HTMLFormElement>) {
    event.preventDefault();
    setSearch(query.trim());
    setPage(1);
  }

  return <section className="collection cell-data cell-measurements" aria-labelledby="cell-measurements-title">
    <div className="section-head"><div>
      <h2 id="cell-measurements-title">{isExpression ? 'Gene expression' : 'Drug responses'}</h2>
      <p>{isExpression ? 'Expression on the log₂(TPM + 1) scale.' : 'IC50 values and scales as reported by each screen.'}</p>
    </div></div>
    <form className="filters cell-filters" onSubmit={submit}>
      <TextSearch label={isExpression ? 'Search by gene symbol or Ensembl ID' : 'Search by drug name or ID'}
        value={query} onChange={setQuery} />
      <button type="submit" className="open-study cell-search-submit">Search</button>
      {!isExpression && <SelectFilter label="Source" value={source} choices={sources}
        onChange={value => { setSource(value); setPage(1); }} />}
    </form>
    <QueryState state={state} />
    {data?.items.length ? <>
      <div className="table-wrap" role="region" aria-label={isExpression ? 'Gene expression results' : 'Drug response results'} tabIndex={0}>
        <Table rows={data.items} />
      </div>
      <Pagination data={data} setPage={setPage} />
    </> : data && <Status kind="empty" title={isExpression ? 'No matching genes' : 'No matching drug responses'} />}
  </section>;
}

function ExpressionTable({ rows }: { rows: ExpressionRow[] }) {
  return <table className="sample-table cell-table">
    <thead><tr><th>Gene symbol</th><th>Ensembl ID</th><th>Source gene ID</th><th>log₂(TPM + 1)</th></tr></thead>
    <tbody>{rows.map(gene => <tr key={gene.gene_id}>
      <td>{valueOrDash(gene.gene_symbol)}</td><td>{valueOrDash(gene.ensembl_gene_id)}</td>
      <td>{gene.gene_id}</td><td>{gene.log2_tpm == null ? 'Missing' : number(gene.log2_tpm)}</td>
    </tr>)}</tbody>
  </table>;
}

function DrugName({ row }: { row: DrugResponseRow }) {
  const matches = row.possible_pubchem_matches;
  if (!matches?.length) {
    return <>{row.drug_name}{row.drug_name_original && row.drug_name_original !== row.drug_name &&
      <small className="cell-secondary">{row.drug_name_original}</small>}</>;
  }
  return <>
    <small className="cell-secondary cell-match-label">{matches.length === 1 ? 'Possible match' : 'Possible matches'}</small>
    <ul className="cell-pubchem-matches">
      {matches.map(match => <li key={match.cid}>
        <a href={`https://pubchem.ncbi.nlm.nih.gov/compound/${match.cid}`} target="_blank" rel="noreferrer">
          {match.name}
        </a>
      </li>)}
    </ul>
    <small className="cell-secondary">GDSC2 label {row.drug_name_original ?? row.drug_name}</small>
  </>;
}

function DrugResponseTable({ rows }: { rows: DrugResponseRow[] }) {
  return <table className="sample-table cell-table">
    <thead><tr><th>Drug</th><th>Screen</th><th>Drug ID</th><th>Response</th><th>AUC</th><th>Target / pathway</th></tr></thead>
    <tbody>{rows.map(row => <tr key={row.response_id}>
      <td className="cell-drug-name"><DrugName row={row} /></td>
      <td>{row.source}</td><td>{valueOrDash(row.drug_id)}</td>
      <td>{number(row.response_value)}<small className="cell-secondary">{row.response_scale}</small></td>
      <td>{number(row.auc)}</td>
      <td>{valueOrDash(row.target_annotation)}
        {(row.pathway_name || row.mechanism) && <small className="cell-secondary">{row.pathway_name || row.mechanism}</small>}
      </td>
    </tr>)}</tbody>
  </table>;
}

function CellLineDetail({ modelId, onBack }: { modelId: string; onBack: () => void }) {
  const state = usePayload<ModelDetails>(`${api}/${modelId}`);
  const [selected, setSelected] = useState<MeasurementKind>('expression');
  const model = state.status === 'success' ? state.data : null;
  const collectionSite = model?.reviewed_collection_site ?? model?.broad_sample_collection_site;
  return <div className="cell-detail">
    <button type="button" className="back-link" onClick={onBack}><ArrowLeft size="1em" aria-hidden="true" /> All cell lines</button>
    <QueryState state={state} />
    {model && <>
      <PageHeader title={model.model_name} className="cell-heading"
        description={`${model.depmap_model_id} · ${model.sanger_model_id}`} />
      <section className="profile-section" aria-labelledby="cell-metadata-title">
        <h2 id="cell-metadata-title">Model metadata</h2>
        <dl className="cell-facts">
          {[
            ['Sample origin', model.origin_category], ['Collection site', collectionSite?.replaceAll('_', ' ')],
            ['Sanger sample site', model.sanger_sample_site], ['Tumor subtype', model.broad_oncotree_subtype],
            ['MSI status', model.sanger_msi_status ?? 'Unknown'], ['Broad growth pattern', model.broad_growth_pattern],
            ['Sanger growth properties', model.sanger_growth_properties], ['Age at sampling', model.broad_age_at_sampling],
            ['Sex', model.broad_sex], ['Cellosaurus ID', model.cellosaurus_id],
            ['RNA-seq source', model.rna_source],
          ].map(([label, value]) => <div key={label}><dt>{label}</dt><dd>{valueOrDash(value)}</dd></div>)}
        </dl>
        {model.origin_review_note && <p>{model.origin_review_note}{model.origin_review_source &&
          <> <a href={model.origin_review_source} target="_blank" rel="noreferrer">Source</a></>}</p>}
      </section>
      <div className="cell-view-switch" role="group" aria-label="Cell line measurements">
        <button type="button" aria-pressed={selected === 'expression'} onClick={() => setSelected('expression')}>Gene expression</button>
        <button type="button" aria-pressed={selected === 'drug-responses'} onClick={() => setSelected('drug-responses')}>Drug responses</button>
      </div>
      {selected === 'expression'
        ? <Measurements key="expression" modelId={modelId} kind="expression" Table={ExpressionTable} />
        : <Measurements key="drug-responses" modelId={modelId} kind="drug-responses" Table={DrugResponseTable} />}
    </>}
  </div>;
}

export default function CellLines() {
  const [selected, setSelected] = useState<string | null>(null);
  const [filters, setFilters] = useState<DirectoryFilters>({ q: '', origin: '', msi: '' });
  function changeModel(modelId: string | null) {
    setSelected(modelId);
    window.scrollTo(0, 0);
  }
  return selected
    ? <CellLineDetail key={selected} modelId={selected} onBack={() => changeModel(null)} />
    : <CellLineDirectory filters={filters} setFilters={setFilters} onSelect={changeModel} />;
}
