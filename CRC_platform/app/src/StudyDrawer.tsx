import {ArrowUpRight, ExternalLink, RefreshCw, X} from 'lucide-react';
import {followLocalLink, studyHref} from './navigation';
import {catalogFlag, catalogLabel, catalogLabels, speciesForStudy, strategiesForStudy, titleForStudy} from './normalize';
import {SampleTable} from './SampleTable';
import StudyAssayDetails from './StudyAssayDetails';
import {Dialog, Status} from './ui';
import type {SampleRecord, SimilarityData, Study} from './types';

export default function StudyDrawer({study, samples, loading, error, tableSearch, setTableSearch,
  onClose, onShowProfile, onOpenStudy, onRefresh, studies, graph, graphError}: {
  study: Study;
  samples: SampleRecord[];
  loading: boolean;
  error: string;
  tableSearch: string;
  setTableSearch: (query: string) => void;
  onClose: () => void;
  onShowProfile: () => void;
  onOpenStudy: (study: Study) => void;
  onRefresh: () => void;
  studies: Study[];
  graph: SimilarityData | null;
  graphError: string;
}) {
  const related = (graph?.edges ?? []).filter(edge => edge.source === study.gse || edge.target === study.gse)
    .map(edge => ({...edge, gse: edge.source === study.gse ? edge.target : edge.source}))
    .sort((a, b) => b.similarity - a.similarity);
  const available = new Map(studies.map(record => [record.gse, record]));

  return (
    <Dialog className="drawer study-drawer" titleId="study-drawer-title" onClose={onClose}>
      <div className="drawer-top"><div><div className="eyebrow">{study.gse}</div><h2 id="study-drawer-title">{titleForStudy(study)}</h2></div>
        <button className="close" type="button" onClick={onClose} aria-label="Close study details"><X size={20}/></button></div>
      <dl className="detail-meta"><div><dt>Species</dt><dd>{speciesForStudy(study).join(', ') || 'Not reported'}</dd></div>
        <div><dt>Reported samples</dt><dd>{study.sample_count || 'Not reported'}</dd></div></dl>
      <div className="detail-block"><p><b>Experiment type</b> {strategiesForStudy(study).join(', ') || 'Not reported'}</p>
        <StudyAssayDetails study={study}/>
        <p><b>Sample types</b> {catalogLabels(study.sample_types).map(catalogLabel).join(', ') || 'Not reported'}</p>
        <p><b>Treatment</b> {catalogFlag(study.contain_treatment)}</p>
        <p><b>Cell lines</b> {catalogFlag(study.contain_cell_lines)}</p>
        <p><b>Release status</b> {study.geo_release_status || 'Not reported'}</p>
        {study.geo_overall_design && <details><summary>Overall design</summary><p className="study-design-text">{study.geo_overall_design}</p></details>}
      </div>
      <div className="drawer-actions">
        <a className="visualize-button" href={studyHref(study.gse)} onClick={event => followLocalLink(event, onShowProfile)}>
          Visualize sample metadata <ArrowUpRight size={15} aria-hidden="true"/></a>
        <a className="drawer-action-link" href={studyHref(study.gse)} target="_blank" rel="noopener">
          Open study in new tab <ExternalLink size={14} aria-hidden="true"/></a>
        <a className="drawer-action-link" target="_blank" rel="noreferrer" href={`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${study.gse}`}>
          View GEO record <ExternalLink size={14} aria-hidden="true"/></a>
      </div>
      <section className="detail-section">
        <header className="detail-section-head"><div><h2>Sample metadata</h2></div>
          <button className="refresh" type="button" onClick={onRefresh}><RefreshCw size={15}/> Refresh</button></header>
        {loading ? <Status kind="loading" title="Loading sample metadata"/>
          : error ? <Status kind="error" title="Couldn’t load sample metadata">{error}</Status>
          : <SampleTable samples={samples} search={tableSearch} onSearch={setTableSearch}/>}
      </section>
      <section className="drawer-related">
        <h2>Similar studies</h2>
        <p>Ranked by text similarity in GEO study descriptions.</p>
        {graphError ? <p>Similarity data could not be loaded.</p>
          : !graph ? <p role="status">Loading similar studies…</p>
          : related.length ? <div className="neighbor-list">{related.map(edge => {
            const record = available.get(edge.gse);
            return <button key={edge.gse} type="button" disabled={!record} onClick={() => { if (record) onOpenStudy(record); }}>
              <div><b>{edge.gse}</b><strong>{edge.similarity.toFixed(2)}</strong></div><span>{edge.shared_terms}</span>
            </button>;
          })}</div> : <p>No qualifying connections for this study.</p>}
      </section>
    </Dialog>
  );
}
