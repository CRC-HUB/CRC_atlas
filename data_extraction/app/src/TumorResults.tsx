import {useMemo, useRef, useState} from 'react';
import {ArrowLeft, ArrowUpRight} from 'lucide-react';
import PredictionScatter, {extent, type PlotPoint} from './PredictionScatter';
import {drugResponsePredictionHash} from './WorkspaceNavigation';
import {Status} from './ui';
import {useResource} from './useResource';
import snapshotUrl from './assets/tumor-results.json?url';
import './DrugResponsePrediction.css';
import './TumorResults.css';

interface Sample { gsm: string; gse: string; predictions: number[]; scores: number[] }
interface Association { rho: number; q: number; byStudy: number[] }
interface Snapshot {
  studies: string[];
  drugs: string[];
  pathways: string[];
  samples: Sample[];
  associations: Record<string, Record<string, Association>>;
}

const number = new Intl.NumberFormat('en-US');
const signed = (value: number) => (value > 0 ? '+' : '') + value.toFixed(3);
const abbreviations = new Set(['DNA', 'E2F', 'G2M', 'IL2', 'IL6', 'JAK', 'STAT3', 'STAT5', 'KRAS', 'MYC', 'MTOR', 'MTORC1', 'P53', 'PI3K', 'AKT', 'TGF', 'TNFA', 'NFKB', 'UV', 'WNT', 'V1', 'V2']);
function pathwayName(key: string) {
  const text = key.replace(/^HALLMARK_/, '').split('_').map(word =>
    abbreviations.has(word) ? word : word === 'DN' ? 'down' : word.toLowerCase()).join(' ');
  return text[0].toUpperCase() + text.slice(1);
}

function Explorer({data}: {data: Snapshot}) {
  const {drugs, pathways, studies, samples, associations} = data;
  const [drug, setDrug] = useState('Oxaliplatin');
  const [pathway, setPathway] = useState('HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION');
  const [study, setStudy] = useState('');
  const [gsm, setGsm] = useState(samples[0].gsm);
  const sampleSection = useRef<HTMLElement>(null);
  const counts = useMemo(() => {
    const counts = new Map<string, number>();
    samples.forEach(s => counts.set(s.gse, (counts.get(s.gse) ?? 0) + 1));
    return counts;
  }, [samples]);
  const passing = useMemo(() => Object.values(associations)
    .flatMap(rows => Object.values(rows)).filter(row => row.q < .05).length, [associations]);
  const shown = useMemo(() => samples.filter(s => !study || s.gse === study), [samples, study]);
  const current = shown.find(s => s.gsm === gsm) ?? shown[0];
  const drugIndex = drugs.indexOf(drug);
  const pathwayIndex = pathways.indexOf(pathway);
  const pair = associations[drug][pathway];
  const ranked = useMemo(() => [...pathways].sort((a,b) =>
    Math.abs(associations[drug][b].rho) - Math.abs(associations[drug][a].rho)), [associations, drug, pathways]);
  const points: PlotPoint[] = useMemo(() => shown.map(sample => ({
    id: sample.gsm, label: sample.gsm, series: 'tumor', x: sample.scores[pathwayIndex], y: sample.predictions[drugIndex],
    details: [['Study', sample.gse], ['ssGSEA score', sample.scores[pathwayIndex].toFixed(4)],
      [drug + ' · predicted ln(IC₅₀)', sample.predictions[drugIndex].toFixed(4)]],
  })), [shown, pathwayIndex, drugIndex, drug]);
  function openStudy(gse: string) {
    setStudy(gse);
    sampleSection.current?.focus({preventScroll: true});
    sampleSection.current?.scrollIntoView({block: 'start'});
  }
  return <article className="prediction-story tr-page">
    <header className="ps-hero"><div className="ps-inner">
      <a className="ps-back" href={drugResponsePredictionHash}><ArrowLeft size={16}/> Back to drug response prediction</a>
      <div className="ps-hero-grid"><div><h1>Drug response in colorectal tumors</h1>
        <p className="ps-question">Can pathway activity be linked to predicted drug sensitivity?</p>
        <p className="ps-answer">The network trained on 48 GDSC2 cell lines was applied to {number.format(samples.length)} tumors from {studies.length} GEO studies. For each tumor, responses to {drugs.length} drugs were predicted from aligned RNA expression.</p>
      </div><div className="ps-scoreboard">
        <h2>Pathway–drug associations</h2>
        <div className="tr-finding"><strong>{number.format(passing)}</strong> of {number.format(drugs.length * pathways.length)} pairs</div>
        <p className="ps-answer">An exploratory 5% false discovery rate threshold was met for these pairs. Patient treatment outcomes were not measured in this analysis.</p>
      </div></div>
    </div></header>

    <section className="ps-section ps-paper" aria-labelledby="tr-associations"><div className="ps-inner">
      <h2 id="tr-associations">Which patterns were seen across studies?</h2>
      <p className="ps-lead">For each drug, predicted responses were compared with {pathways.length} Hallmark pathway scores. Correlations were calculated within each study so that a large study was given the same weight as a small one in the average.</p>
      <div className="tr-controls">
        <label className="ps-select">Drug<select value={drug} onChange={e => setDrug(e.target.value)}>{drugs.map(d => <option key={d}>{d}</option>)}</select></label>
        <label className="ps-select">Hallmark pathway<select value={pathway} onChange={e => setPathway(e.target.value)}>{pathways.map(p => <option key={p} value={p}>{pathwayName(p)}</option>)}</select></label>
      </div>
      <div className="tr-pair-grid">
        <div className="tr-pair-summary">
          <h3>{drug} and {pathwayName(pathway)}</h3>
          <dl className="tr-stat"><div><dt>Mean within-study correlation (ρ)</dt><dd>{signed(pair.rho)}</dd></div>
            <div><dt>FDR-adjusted p</dt><dd>{pair.q.toPrecision(3)}</dd></div></dl>
          <p>{pair.rho === 0 ? 'No average rank association was seen.' : <>On average, higher pathway scores were associated with {pair.rho < 0 ? 'lower' : 'higher'} predicted ln(IC₅₀), indicating {pair.rho < 0 ? 'greater' : 'lower'} predicted sensitivity to {drug}.</>}</p>
          <p className="ps-note">The exploratory 5% threshold was {pair.q < .05 ? 'met' : 'not met'} for this pair.</p>
        </div>
        <div className="tr-studies"><h3>Correlation by study</h3>
          <p className="ps-note">Each study can be opened below to inspect its tumors.</p>
          <div className="tr-bars">{studies.map((gse, index) => {
            const rho = pair.byStudy[index];
            return <button type="button" key={gse} className="tr-bar-row" onClick={() => openStudy(gse)}
              aria-label={`Explore ${gse}, ${counts.get(gse)} tumors, correlation ${signed(rho)}`}>
              <span>{gse}</span><span className="tr-bar-track" aria-hidden="true"><i style={{left: (50 + 50 * Math.min(0, rho)) + '%', width: (50 * Math.abs(rho)) + '%'}} data-negative={rho < 0}/></span>
              <span>{signed(rho)}</span>
            </button>;
          })}</div>
        </div>
      </div>
      <details className="tr-details"><summary>All {pathways.length} pathway associations for {drug}</summary>
        <p>Pathways are ordered by the strength of the mean correlation in either direction.</p>
        <div className="tr-scroll" role="region" aria-label="Pathway association table" tabIndex={0}><table className="ps-table">
          <thead><tr><th>Hallmark pathway</th><th>Mean ρ</th><th>FDR-adjusted p</th></tr></thead>
          <tbody>{ranked.map(p => <tr key={p}><th scope="row">{pathwayName(p)}</th><td>{signed(associations[drug][p].rho)}</td><td>{associations[drug][p].q.toPrecision(3)}</td></tr>)}</tbody>
        </table></div>
      </details>
    </div></section>

    <section className="ps-section ps-explorer" tabIndex={-1} ref={sampleSection} aria-labelledby="tr-tumors"><div className="ps-inner">
      <h2 id="tr-tumors">How were individual tumors scored?</h2>
      <p className="ps-lead">Each point represents one tumor. Its {pathwayName(pathway)} score is shown against its predicted response to {drug}. A sample can be selected in the plot or by its GSM accession.</p>
      <div className="tr-controls">
        <label className="ps-select">GEO study<select value={study} onChange={e => setStudy(e.target.value)}><option value="">All {studies.length} studies</option>{studies.map(s => <option key={s} value={s}>{s} · {counts.get(s)} tumors</option>)}</select></label>
        <label className="ps-select">Tumor sample<select value={current.gsm} onChange={e => setGsm(e.target.value)}>{shown.map(s => <option key={s.gsm}>{s.gsm}</option>)}</select></label>
      </div>
      <div className="ps-analysis-grid"><figure className="ps-chart-sheet">
        <figcaption>{number.format(shown.length)} tumors · {study || 'All studies'}</figcaption>
        <PredictionScatter key={[drug,pathway,study].join('/')} title="Tumor pathway scores and predicted drug responses"
          xLabel="Hallmark ssGSEA score" yLabel="Predicted ln(IC₅₀)" points={points} selected={current.gsm}
          xLimits={extent(points.map(p => p.x))} yLimits={extent(points.map(p => p.y))} onSelect={setGsm}/>
      </figure><aside className="ps-readout">
        <h3>{current.gsm}</h3><a href={'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=' + current.gse} target="_blank" rel="noreferrer">{current.gse} on GEO <ArrowUpRight size={14}/></a>
        <dl className="tr-sample-stats"><div><dt>{drug} · predicted ln(IC₅₀)</dt><dd>{current.predictions[drugIndex].toFixed(4)}</dd></div>
          <div><dt>{pathwayName(pathway)} · ssGSEA</dt><dd>{current.scores[pathwayIndex].toFixed(4)}</dd></div></dl>
      </aside></div>
      <details className="tr-details"><summary>All {drugs.length} drug predictions for {current.gsm}</summary>
        <div className="tr-scroll" role="region" aria-label="Sample prediction table" tabIndex={0}><table className="ps-table"><thead><tr><th>Drug</th><th>Predicted ln(IC₅₀)</th></tr></thead>
          <tbody>{drugs.map((d,i) => <tr key={d}><th scope="row">{d}</th><td>{current.predictions[i].toFixed(4)}</td></tr>)}</tbody>
        </table></div>
      </details>
    </div></section>
    <section className="ps-section"><div className="ps-inner tr-method">
      <h2>How should the results be read?</h2>
      <div><p>Hallmark scores were calculated by ssGSEA before Celligner alignment. Drug responses were predicted after alignment. Both were derived from the same tumor RNA, so shared expression patterns may be reflected in many drug associations.</p>
        <p>Spearman rank correlations were averaged over the {studies.length} studies. Study-level sign-flip p-values were adjusted across all {number.format(drugs.length * pathways.length)} pairs using the Benjamini–Hochberg method. Measured responses would be needed to establish whether the predicted sensitivities are seen in patients.</p></div>
    </div></section>
  </article>;
}

export default function TumorResults() {
  const [attempt, setAttempt] = useState(0);
  const result = useResource<Snapshot>(snapshotUrl, 'The tumor results could not be loaded.', attempt);
  if (result.status === 'error') return <Status kind="error" title="Tumor results could not be loaded"><button onClick={() => setAttempt(a => a + 1)}>Try again</button></Status>;
  if (result.status !== 'ready') return <Status kind="loading" title="Loading tumor results"/>;
  return <Explorer data={result.data}/>;
}
