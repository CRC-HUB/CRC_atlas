import {useEffect, useId, useRef, useState} from 'react';
import {ArrowDown, ArrowLeft, ArrowRight, ArrowUpRight} from 'lucide-react';
import {predictionBenchmark} from './predictionBenchmarkData';
import type {DrugBenchmark} from './predictionBenchmarkTypes';
import PredictionScatter, {extent, type PlotPoint} from './PredictionScatter';
import {cellLinesHash, tumorResultsHash} from './WorkspaceNavigation';
import coordinates from './assets/prediction-alignment.json';
import originalFigure from './assets/celligner-pca-before-after.png';
import './DrugResponsePrediction.css';

const {alignment, cellLines, components, drugs, folds, summary} = predictionBenchmark;
const sortedDrugs = [...drugs].sort((a, b) => a.name.localeCompare(b.name));
const sortedLines = [...cellLines].sort((a, b) => a.name.localeCompare(b.name));
const byId = new Map(drugs.map(drug => [drug.id, drug]));
const fmt = (value: number) => value.toFixed(4);
const neuralLower = drugs.filter(d => d.neuralNetRmse < d.ridgeRmse).length;
const ridgeLower = drugs.filter(d => d.ridgeRmse < d.neuralNetRmse).length;
const chapters = [
  {id: 'alignment', label: 'Alignment'},
  {id: 'comparison', label: 'Model comparison'},
  {id: 'explorer', label: 'Cell-line explorer'},
] as const;
type Chapter = typeof chapters[number]['id'];
type Stage = 'Before' | 'After';

function jump(id: Chapter) {
  const target = document.getElementById('ps-' + id);
  if (!target) return;
  target.focus({preventScroll: true});
  target.scrollIntoView({behavior: window.matchMedia('(prefers-reduced-motion: reduce)').matches ? 'instant' : 'smooth'});
}

function ChapterNav() {
  const [current, setCurrent] = useState<Chapter>('alignment');
  const nav = useRef<HTMLElement>(null);
  useEffect(() => {
    let frame = 0;
    function update() {
      frame = 0;
      const navBottom = nav.current?.getBoundingClientRect().bottom ?? 0;
      let active: Chapter = 'alignment';
      for (const chapter of chapters) {
        const top = document.getElementById('ps-' + chapter.id)?.getBoundingClientRect().top;
        if (top !== undefined && top <= navBottom + 64) active = chapter.id;
      }
      if (Math.ceil(window.scrollY + window.innerHeight) >= document.documentElement.scrollHeight - 2) active = 'explorer';
      setCurrent(active);
    }
    function schedule() { if (!frame) frame = requestAnimationFrame(update); }
    update();
    window.addEventListener('scroll', schedule, {passive: true});
    window.addEventListener('resize', schedule);
    return () => {
      cancelAnimationFrame(frame);
      window.removeEventListener('scroll', schedule);
      window.removeEventListener('resize', schedule);
    };
  }, []);
  return <nav className="ps-nav" aria-label="Prediction sections" ref={nav}>
    <div className="ps-inner">{chapters.map(({id, label}) => <button type="button" key={id}
      onClick={() => jump(id)} aria-current={current === id ? 'location' : undefined}>{label}</button>)}</div>
  </nav>;
}

function Hero() {
  return <header className="ps-hero"><div className="ps-inner">
    <a href={cellLinesHash} className="ps-back"><ArrowLeft size={16}/> Back to cell lines</a>
    <div className="ps-hero-grid"><div>
      <h1>Drug response prediction</h1>
      <p className="ps-question">Can a neural network predict drug response more accurately than ridge regression?</p>
      <p className="ps-answer">Across {drugs.length} drugs, their average errors were nearly identical. Which model came closer depended on the drug.</p>
      <div className="ps-actions">
        <button type="button" className="ps-action" onClick={() => jump('comparison')}>Explore the {drugs.length} drugs <ArrowDown size={16}/></button>
        <a className="ps-action ps-action-secondary" href={tumorResultsHash}>Explore 1,000 tumors <ArrowRight size={16}/></a>
      </div>
    </div><div className="ps-scoreboard">
      <h2>Mean RMSE across {drugs.length} drugs</h2>
      <dl className="ps-scores">
        <div><dt>Neural network</dt><dd>{fmt(summary.neuralNet.meanRmse)}</dd></div>
        <div><dt>Ridge</dt><dd>{fmt(summary.ridge.meanRmse)}</dd></div>
      </dl>
      <dl className="ps-cohorts">
        <div>
          <dt>{cellLines.length} GDSC2 cell lines</dt>
          <dd>Model training and {folds}-fold cross-validation</dd>
        </div>
        <div>
          <dt>{alignment.tumorCount.toLocaleString()} colorectal tumor samples</dt>
          <dd>RNA alignment with {alignment.cellLineCount} cell lines</dd>
        </div>
      </dl>
    </div></div>
  </div></header>;
}

function alignmentPoints(stage: Stage): PlotPoint[] {
  return coordinates.samples.map(sample => {
    const x = stage === 'Before' ? sample.beforeX : sample.afterX;
    const y = stage === 'Before' ? sample.beforeY : sample.afterY;
    return {id: sample.id, label: sample.lineName ?? sample.id, series: sample.lineName ? 'line' : 'tumor', x, y,
      details: [['Sample', sample.lineName ? 'Cell line' : 'Colorectal tumor'], ['Projection', stage + ' Celligner'],
        ['PC1', x.toFixed(2)], ['PC2', y.toFixed(2)]]};
  });
}
const pca = {Before: alignmentPoints('Before'), After: alignmentPoints('After')};
const projected = [...pca.Before, ...pca.After];
const pcaX = extent(projected.map(p => p.x));
const pcaY = extent(projected.map(p => p.y));
const stages: Stage[] = ['Before', 'After'];

function Legend({entries}: {entries: [PlotPoint['series'], string][]}) {
  return <ul className="ps-legend">{entries.map(([series, label]) =>
    <li key={series}><i aria-hidden="true" className={'ps-symbol ps-' + series}/>{label}</li>)}</ul>;
}

function Alignment() {
  const [stage, setStage] = useState<Stage>('Before');
  return <section id="ps-alignment" className="ps-section ps-paper" tabIndex={-1} aria-labelledby="ps-alignment-title">
    <div className="ps-inner">
      <h2 id="ps-alignment-title">Why align tumors and cell lines?</h2>
      <p className="ps-lead">
        RNA from patient tumors captures signals from cancer cells and from surrounding cells, including immune and stromal cells.
        That mix contributes to differences between tumor samples and lab-grown cell lines.
        Celligner was used to reduce these systematic differences so tumor RNA profiles could be compared more directly with the cell-line profiles used to train the drug-response models.
      </p>
      <Legend entries={[['tumor', 'Patient tumors'], ['line', 'Cell lines']]}/>
      <div className="ps-stage-switch" role="group" aria-label="Alignment view">{stages.map(s =>
        <button key={s} type="button" aria-pressed={s === stage} onClick={() => setStage(s)}>{s}</button>)}</div>
      <div className="ps-pca-grid">{stages.map(s => <figure key={s} className="ps-pca" data-current={s === stage}>
        <figcaption>{s} Celligner</figcaption>
        <PredictionScatter title={s + ' Celligner expression PCA'} points={pca[s]} xLimits={pcaX} yLimits={pcaY}
          xLabel={`PC1 (${coordinates.variance[0].toFixed(1)}%)`} yLabel={`PC2 (${coordinates.variance[1].toFixed(1)}%)`}/>
      </figure>)}</div>
      <div className="ps-figure-foot">
        <div>
          <p>After alignment, the tumor profiles sit closer to the cell-line profiles in this PCA view.</p>
          <p>Hover to identify a sample, or click or tap to pin its details.</p>
        </div>
        <a href={originalFigure} target="_blank" rel="noreferrer">Original figure <ArrowUpRight size={15}/></a>
      </div>
      <section className="ps-pca-explanation" aria-labelledby="ps-pca-explanation-title">
        <h3 id="ps-pca-explanation-title">Two uses of PCA</h3>
        <dl>
          <div>
            <dt>Before-and-after plots</dt>
            <dd>Two PCA axes were fitted to the original RNA profiles of {alignment.tumorCount.toLocaleString()} tumors and {alignment.cellLineCount} cell lines. The same samples were projected onto those axes before and after Celligner.</dd>
          </div>
          <div>
            <dt>Final neural network</dt>
            <dd>A separate PCA with {components} components was fitted to the Celligner-aligned RNA profiles of all {cellLines.length} GDSC2 cell lines. The resulting {components} scores per cell line were used as inputs to the final network.</dd>
          </div>
        </dl>
        <p><strong>{folds}-fold cross-validation.</strong> In each fold, the network PCA was fitted only to the training cell lines. Held-out cell lines were projected onto the {components} components fitted in that fold.</p>
      </section>
      <details className="ps-method"><summary>How alignment was done</summary>
        <p>The tumor and cell-line counts were normalized to TMM log-CPM. Alignment was performed across {alignment.geneCount.toLocaleString()} shared protein-coding genes. Four contrastive components were removed, and tumor profiles were adjusted toward the cell-line reference using mutual nearest neighbors.</p>
      </details>
    </div>
  </section>;
}

const lowerError = (d: DrugBenchmark) => d.neuralNetRmse === d.ridgeRmse ? 'Equal RMSE'
  : (d.neuralNetRmse < d.ridgeRmse ? 'Neural network' : 'Ridge') + ' had lower error';
const drugPoints: PlotPoint[] = sortedDrugs.map(d => ({
  id: d.id, label: d.name, x: d.ridgeRmse, y: d.neuralNetRmse, series: 'drug',
  details: [['Neural network RMSE', fmt(d.neuralNetRmse)], ['Ridge RMSE', fmt(d.ridgeRmse)]], note: lowerError(d),
}));
const errorLimits: [number, number] = [0, Math.ceil(Math.max(...drugPoints.flatMap(p => [p.x, p.y])) * 2) / 2];

function DrugSelect({drug, onDrug, label}: {drug: DrugBenchmark; onDrug: (id: string) => void; label: string}) {
  const id = useId();
  return <div className="ps-select"><label htmlFor={id}>{label}</label><select id={id} value={drug.id} onChange={e => onDrug(e.target.value)}>
    {sortedDrugs.map(d => <option key={d.id} value={d.id}>{d.name}</option>)}</select></div>;
}

function Overall() {
  const {neuralNet, ridge} = summary;
  return <div className="ps-overall"><div>
    <h3>Overall five-fold performance</h3>
    <p>Each drug’s error pools one held-out prediction per cell line across all five folds. The table averages those drug errors on the ln(IC₅₀) scale, including estimates outside the tested dose range.</p>
  </div><table className="ps-table">
    <caption className="sr-only">Overall held-out GDSC2 performance</caption>
    <thead><tr><th>Metric</th><th>Neural network</th><th>Ridge</th></tr></thead><tbody>
      <tr><th scope="row">Mean drug RMSE</th><td>{fmt(neuralNet.meanRmse)}</td><td>{fmt(ridge.meanRmse)}</td></tr>
      <tr><th scope="row">Mean absolute error</th><td>{fmt(neuralNet.meanMae)}</td><td>{fmt(ridge.meanMae)}</td></tr>
      <tr><th scope="row">Mean within-line drug rank correlation (ρ)</th><td>{fmt(neuralNet.meanSpearman)}</td><td>{fmt(ridge.meanSpearman)}</td></tr>
      <tr><th scope="row">Correct lowest-IC₅₀ drug</th><td>{neuralNet.topDrugCorrect} / {cellLines.length}</td><td>{ridge.topDrugCorrect} / {cellLines.length}</td></tr>
    </tbody></table></div>;
}

type DrugChoice = {drug: DrugBenchmark; onDrug: (id: string) => void};
function Comparison({drug, onDrug}: DrugChoice) {
  return <section id="ps-comparison" className="ps-section ps-comparison" tabIndex={-1} aria-labelledby="ps-comparison-title"><div className="ps-inner">
    <h2 id="ps-comparison-title">Where did the models differ?</h2>
    <p className="ps-lead">The neural network had lower error for <strong>{neuralLower} drugs</strong>. Ridge had lower error for <strong>{ridgeLower}</strong>. Each dot compares one drug across the same {cellLines.length} held-out cell lines.</p>
    <div className="ps-analysis-grid"><div className="ps-chart-sheet">
      <PredictionScatter title="Neural network and ridge RMSE by drug" points={drugPoints} xLimits={errorLimits} yLimits={errorLimits}
        xLabel="Ridge RMSE" yLabel="Neural network RMSE" diagonal="error" selected={drug.id} showLabel onSelect={onDrug}/>
    </div><aside className="ps-readout">
      <DrugSelect drug={drug} onDrug={onDrug} label="Comparison drug"/>
      <div aria-live="polite"><h3>{drug.name}</h3><p>{lowerError(drug)}.</p>
        <table className="ps-table"><caption className="sr-only">{drug.name} held-out prediction errors</caption>
          <thead><tr><th>Model</th><th>RMSE</th><th>MAE</th></tr></thead><tbody>
            <tr><th scope="row">Neural network</th><td>{fmt(drug.neuralNetRmse)}</td><td>{fmt(drug.neuralNetMae)}</td></tr>
            <tr><th scope="row">Ridge</th><td>{fmt(drug.ridgeRmse)}</td><td>{fmt(drug.ridgeMae)}</td></tr>
          </tbody></table>
        <p className="ps-note">{drug.inRangeCount} of {drug.sampleCount} fitted IC₅₀ values fell within the concentrations GDSC2 tested.</p>
      </div>
      <button className="ps-text-action" type="button" onClick={() => jump('explorer')}>Explore {drug.name} in a cell line <ArrowRight size={16}/></button>
    </aside></div><Overall/>
  </div></section>;
}

function Explorer({drug, onDrug}: DrugChoice) {
  const [lineId, setLineId] = useState('ACH-000971');
  const line = cellLines.find(l => l.id === lineId)!;
  const response = line.responses.find(r => r.drugId === drug.id)!;
  const points: PlotPoint[] = line.responses.flatMap(r => {
    const name = byId.get(r.drugId)!.name;
    return (['neural', 'ridge'] as const).map(series => {
      const model = series === 'ridge' ? 'Ridge' : 'Neural network';
      const predicted = series === 'ridge' ? r.ridge : r.neuralNet;
      return {id: r.drugId, label: name + ' · ' + line.name, series, x: r.measured, y: predicted,
        details: [['Model', model], ['Predicted ln(IC₅₀)', fmt(predicted)], ['GDSC2 fitted ln(IC₅₀)', fmt(r.measured)]],
        note: (r.inTestedRange ? 'Within' : 'Outside') + ' the tested dose range.'};
    });
  });
  const limits = extent(points.flatMap(p => [p.x, p.y]));
  return <section id="ps-explorer" className="ps-section ps-explorer" tabIndex={-1} aria-labelledby="ps-explorer-title"><div className="ps-inner">
    <h2 id="ps-explorer-title">What happened in one cell line?</h2>
    <p className="ps-lead">Compare the two predictions with the GDSC2 fit for each drug. The closer a point is to the diagonal, the closer the prediction was to the fitted response.</p>
    <div className="ps-explorer-controls"><div className="ps-select"><label htmlFor="ps-line-select">Cell line</label><select id="ps-line-select" value={lineId} onChange={e => setLineId(e.target.value)}>
      {sortedLines.map(l => <option value={l.id} key={l.id}>{l.name} ({l.id})</option>)}</select></div>
      <DrugSelect drug={drug} onDrug={onDrug} label="Cell-line drug"/></div>
    <div className="ps-analysis-grid"><div className="ps-chart-sheet">
      <Legend entries={[['neural', 'Neural network'], ['ridge', 'Ridge']]}/>
      <PredictionScatter key={lineId} title={'Fitted and predicted responses for ' + line.name} points={points} xLimits={limits} yLimits={limits}
        xLabel="GDSC2 fitted ln(IC₅₀)" yLabel="Predicted ln(IC₅₀)" diagonal="response" selected={drug.id} onSelect={onDrug}/>
    </div><aside className="ps-readout ps-cell-detail" aria-live="polite">
      <span className="ps-fold">Held-out fold {line.fold} of {folds}</span><h3>{line.name} · {drug.name}</h3>
      <table className="ps-table"><caption className="sr-only">{drug.name} response in {line.name}</caption>
        <thead><tr><th>Response</th><th>ln(IC₅₀)</th></tr></thead><tbody>
          <tr><th scope="row">GDSC2 fit</th><td>{fmt(response.measured)}</td></tr>
          <tr><th scope="row">Neural network</th><td>{fmt(response.neuralNet)}</td></tr>
          <tr><th scope="row">Ridge</th><td>{fmt(response.ridge)}</td></tr>
        </tbody></table>
      <p className="ps-note">The fitted IC₅₀ was {response.inTestedRange ? 'within' : 'outside'} the concentration range tested.</p>
    </aside></div>
  </div></section>;
}

export default function DrugResponsePrediction() {
  const page = useRef<HTMLDivElement>(null);
  const [drugId, setDrugId] = useState('1051');
  const drug = byId.get(drugId)!;
  useEffect(() => { page.current?.focus({preventScroll: true}); }, []);
  return <div className="prediction-story" tabIndex={-1} ref={page} role="region" aria-label="Drug response prediction">
    <Hero/><ChapterNav/><Alignment/><Comparison drug={drug} onDrug={setDrugId}/><Explorer drug={drug} onDrug={setDrugId}/>
  </div>;
}
