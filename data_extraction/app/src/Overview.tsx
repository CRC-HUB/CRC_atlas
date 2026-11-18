import {useMemo} from 'react';
import {Database, Dna, FlaskConical} from 'lucide-react';
import {overviewStats} from './overviewData';
import {speciesForStudy} from './normalize';
import {MetricCard, PageHeader, Status} from './ui';
import type {Study} from './types';
import './Overview.css';

const colors = ['var(--chart-1)', 'var(--chart-2)', 'var(--chart-3)', 'var(--chart-4)',
  'var(--chart-5)', 'var(--chart-6)', 'var(--chart-7)'];

function Donut({items, total, label}: {items: {label: string; count: number}[]; total: number; label: string}) {
  let offset = 0;
  return <div className="overview-chart" role="img" aria-label={`${label}: ${items.map(item => `${item.label} ${item.count}`).join(', ')}`}>
    <svg viewBox="0 0 120 120" aria-hidden="true"><circle cx="60" cy="60" r="48" fill="none" stroke="var(--surface-alt)" strokeWidth="15"/>
      {items.map((item, index) => {
        const start = offset;
        const fraction = item.count / total * 100;
        offset += fraction;
        return <circle key={item.label} cx="60" cy="60" r="48" fill="none" stroke={colors[index % colors.length]} strokeWidth="15"
          pathLength="100" strokeDasharray={`${fraction} ${100 - fraction}`} strokeDashoffset={-start} transform="rotate(-90 60 60)"/>;
      })}
    </svg>
    <div className="overview-center"><b>{total.toLocaleString()}</b><span>studies</span></div>
  </div>;
}

export default function Overview({studies, error, loading}: {studies: Study[]; error?: string; loading: boolean}) {
  const charts = useMemo(() => overviewStats(studies), [studies]);
  const samples = studies.reduce((sum, study) => sum + (Number(study.sample_count) || 0), 0);
  const human = studies.filter(study => speciesForStudy(study).includes('Homo sapiens')).length;

  return <div className="metadata-overview">
    <PageHeader className="workspace-heading" title="Metadata overview"
      description="See how studies in the GEO collection are distributed by species, experiment type, and sample count."/>
    {error ? <Status kind="error" title="Unable to load the collection">{error}</Status>
      : loading ? <Status kind="loading" title="Loading collection overview"/>
      : !studies.length ? <Status kind="empty" title="No studies available"/>
      : <>
        <div className="metrics">
          <MetricCard label="Total studies" value={studies.length} icon={Database} note="In the saved collection"/>
          <MetricCard label="Reported samples" value={samples} icon={FlaskConical} tone="indigo" note="Across all studies"/>
          <MetricCard label="Human studies" value={human} icon={Dna} tone="amber" note="Includes mixed-species studies"/>
        </div>
        <div className={`overview-grid${charts.length === 4 ? ' overview-grid--four' : ''}`}>{charts.map(chart =>
          <section className="overview-card" key={chart.key} aria-labelledby={`overview-${chart.key}`}>
            <div className="overview-card-heading"><h2 id={`overview-${chart.key}`}>{chart.title}</h2><p>{chart.subtitle}</p></div>
            <div className="overview-card-body">
              <Donut items={chart.items} total={studies.length} label={chart.title}/>
              <ul className="overview-legend">{chart.items.map((item, index) =>
                <li key={item.label}><i style={{background: colors[index % colors.length]}}/>
                  <span>{item.label}</span><b>{item.count.toLocaleString()}</b>
                  <small>{(item.count / studies.length * 100).toFixed(1)}%</small>
                </li>
              )}</ul>
            </div>
          </section>
        )}</div>
        <aside className="overview-note" aria-labelledby="overview-methods"><h2 id="overview-methods">How studies are counted</h2><p>Each study appears once per chart. Studies with multiple
          species or experiment types have their own category. Small categories may be combined. The Homo sapiens category
          includes records labeled “Homo” by project convention.</p></aside>
      </>}
  </div>;
}
