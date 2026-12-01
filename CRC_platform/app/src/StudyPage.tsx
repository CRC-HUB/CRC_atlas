import { useEffect, useMemo, useRef } from 'react';
import { ArrowLeft, ArrowUpRight, ExternalLink, FileBarChart, RefreshCw } from 'lucide-react';
import { buildCharts, type ChartData } from './chartData';
import { SampleTable } from './SampleTable';
import StudyAssayDetails from './StudyAssayDetails';
import { speciesForStudy, titleForStudy } from './normalize';
import type { SampleRecord, SimilarityData, Study } from './types';
import { Status } from './ui';

interface StudyPageProps {
  study: Study;
  samples: readonly SampleRecord[];
  loading: boolean;
  error: string;
  tableSearch: string;
  setTableSearch: (value: string) => void;
  onBack: () => void;
  onRefresh: () => void;
  onOpenStudy: (study: Study) => void;
  studies: readonly Study[];
  graph: SimilarityData | null;
  graphError: string;
}

const chartColors = [
  'var(--chart-1, #328b75)',
  'var(--chart-2, #cb8c52)',
  'var(--chart-3, #668fbb)',
  'var(--chart-4, #b077a0)',
  'var(--chart-5, #7ea45c)',
  'var(--chart-6, #ce796f)',
];

function MetadataChart({ chart, index, sampleCount }: { chart: ChartData; index: number; sampleCount: number }) {
  return (
    <article className="chart-card">
      <div className="chart-heading">
        <div>
          <h3>{chart.label}</h3>
          <span>{chart.reported} reported · {chart.missing} missing</span>
        </div>
        <div className="chart-icon"><FileBarChart aria-hidden="true" size={17} /></div>
      </div>
      <div className="chart-bars">
        {chart.entries.map((entry, entryIndex) => (
          <div className="chart-row" key={`${entryIndex}:${entry.label}`}>
            <div className="chart-row-label">
              <span title={entry.label}>{entry.label}</span>
              <b>{entry.count}</b>
            </div>
            <div className="chart-track" aria-hidden="true">
              {entry.count > 0 && <div
                className="chart-fill"
                style={{
                  width: `${entry.count / sampleCount * 100}%`,
                  background: chartColors[(index + entryIndex) % chartColors.length],
                }}
              />}
            </div>
          </div>
        ))}
      </div>
      <div className="chart-caption">
        {chart.distinct} distinct {chart.distinct === 1 ? 'value' : 'values'} · {chart.key}
      </div>
    </article>
  );
}

export default function StudyPage({
  study, samples, loading, error, tableSearch, setTableSearch, onBack, onRefresh,
  onOpenStudy, studies, graph, graphError,
}: StudyPageProps) {
  const heading = useRef<HTMLHeadingElement>(null);
  useEffect(() => {
    heading.current?.focus({ preventScroll: true });
  }, [study.gse]);

  const charts = useMemo(() => buildCharts(samples), [samples]);
  const studiesById = useMemo(() => new Map(studies.map(record => [record.gse, record])), [studies]);
  const neighbors = useMemo(() => (graph?.edges ?? [])
    .filter(edge => edge.source === study.gse || edge.target === study.gse)
    .map(edge => ({ ...edge, id: edge.source === study.gse ? edge.target : edge.source }))
    .sort((a, b) => b.similarity - a.similarity), [graph, study.gse]);

  return (
    <main className="study-page">
      <div className="study-page-inner">
        <button className="back-link" type="button" onClick={onBack}>
          <ArrowLeft aria-hidden="true" size={16} /> Back to studies
        </button>
        <header className="study-page-hero">
          <div>
            <h1 ref={heading} tabIndex={-1}>{study.gse}</h1>
            <p>{titleForStudy(study)}</p>
          </div>
          <a
            className="source-chip"
            href={`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${study.gse}`}
            target="_blank"
            rel="noreferrer"
          >
            View GEO record <ExternalLink aria-hidden="true" size={13} />
          </a>
        </header>
        <div className="profile-metrics">
          <div><span>Species</span><b>{speciesForStudy(study).join(', ') || 'Not reported'}</b></div>
          <div><span>Collected samples</span><b>{study.sample_count || '—'}</b></div>
          <div><span>Saved samples</span><b>{loading ? 'Loading…' : error ? 'Unavailable' : samples.length}</b></div>
        </div>

        <section className="profile-section" aria-labelledby="assay-heading">
          <h2 id="assay-heading">Assay classification</h2>
          <StudyAssayDetails study={study}/>
        </section>

        <section className="profile-section" aria-labelledby="sample-overview-heading">
          <div className="profile-section-head">
            <div>
              <h2 id="sample-overview-heading">Sample metadata overview</h2>
              <p>Each bar shows the share of samples in the saved study records.</p>
            </div>
            <button className="refresh" type="button" onClick={onRefresh}>
              <RefreshCw aria-hidden="true" size={15} /> Refresh
            </button>
          </div>
          {loading ? (
            <Status kind="loading" title="Loading sample metadata" />
          ) : error ? (
            <Status kind="error" title="Couldn’t load the sample table">{error}</Status>
          ) : charts.length > 0 ? (
            <div className="chart-grid">
              {charts.map((chart, index) => <MetadataChart key={chart.key} chart={chart} index={index} sampleCount={samples.length} />)}
            </div>
          ) : (
            <Status kind="empty" title="No suitable distributions">
              See the sample metadata table for the returned fields.
            </Status>
          )}
        </section>

        {!loading && !error && (
          <section className="profile-section" aria-labelledby="sample-table-heading">
            <div className="profile-section-head"><h2 id="sample-table-heading">Sample metadata table</h2></div>
            <SampleTable samples={samples} search={tableSearch} onSearch={setTableSearch} />
          </section>
        )}

        <section className="profile-section similar-section" aria-labelledby="similar-studies-heading">
          <h2 id="similar-studies-heading">Similar studies</h2>
          <p>Connections are based on shared words in study titles and descriptions of study designs.</p>
          {graphError ? (
            <Status kind="error" title="Couldn’t load similarity data">{graphError}</Status>
          ) : !graph ? (
            <Status kind="loading" title="Loading similar studies" />
          ) : neighbors.length > 0 ? (
            <div className="similar-grid">
              {neighbors.map(edge => {
                const neighbor = studiesById.get(edge.id);
                return (
                  <button
                    key={edge.id}
                    className="similar-card"
                    type="button"
                    disabled={!neighbor}
                    onClick={() => {
                      if (neighbor) onOpenStudy(neighbor);
                    }}
                  >
                    <div><b>{edge.id}</b><strong>{edge.similarity.toFixed(2)} similarity</strong></div>
                    <p>{neighbor ? titleForStudy(neighbor) : 'Study metadata unavailable'}</p>
                    <span>Shared terms · {edge.shared_terms || 'Not available'}</span>
                    <ArrowUpRight aria-hidden="true" size={16} />
                  </button>
                );
              })}
            </div>
          ) : (
            <Status kind="empty" title="No connections in the current similarity graph" />
          )}
        </section>
      </div>
    </main>
  );
}
