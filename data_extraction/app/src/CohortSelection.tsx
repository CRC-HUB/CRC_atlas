import { useEffect, useRef, type ReactNode } from 'react';
import { ArrowLeft, ChevronDown } from 'lucide-react';
import { originNames, type CohortAudit, type CohortAuditModel, type CohortSummary } from './cellLineTypes';
import { PageHeader, Status } from './ui';
import { useResource } from './useResource';
import { cellLinesHash } from './WorkspaceNavigation';
import modelMetadataArtwork from './assets/cohort-model-metadata.webp';
import geneExpressionArtwork from './assets/cohort-gene-expression.webp';
import drugResponseArtwork from './assets/cohort-drug-response.webp';
import './CohortSelection.css';

interface Exclusion {
  title: string;
  description: string;
  models: CohortAuditModel[];
  showViability?: boolean;
}

function ExclusionBranch({ title, description, models, showViability }: Exclusion) {
  if (!models.length) return null;
  return <details className="cohort-exclusion">
    <summary>
      <span>
        <span className="cohort-exclusion-count">{models.length} excluded</span>
        <strong>{title}</strong>
        <span className="cohort-exclusion-description">{description}</span>
      </span>
      <ChevronDown size={18} aria-hidden="true" />
    </summary>
    <ul className="cohort-excluded-models">
      {models.map(model => <li key={model.depmap_model_id}>
        <div className="cohort-model-name"><b>{model.model_name}</b> <span>{model.depmap_model_id}</span></div>
        {model.ic50_screens.length > 0 && <p>IC₅₀ available in {model.ic50_screens.join(', ')}</p>}
        {showViability && model.prism_primary_values > 0 &&
          <p>{model.prism_primary_values.toLocaleString()} PRISM 24Q2 primary-screen viability values</p>}
        {model.source && <p><a href={model.source} target="_blank" rel="noreferrer">Cellosaurus record</a></p>}
      </li>)}
    </ul>
  </details>;
}

function CohortBreakdown({ summary }: { summary: CohortSummary }) {
  return <div className="cohort-breakdown">
    {([
      ['Sample origin', summary.origins],
      ['RNA-seq source', summary.rna_sources],
      ['IC₅₀ screen used in the app', summary.screens],
    ] as const).map(([title, rows]) => <div className="cohort-breakdown-group" key={title}>
      <h3>{title}</h3>
      <dl>{rows.map(row => <div key={row.label}>
        <dt>{rows === summary.origins ? (originNames[row.label] ?? row.label) : row.label}</dt><dd>{row.models.toLocaleString()}</dd>
      </div>)}</dl>
      {rows === summary.rna_sources && <p>{summary.genes.toLocaleString()} gene rows on the log₂(TPM + 1) scale</p>}
    </div>)}
  </div>;
}

interface CohortFrameProps {
  title: string;
  description: ReactNode;
  counts: readonly (readonly [label: string, count: number])[];
  artwork?: string;
  children?: ReactNode;
}

function CohortFrame({ title, description, counts, artwork, children }: CohortFrameProps) {
  return <li className="cohort-frame">
    <div className="cohort-frame-overview">
      <div className="cohort-frame-copy">
        <h2>{title}</h2>
        <div className="cohort-frame-description">{description}</div>
        <dl className="cohort-frame-counts">
          {counts.map(([label, count]) => <div key={label}>
            <dt>{label}</dt>
            <dd>{count.toLocaleString()}</dd>
          </div>)}
        </dl>
      </div>
      {artwork && <img className="cohort-frame-art" src={artwork} alt="" width={560} height={560} decoding="async" />}
    </div>
    {children}
  </li>;
}

function SelectionDetails({ audit }: { audit: CohortAudit }) {
  const { summary, included, excluded } = audit;
  const withIC50 = included.length + excluded.identity.length;
  const withoutIC50 = [...excluded.no_response, ...excluded.no_ic50];
  const withRNA = withIC50 + withoutIC50.length;
  const candidates = withRNA + excluded.no_rna.length;

  return <ol className="cohort-frames" role="list" aria-label="Cohort selection stages">
    <CohortFrame title="Broad DepMap Model.csv" artwork={modelMetadataArtwork}
      counts={[
        ['Models in the catalog', audit.catalog_models],
        ['Colorectal adenocarcinoma cell lines', candidates],
      ]}
      description={<>
        <p>Rows with <code>ModelType = Cell Line</code> and <code>OncotreePrimaryDisease = Colorectal Adenocarcinoma</code> were retained
          from <a href="https://doi.org/10.25452/figshare.plus.27993248.v1" target="_blank" rel="noreferrer">Broad DepMap 24Q4</a>.</p>
        {audit.colorectal_organoids > 0 && <p>{audit.colorectal_organoids === 1
          ? 'One colorectal adenocarcinoma organoid was' : `${audit.colorectal_organoids} colorectal adenocarcinoma organoids were`} excluded by the cell-line filter.</p>}
      </>} />
    <CohortFrame title="RNA expression" artwork={geneExpressionArtwork}
      counts={[[ 'Cell lines with RNA-seq', withRNA ]]}
      description={<p>RNA-seq coverage was checked by model ID for the {candidates} candidate cell lines in Broad DepMap 24Q4 and the merged Sanger/Broad release.</p>}>
      <ExclusionBranch title="No RNA-seq match" description="No expression profile was found in either source." models={excluded.no_rna} />
    </CohortFrame>
    <CohortFrame title="Drug response" artwork={drugResponseArtwork}
      counts={[[ 'With a numeric IC₅₀', withIC50 ]]}
      description={<p>Drug-response data were matched by model ID to the {withRNA} cell lines with RNA-seq. At least one numeric IC₅₀ from GDSC2, CCLE, PRISM secondary, or CTRPv2 was required.</p>}>
      <ExclusionBranch title="No reported numeric IC₅₀" models={withoutIC50} showViability
        description="Drug-response measurements were either unavailable or limited to PRISM primary-screen viability." />
    </CohortFrame>
    <CohortFrame title="Final cohort" counts={[[ 'Colorectal cell lines in the atlas', included.length ]]}
      description={<p>Only cell lines with RNA-seq and at least one numeric IC₅₀ were included.</p>}>
      <CohortBreakdown summary={summary} />
      <ExclusionBranch title="HCC-56 identity review" models={excluded.identity}
        description={excluded.identity[0]?.reason ?? 'Cell-line identity review.'} />
      <details className="cohort-included-models">
        <summary><span>View all {included.length.toLocaleString()} included cell lines</span><ChevronDown size={22} aria-hidden="true" /></summary>
        <ul aria-label="Included cell lines">
          {included.map(model => <li key={model.depmap_model_id}>
            <div className="cohort-model-name"><b>{model.model_name}</b><span>{model.depmap_model_id}</span></div>
            <p>{model.ic50_screens.join(', ')}</p>
          </li>)}
        </ul>
      </details>
    </CohortFrame>
  </ol>;
}

export default function CohortSelection() {
  const audit = useResource<CohortAudit>('/api/cell-lines/cohort', 'Could not load cohort selection');
  const page = useRef<HTMLDivElement>(null);
  useEffect(() => { page.current?.focus({ preventScroll: true }); }, []);

  return <div className="cohort-selection" ref={page} tabIndex={-1} role="region" aria-label="Cohort selection">
    <a href={cellLinesHash} className="back-link cohort-selection-back"><ArrowLeft size="1em" aria-hidden="true" /> Back to cell lines</a>
    <PageHeader title="Cohort selection" className="cohort-selection-heading" />
    {audit.status === 'loading' && <Status kind="loading" title="Loading cohort selection" />}
    {audit.status === 'error' && <Status kind="error" title="Could not load cohort selection">{audit.error}</Status>}
    {audit.status === 'ready' && <SelectionDetails audit={audit.data} />}
  </div>;
}
