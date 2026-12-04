import {lazy, StrictMode, Suspense, useEffect, useMemo, useState} from 'react';
import {createRoot} from 'react-dom/client';
import StudyCollection from './StudyCollection';
import StudyDrawer from './StudyDrawer';
import {studyHref} from './navigation';
import {PageHeader, Status} from './ui';
import type {SampleRecord, SimilarityData, Study} from './types';
import {useResource} from './useResource';
import WorkspaceNavigation, {cohortSelectionHash, drugResponsePredictionHash, tumorResultsHash, workspaceHref, workspaces} from './WorkspaceNavigation';
import type {Workspace} from './WorkspaceNavigation';
import './style.css';

const SimilarityMap = lazy(() => import('./SimilarityMap'));
const StudyPage = lazy(() => import('./StudyPage'));
const Overview = lazy(() => import('./Overview'));
const CellLines = lazy(() => import('./CellLines'));
const CohortSelection = lazy(() => import('./CohortSelection'));
const DrugResponsePrediction = lazy(() => import('./DrugResponsePrediction'));
const TumorResults = lazy(() => import('./TumorResults'));

const noStudies: Study[] = [];
const noSamples: SampleRecord[] = [];

function studyFromLocation() {
  return window.location.hash.match(/^#\/study\/(GSE\d+)$/i)?.[1].toUpperCase() ?? null;
}

function App() {
  const [workspaceHash, setWorkspaceHash] = useState(() => window.location.hash);
  const showCohortSelection = workspaceHash === cohortSelectionHash;
  const showDrugResponsePrediction = workspaceHash === drugResponsePredictionHash;
  const showTumorResults = workspaceHash === tumorResultsHash;
  const isCellLinesSubpage = showCohortSelection || showDrugResponsePrediction || showTumorResults;
  const view = isCellLinesSubpage ? 'cell-lines' : workspaces.find(workspace => workspace.hash === workspaceHash)?.id ?? 'collection';
  const [drawerStudy, setDrawerStudy] = useState<Study | null>(null);
  const [profileGse, setProfileGse] = useState(studyFromLocation);
  const [tableSearch, setTableSearch] = useState('');
  const [sampleVersion, setSampleVersion] = useState(0);
  const catalog = useResource<Study[]>('/api/studies', 'Could not load the study collection');
  const sampleCount = useResource<{unique_samples: number}>('/api/samples/count', 'Could not load the unique sample count');
  const uniqueSampleCount = sampleCount.status === 'ready' ? sampleCount.data.unique_samples
    : sampleCount.status === 'error' ? '—' : '…';
  const studies = catalog.status === 'ready' ? catalog.data : noStudies;
  const catalogError = catalog.status === 'error' ? catalog.error : undefined;
  const catalogLoading = catalog.status === 'loading';
  const byAccession = useMemo(() => new Map(studies.map(study => [study.gse.toUpperCase(), study])), [studies]);
  const profile = profileGse ? byAccession.get(profileGse) : undefined;
  const selected = profile ?? drawerStudy;
  const sampleResource = useResource<{samples: SampleRecord[]}>(
    selected ? `/api/studies/${encodeURIComponent(selected.gse)}/samples` : null,
    'Could not load sample metadata',
    sampleVersion,
  );
  const graphResource = useResource<SimilarityData>(selected ? '/api/similarity' : null, 'Could not load related studies');
  const samples = sampleResource.status === 'ready' ? sampleResource.data.samples : noSamples;
  const sampleError = sampleResource.status === 'error' ? sampleResource.error : '';
  const graph = graphResource.status === 'ready' ? graphResource.data : null;
  const graphError = graphResource.status === 'error' ? graphResource.error : '';

  useEffect(() => {
    function restore() {
      const accession = studyFromLocation();
      setProfileGse(accession);
      if (!accession) setWorkspaceHash(window.location.hash);
      setDrawerStudy(null);
      setTableSearch('');
    }
    window.addEventListener('popstate', restore);
    window.addEventListener('hashchange', restore);
    return () => {
      window.removeEventListener('popstate', restore);
      window.removeEventListener('hashchange', restore);
    };
  }, []);

  useEffect(() => {
    if (view === 'cell-lines') window.scrollTo(0, 0);
  }, [view, workspaceHash]);

  function refresh() {
    setTableSearch('');
    setSampleVersion(version => version + 1);
  }

  function openDrawer(study: Study) {
    setDrawerStudy(study);
    refresh();
  }

  function openProfile(study: Study) {
    window.history.pushState({studyPage: true}, '', studyHref(study.gse));
    setProfileGse(study.gse.toUpperCase());
    setDrawerStudy(null);
    if (selected?.gse !== study.gse) refresh();
    window.scrollTo(0, 0);
  }

  function backFromStudy() {
    if (window.history.state?.studyPage) {
      window.history.back();
    } else {
      window.history.replaceState(null, '', window.location.pathname + window.location.search);
      setProfileGse(null);
    }
  }

  function navigate(next: Workspace) {
    const hash = workspaces.find(workspace => workspace.id === next)?.hash ?? '';
    if (hash !== window.location.hash) window.history.pushState(null, '', workspaceHref(hash));
    setWorkspaceHash(hash);
    window.scrollTo(0, 0);
  }

  const hideWorkspace = Boolean(profile || (profileGse && catalogLoading));
  const routeLoading = <Status kind="loading" title="Loading workspace"/>;
  const dataProps = {
    samples, loading: sampleResource.status === 'loading', error: sampleError,
    tableSearch, setTableSearch, onRefresh: refresh, studies, graph, graphError,
  };

  return <>
    <div className="main" hidden={hideWorkspace}>
      <a className="skip-link" href="#workspace" onClick={event => {
        event.preventDefault();
        document.getElementById('workspace')?.focus();
      }}>Skip to content</a>
      {!hideWorkspace && <WorkspaceNavigation active={view} onNavigate={navigate}/>}
      <main className={view === 'collection' ? 'content collection-workspace' : 'content'} id="workspace" tabIndex={-1}>
        <div hidden={view !== 'collection'}>
          <StudyCollection studies={studies} uniqueSampleCount={uniqueSampleCount}
            loading={catalogLoading} error={catalogError} onOpenStudy={openDrawer}/>
        </div>
        {!hideWorkspace && <Suspense fallback={routeLoading}>
          {view === 'map' && <>
            <PageHeader title="Similarity map" className="workspace-heading"
              description="Explore connections between studies based on the language in their GEO records."/>
            {catalogError ? <Status kind="error" title="Unable to load the study collection">{catalogError}</Status>
              : catalogLoading ? <Status kind="loading" title="Loading the study collection"/>
              : <SimilarityMap studies={studies} onOpenStudy={openDrawer}/>}
          </>}
          {view === 'overview' && <Overview studies={studies} uniqueSampleCount={uniqueSampleCount}
            error={catalogError} loading={catalogLoading}/>}
          {view === 'cell-lines' && !isCellLinesSubpage && <CellLines/>}
          {showCohortSelection && <CohortSelection/>}
          {showDrugResponsePrediction && <DrugResponsePrediction/>}
          {showTumorResults && <TumorResults/>}
        </Suspense>}
        <footer>{showTumorResults ? 'Colorectal tumor prediction results' : view === 'cell-lines' ? 'Curated cell-line snapshot' : 'Study records from NCBI GEO'}</footer>
      </main>
    </div>
    {hideWorkspace && <Suspense fallback={routeLoading}>
      {profile ? <StudyPage study={profile} {...dataProps} onBack={backFromStudy} onOpenStudy={openProfile}/> : routeLoading}
    </Suspense>}
    {!hideWorkspace && drawerStudy && <StudyDrawer study={drawerStudy} {...dataProps}
      onClose={() => setDrawerStudy(null)} onShowProfile={() => openProfile(drawerStudy)} onOpenStudy={openDrawer}/>}
  </>;
}

const root = document.getElementById('root');
if (!root) throw new Error('Atlas root element is missing');
createRoot(root).render(<StrictMode><App/></StrictMode>);
