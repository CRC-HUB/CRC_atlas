import {Dna} from 'lucide-react';
import {followLocalLink} from './navigation';
import './WorkspaceNavigation.css';

export const cellLinesHash = '#/cell-lines';
export const cohortSelectionHash = `${cellLinesHash}/cohort`;
export const drugResponsePredictionHash = `${cellLinesHash}/drug-response-prediction`;
export const tumorResultsHash = `${drugResponsePredictionHash}/tumors`;

export const workspaces = [
  {id: 'collection', hash: '', title: 'Study collection', shortTitle: 'Studies'},
  {id: 'map', hash: '#/similarity-map', title: 'Similarity map', shortTitle: 'Map'},
  {id: 'overview', hash: '#/metadata-overview', title: 'Metadata overview', shortTitle: 'Overview'},
  {id: 'cell-lines', hash: cellLinesHash, title: 'Cell lines', shortTitle: 'Cell lines'},
] as const;

export type Workspace = typeof workspaces[number]['id'];

export function workspaceHref(hash: string) {
  return hash || window.location.pathname + window.location.search;
}

export default function WorkspaceNavigation({active, onNavigate}: {
  active: Workspace;
  onNavigate: (workspace: Workspace) => void;
}) {
  return <header className="topbar">
    <a className="workspace-brand" href={workspaceHref('')} onClick={event => followLocalLink(event, () => onNavigate('collection'))}
      aria-label="CRC Study Atlas, open Study collection">
      <span className="workspace-brandmark"><Dna size="1.25em" aria-hidden="true"/></span>
      <strong>CRC Study Atlas</strong>
    </a>
    <nav className="workspace-nav" aria-label="Workspaces">
      {workspaces.map(workspace => <a key={workspace.id} className="workspace-link"
        href={workspaceHref(workspace.hash)} aria-label={workspace.title}
        aria-current={active === workspace.id ? 'page' : undefined}
        onClick={event => followLocalLink(event, () => onNavigate(workspace.id))}>
        <span className="workspace-link-wide">{workspace.title}</span>
        <span className="workspace-link-short" aria-hidden="true">{workspace.shortTitle}</span>
      </a>)}
    </nav>
  </header>;
}
