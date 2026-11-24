import type {MouseEvent} from 'react';
import {Dna} from 'lucide-react';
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
  function activate(event: MouseEvent<HTMLAnchorElement>, workspace: Workspace) {
    if (event.defaultPrevented || event.button !== 0 || event.ctrlKey || event.metaKey || event.altKey || event.shiftKey) return;
    event.preventDefault();
    onNavigate(workspace);
  }

  return <header className="topbar">
    <a className="workspace-brand" href={workspaceHref('')} onClick={event => activate(event, 'collection')}
      aria-label="CRC Study Atlas, open Study collection">
      <span className="workspace-brandmark"><Dna size="1.25em" aria-hidden="true"/></span>
      <strong>CRC Study Atlas</strong>
    </a>
    <nav className="workspace-nav" aria-label="Workspaces">
      {workspaces.map(workspace => <a key={workspace.id} className="workspace-link"
        href={workspaceHref(workspace.hash)} aria-label={workspace.title}
        aria-current={active === workspace.id ? 'page' : undefined}
        onClick={event => activate(event, workspace.id)}>
        <span className="workspace-link-wide">{workspace.title}</span>
        <span className="workspace-link-short" aria-hidden="true">{workspace.shortTitle}</span>
      </a>)}
    </nav>
  </header>;
}
