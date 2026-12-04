import type {MouseEvent} from 'react';

export function studyHref(accession: string) {
  return `#/study/${encodeURIComponent(accession)}`;
}

export function followLocalLink(event: MouseEvent<HTMLAnchorElement>, navigate: () => void) {
  if (event.defaultPrevented || event.button !== 0 || event.ctrlKey || event.metaKey || event.altKey || event.shiftKey) return;
  event.preventDefault();
  navigate();
}
