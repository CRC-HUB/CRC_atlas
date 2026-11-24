import { useEffect, useId, useState } from 'react';
import { X } from 'lucide-react';
import { Dialog } from './ui';

interface GeoFile {
  accession: string;
  level: string;
  url: string;
  filename: string;
  count_candidate: boolean;
  issue: string;
}

interface ReviewData {
  files: GeoFile[];
  matrices: GeoFile[];
  relations: string[];
  matrix_error: string;
}

type RequestState =
  | { status: 'loading' }
  | { status: 'ready'; data: ReviewData }
  | { status: 'error'; message: string };

function isGeoFile(value: unknown): value is GeoFile {
  if (!value || typeof value !== 'object') return false;
  const file = value as Record<string, unknown>;
  return typeof file.accession === 'string' && typeof file.level === 'string'
    && typeof file.url === 'string' && typeof file.filename === 'string'
    && typeof file.count_candidate === 'boolean' && typeof file.issue === 'string';
}

async function loadFiles(accession: string, signal: AbortSignal): Promise<ReviewData> {
  const response = await fetch(`/api/studies/${encodeURIComponent(accession)}/files`, { signal });
  const body: unknown = await response.json();
  const result = body && typeof body === 'object' ? body as Record<string, unknown> : {};
  if (!response.ok) throw new Error(typeof result.error === 'string' ? result.error : 'Lookup failed.');
  const { files, matrices, relations, matrix_error } = result;
  if (!Array.isArray(files) || !files.every(isGeoFile)
    || !Array.isArray(matrices) || !matrices.every(isGeoFile)
    || !Array.isArray(relations) || !relations.every((relation: unknown) => typeof relation === 'string')
    || typeof matrix_error !== 'string') {
    throw new Error('GEO returned an unexpected file list.');
  }
  return { files, matrices, relations, matrix_error };
}

function FileList({ files, emptyMessage }: { files: GeoFile[]; emptyMessage: string }) {
  if (!files.length) return <p>{emptyMessage}</p>;
  return (
    <ul className="file-list">
      {files.map(file => (
        <li key={`${file.accession}:${file.url}`}>
          <div>
            <strong>{file.filename || 'Unnamed file'}</strong>
            <small>
              {file.level} · {file.accession}
              {file.level === 'series matrix' && ' · May contain sample metadata'}
              {file.count_candidate && ' · Possible count file'}
            </small>
          </div>
          {file.issue ? <span>Unsupported link</span> : (
            <a
              href={file.url}
              target="_blank"
              rel="noreferrer"
              aria-label={`Download ${file.filename || 'file'} from ${file.accession}`}
            >Download</a>
          )}
        </li>
      ))}
    </ul>
  );
}

function StudyFiles({ accession }: { accession: string }) {
  const [request, setRequest] = useState<RequestState>({ status: 'loading' });

  useEffect(() => {
    const controller = new AbortController();
    loadFiles(accession, controller.signal).then(data => {
      if (!controller.signal.aborted) setRequest({ status: 'ready', data });
    }).catch((error: unknown) => {
      if (!controller.signal.aborted) {
        const message = error instanceof Error ? error.message : 'Couldn’t load GEO files.';
        setRequest({ status: 'error', message });
      }
    });
    return () => controller.abort();
  }, [accession]);

  return (
    <section className="file-study" aria-label={`Files for ${accession}`}>
      <h3>{accession}</h3>
      {request.status === 'loading' && <p role="status">Loading GEO files…</p>}
      {request.status === 'error' && <p role="alert">{request.message}</p>}
      {request.status === 'ready' && (
        <>
          <h4>Series matrices</h4>
          {request.data.matrix_error
            ? <p role="alert">{request.data.matrix_error}</p>
            : <FileList files={request.data.matrices} emptyMessage="No series matrix files were found." />}
          <h4>Supplementary files</h4>
          <FileList files={request.data.files} emptyMessage="No supplementary files were found in GEO metadata." />
          {request.data.relations.length > 0 && (
            <details>
              <summary>Related records</summary>
              {request.data.relations.map((relation, index) => <p key={`${index}:${relation}`}>{relation}</p>)}
            </details>
          )}
        </>
      )}
    </section>
  );
}

export default function FileReview({ accessions, onClose }: { accessions: readonly string[]; onClose: () => void }) {
  const titleId = useId();

  return (
    <Dialog className="drawer file-review file-drawer" titleId={titleId} onClose={onClose}>
      <div className="drawer-top">
        <h2 id={titleId}>Review GEO files</h2>
        <button className="close" type="button" onClick={onClose} aria-label="Close file review">
          <X aria-hidden="true" size={20} />
        </button>
      </div>
      <p>Series matrices can contain sample metadata and expression. Download the files you need from GEO.</p>
      <p>Check the contents of files marked “Possible count file” to confirm the expression units.</p>
      {accessions.map(accession => <StudyFiles accession={accession} key={accession} />)}
    </Dialog>
  );
}
