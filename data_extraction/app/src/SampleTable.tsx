import { useDeferredValue, useMemo } from 'react';
import { Search } from 'lucide-react';
import type { SampleRecord } from './types';
import { Status } from './ui';

interface SampleTableProps {
  samples: readonly SampleRecord[];
  search: string;
  onSearch: (value: string) => void;
}

function formatSampleValue(value: unknown): string {
  if (value == null) return '—';
  return typeof value === 'object' ? (JSON.stringify(value) ?? '—') : String(value);
}

export function SampleTable({ samples, search, onSearch }: SampleTableProps) {
  const deferredSearch = useDeferredValue(search);
  const columns = useMemo(() => [...new Set(samples.flatMap(Object.keys))], [samples]);
  const searchableSamples = useMemo(() => samples.map((sample, index) => ({
    sample,
    key: `${sample.sample_geo_accession ?? sample.sample_name ?? 'sample'}-${index}`,
    text: JSON.stringify(sample).toLowerCase(),
  })), [samples]);
  const filtered = useMemo(() => {
    const query = deferredSearch.toLowerCase();
    return searchableSamples.filter(({ text }) => text.includes(query));
  }, [deferredSearch, searchableSamples]);
  const tableBody = useMemo(() => (
    <tbody>
      {filtered.map(({ sample, key }) => (
        <tr key={key}>
          {columns.map(column => <td key={column}>{formatSampleValue(sample[column])}</td>)}
        </tr>
      ))}
    </tbody>
  ), [columns, filtered]);

  return (
    <>
      <label className="search detail-search">
        <Search aria-hidden="true" size={17} />
        <input
          value={search}
          onChange={event => onSearch(event.target.value)}
          placeholder="Search sample metadata"
          aria-label="Search sample metadata"
        />
      </label>
      <div className="sample-count" role="status">
        {filtered.length} of {samples.length} samples · {columns.length} fields
      </div>
      {filtered.length > 0 ? (
        <div className="sample-table-wrap" role="region" aria-label="Sample metadata results" tabIndex={0}>
          <table className="sample-table" aria-label="Saved sample metadata">
            <thead>
              <tr>{columns.map(column => <th scope="col" key={column}>{column}</th>)}</tr>
            </thead>
            {tableBody}
          </table>
        </div>
      ) : (
        <Status kind="empty" title={samples.length ? 'No matching sample records' : 'No sample records were returned'} />
      )}
    </>
  );
}
