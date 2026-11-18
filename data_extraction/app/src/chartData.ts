import type { SampleRecord } from './types';

interface ChartEntry {
  label: string;
  count: number;
}

export interface ChartData {
  key: string;
  label: string;
  entries: ChartEntry[];
  missing: number;
  reported: number;
  distinct: number;
  priority: boolean;
}

const ignored = /(^|_)(id|accession|name|title|url|uri|path|file|contact|address|email|phone|srr|srx|gsm|biosample|sra|submission|update|status|series|row_count|channel_count|taxid|zip)(_|$)/i;
const priority = /(patholog|diagnos|disease|condition|treatment|group|tissue|source_name|organism|sex|gender|age|stage|instrument|strategy|library|molecule)/i;
const missingValues = new Set(['', 'na', 'n/a', 'none', 'null', 'not available', 'unknown']);
const isMissing = (value: unknown) => value == null
  || (typeof value === 'string' && missingValues.has(value.trim().toLowerCase()));

function numericBins(values: readonly string[]): ChartEntry[] | null {
  if (!values.every(value => /^-?\d+(?:\.\d+)?$/.test(value))) return null;
  const numbers = values.map(Number);
  if (!numbers.every(Number.isFinite) || new Set(numbers).size < 5) return null;

  let min = Infinity;
  let max = -Infinity;
  for (const value of numbers) {
    min = Math.min(min, value);
    max = Math.max(max, value);
  }
  const width = (max - min) / 5;
  if (!Number.isFinite(width) || width <= 0) return null;

  const bins = Array.from({ length: 5 }, (_, index) => ({
    label: `${(min + index * width).toFixed(1)}–${(min + (index + 1) * width).toFixed(1)}`,
    count: 0,
  }));
  for (const value of numbers) {
    const bin = bins[Math.min(bins.length - 1, Math.floor((value - min) / width))];
    bin.count++;
  }
  return bins;
}

function chartForColumn(samples: readonly SampleRecord[], key: string): ChartData | null {
  const values = samples.map(sample => sample[key]).filter(value => !isMissing(value));
  if (!values.length || values.some(value => typeof value === 'object' || String(value).length > 100)) return null;

  const labels = values.map(value => String(value).trim());
  const counts = new Map<string, number>();
  for (const label of labels) counts.set(label, (counts.get(label) ?? 0) + 1);
  const details = {
    key,
    label: key.replace(/^sample_/, '').replace(/_ch\d+$/, '').replace(/_/g, ' '),
    missing: samples.length - values.length,
    reported: values.length,
    distinct: counts.size,
    priority: priority.test(key),
  };

  const bins = counts.size >= 5 ? numericBins(labels) : null;
  if (bins) return { ...details, entries: bins };

  // Nearly unique labels usually represent prose or identifiers.
  if (counts.size > 12 || (values.length >= 6 && counts.size > values.length * 0.6)) return null;
  const sorted = [...counts].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]));
  const entries = sorted.slice(0, 8).map(([label, count]) => ({ label, count }));
  if (sorted.length > 8) {
    entries.push({ label: 'Other values', count: sorted.slice(8).reduce((sum, [, count]) => sum + count, 0) });
  }
  return { ...details, entries };
}

export function buildCharts(samples: readonly SampleRecord[]): ChartData[] {
  const columns = new Set(samples.flatMap(Object.keys));
  const charts: ChartData[] = [];
  for (const column of columns) {
    if (ignored.test(column) && !/source_name/i.test(column)) continue;
    const chart = chartForColumn(samples, column);
    if (chart) charts.push(chart);
  }
  return charts.sort((a, b) => Number(b.distinct > 1) - Number(a.distinct > 1)
    || Number(b.priority) - Number(a.priority)
    || a.key.localeCompare(b.key)).slice(0, 8);
}
