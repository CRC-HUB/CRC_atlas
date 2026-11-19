import {memo, useEffect, useId, useLayoutEffect, useMemo, useRef, useState, type KeyboardEvent, type MouseEvent} from 'react';
import {createPortal} from 'react-dom';

export type PlotSeries = 'drug' | 'neural' | 'ridge' | 'tumor' | 'line';
export interface PlotPoint {
  id: string;
  label: string;
  series: PlotSeries;
  x: number;
  y: number;
  details: [string, string][];
  note?: string;
}
type Limits = readonly [number, number];
type PixelPoint = PlotPoint & {cx: number; cy: number};
type ChartProps = {
  title: string;
  xLabel: string;
  yLabel: string;
  points: PlotPoint[];
  xLimits: Limits;
  yLimits: Limits;
  diagonal?: 'error' | 'response';
  selected?: string;
  showLabel?: boolean;
  onSelect?: (id: string) => void;
};

export function extent(values: number[], pad = .045): Limits {
  const lo = Math.min(...values);
  const hi = Math.max(...values);
  const margin = ((hi - lo) || 1) * pad;
  return [lo - margin, hi + margin];
}

function ticks([lo, hi]: Limits, count: number) {
  const raw = (hi - lo) / count;
  const base = 10 ** Math.floor(Math.log10(raw));
  const step = ([1, 2, 2.5, 5, 10].find(n => n * base >= raw) ?? 10) * base;
  const start = Math.ceil(lo / step);
  return Array.from({length: Math.floor(hi / step) - start + 1}, (_, i) => Number(((start + i) * step).toPrecision(9)));
}

const Markers = memo(function Markers({points}: {points: PixelPoint[]}) {
  return <g aria-hidden="true">{points.map(p => {
    const diamond = p.series === 'line' || p.series === 'ridge';
    const radius = p.series === 'tumor' ? 2.9 : 4.6;
    return diamond
      ? <path key={p.series + p.id} className={'ps-mark ps-' + p.series} data-point-id={p.id}
          transform={`translate(${p.cx} ${p.cy})`} d="M0 -5 5 0 0 5 -5 0Z"/>
      : <circle key={p.series + p.id} className={'ps-mark ps-' + p.series} data-point-id={p.id}
          cx={p.cx} cy={p.cy} r={radius}/>;
  })}</g>;
});

export default function PredictionScatter({title, xLabel, yLabel, points, xLimits, yLimits, diagonal,
  selected, showLabel, onSelect}: ChartProps) {
  const chart = useRef<SVGSVGElement>(null);
  const wrap = useRef<HTMLDivElement>(null);
  const tip = useRef<HTMLDivElement>(null);
  const tipId = useId();
  const helpId = useId();
  const [width, setWidth] = useState(500);
  const [hover, setHover] = useState<number | null>(null);
  const [pinned, setPinned] = useState<number | null>(null);
  const timer = useRef<ReturnType<typeof setTimeout> | undefined>(undefined);
  const activeIndex = pinned ?? hover;
  const height = Math.round(Math.max(245, Math.min(diagonal ? 438 : 346, width * .62)));
  const left = width < 400 ? 49 : 60;
  const right = width - 17;
  const top = 19;
  const bottom = height - 46;
  const [xmin, xmax] = xLimits;
  const [ymin, ymax] = yLimits;
  const projectX = (n: number) => left + (n - xmin) / (xmax - xmin) * (right - left);
  const projectY = (n: number) => bottom - (n - ymin) / (ymax - ymin) * (bottom - top);
  const marks = useMemo(() => points.map(p => ({...p,
    cx: left + (p.x - xmin) / (xmax - xmin) * (right - left),
    cy: bottom - (p.y - ymin) / (ymax - ymin) * (bottom - top),
  })), [points, left, right, top, bottom, xmin, xmax, ymin, ymax]);
  const active = activeIndex === null ? undefined : marks[activeIndex];
  const selection = selected ? marks.filter(p => p.id === selected) : [];
  const labelled = showLabel ? selection[0] : undefined;

  function cancelLeave() { clearTimeout(timer.current); }
  function dismiss() { cancelLeave(); setHover(null); setPinned(null); }
  function leave() { cancelLeave(); timer.current = setTimeout(() => setHover(null), 135); }
  useEffect(() => cancelLeave, []);
  useLayoutEffect(() => {
    const box = wrap.current;
    if (!box) return;
    const observer = new ResizeObserver(() => setWidth(Math.max(175, Math.round(box.clientWidth))));
    observer.observe(box);
    return () => observer.disconnect();
  }, []);

  useLayoutEffect(() => {
    const svg = chart.current;
    const el = tip.current;
    if (!active || !el || !svg) return;
    function position() {
      if (!active || !el || !svg) return;
      const matrix = svg.getScreenCTM();
      if (!matrix) return;
      const p = new DOMPoint(active.cx, active.cy).matrixTransform(matrix);
      const w = el.offsetWidth, h = el.offsetHeight;
      const edge = 8, gap = 12;
      const viewportWidth = document.documentElement.clientWidth;
      const viewportHeight = document.documentElement.clientHeight;
      el.style.visibility = p.y < 0 || p.y > viewportHeight ? 'hidden' : 'visible';
      const x = p.x + gap + w <= viewportWidth - edge ? p.x + gap : p.x - w - gap;
      const y = p.y + gap + h <= viewportHeight - edge ? p.y + gap : p.y - h - gap;
      el.style.left = Math.max(edge, Math.min(x, viewportWidth - w - edge)) + 'px';
      el.style.top = Math.max(edge, Math.min(y, viewportHeight - h - edge)) + 'px';
    }
    position();
    window.addEventListener('scroll', position, true);
    window.addEventListener('resize', position);
    const outside = (e: PointerEvent) => {
      if (e.target instanceof Node && !svg.contains(e.target) && !el.contains(e.target)) dismiss();
    };
    const escape = (e: globalThis.KeyboardEvent) => { if (e.key === 'Escape') dismiss(); };
    document.addEventListener('pointerdown', outside);
    document.addEventListener('keydown', escape);
    return () => {
      window.removeEventListener('scroll', position, true);
      window.removeEventListener('resize', position);
      document.removeEventListener('pointerdown', outside);
      document.removeEventListener('keydown', escape);
    };
  }, [active]);

  function nearest(e: MouseEvent<SVGSVGElement>, radius: number) {
    const matrix = e.currentTarget.getScreenCTM();
    if (!matrix) return null;
    const cursor = new DOMPoint(e.clientX, e.clientY).matrixTransform(matrix.inverse());
    let min = (radius / matrix.a) ** 2;
    let index: number | null = null;
    marks.forEach((p, i) => {
      const dist = (p.cx - cursor.x) ** 2 + (p.cy - cursor.y) ** 2;
      if (dist <= min) { min = dist; index = i; }
    });
    return index;
  }

  function pin(index: number | null) {
    cancelLeave();
    setPinned(index);
    setHover(null);
    if (index !== null) onSelect?.(points[index].id);
  }

  function keyboard(e: KeyboardEvent<SVGSVGElement>) {
    if (e.key === 'Escape') { dismiss(); return; }
    const current = activeIndex ?? Math.max(0, points.findIndex(p => p.id === selected));
    if (e.key === 'Enter' || e.key === ' ') {
      e.preventDefault(); pin(pinned !== null ? null : current); return;
    }
    let next;
    if (e.key === 'Home') next = 0;
    else if (e.key === 'End') next = points.length - 1;
    else if (e.key === 'ArrowRight' || e.key === 'ArrowDown') next = (current + 1) % points.length;
    else if (e.key === 'ArrowLeft' || e.key === 'ArrowUp') next = (current + points.length - 1) % points.length;
    else return;
    e.preventDefault(); cancelLeave(); setPinned(null); setHover(next);
  }

  return <div className="ps-plot" ref={wrap}>
    <span id={helpId} className="sr-only">Use the arrow keys to explore points, Enter to pin, and Escape to dismiss.</span>
    <svg ref={chart} viewBox={`0 0 ${width} ${height}`} width="100%" height={height} tabIndex={0} role="group"
      aria-label={title} aria-describedby={active ? helpId + ' ' + tipId : helpId}
      onKeyDown={keyboard} onFocus={e => { if (e.currentTarget.matches(':focus-visible')) setHover(Math.max(0, points.findIndex(p => p.id === selected))); }}
      onBlur={dismiss} onPointerMove={e => {
        if (e.pointerType === 'touch' || pinned !== null) return;
        cancelLeave();
        const index = nearest(e, 11);
        if (index === null) leave(); else setHover(index);
      }} onPointerLeave={leave}
      onClick={e => { const index = nearest(e, 15); pin(index === pinned ? null : index); }}>
      <g className="ps-ticks" aria-hidden="true">
        {ticks(xLimits, width < 360 ? 4 : 6).map(n => <g key={n}>
          <line x1={projectX(n)} x2={projectX(n)} y1={top} y2={bottom}/>
          <text x={projectX(n)} y={bottom + 17} textAnchor="middle">{n}</text>
        </g>)}
        {ticks(yLimits, 6).map(n => <g key={n}>
          <line x1={left} x2={right} y1={projectY(n)} y2={projectY(n)}/>
          <text x={left - 8} y={projectY(n)} dominantBaseline="middle" textAnchor="end">{n}</text>
        </g>)}
      </g>
      <path className="ps-axis" d={`M${left},${top}V${bottom}H${right}`}/>
      <text className="ps-axis-label" x={(right + left) / 2} y={height - 7} textAnchor="middle">{xLabel}</text>
      <text className="ps-axis-label" transform={`translate(13 ${(bottom + top) / 2}) rotate(-90)`} textAnchor="middle">{yLabel}</text>
      {diagonal && <line className="ps-equality" x1={left} x2={right} y1={bottom} y2={top}/>}
      {diagonal === 'error' && <g className="ps-region-label">
        <text x={left + 8} y={top + 14}>Lower error with ridge</text>
        <text x={right - 5} y={bottom - 10} textAnchor="end">Lower error with neural network</text>
      </g>}
      <Markers points={marks}/>
      {selection.map(p => <circle key={p.series} className="ps-selection" cx={p.cx} cy={p.cy} r="7"/>)}
      {labelled && <text className="ps-point-label" x={labelled.cx > width / 2 ? labelled.cx - 9 : labelled.cx + 9}
        y={Math.max(top + 10, labelled.cy - 9)} textAnchor={labelled.cx > width / 2 ? 'end' : 'start'}>{labelled.label}</text>}
      {active && <circle className="ps-active" cx={active.cx} cy={active.cy} r="8"/>}
    </svg>
    {active && createPortal(<div ref={tip} id={tipId} role="tooltip" className="ps-tip"
      onPointerEnter={cancelLeave} onPointerLeave={leave}>
      <strong>{active.label}</strong>
      <dl>{active.details.map(([label, value]) => <div key={label}><dt>{label}</dt><dd>{value}</dd></div>)}</dl>
      {active.note && <p>{active.note}</p>}
    </div>, document.body)}
    <span className="sr-only" role="status">{active && (chart.current === document.activeElement)
      ? [active.label, ...active.details.map(pair => pair.join(' ')), active.note].filter(Boolean).join('. ') : ''}</span>
  </div>;
}
