import { useEffect, useMemo, useRef, useState } from 'react';
import {
  forceCenter, forceCollide, forceLink, forceManyBody, forceSimulation,
  type SimulationLinkDatum, type SimulationNodeDatum,
} from 'd3-force';
import { select } from 'd3-selection';
import { zoom, zoomIdentity, type D3ZoomEvent, type ZoomBehavior } from 'd3-zoom';
import { ArrowUpRight, Maximize2, Minus, Network, Plus, Search, X } from 'lucide-react';
import { speciesForStudy, strategiesForStudy } from './normalize';
import { Status } from './ui';
import { useResource } from './useResource';
import type { Study } from './types';
import './SimilarityMap.css';

interface SimilarityNode {
  gse: string;
  title: string;
  sample_count: string;
  group: string;
}

interface SimilarityEdge {
  source: string;
  target: string;
  similarity: number;
  shared_terms: string;
}

interface SimilarityGraph {
  nodes: SimilarityNode[];
  edges: SimilarityEdge[];
  settings: { isolated: number; minimum_similarity: number };
}

interface LayoutPoint extends SimilarityNode, SimulationNodeDatum {
  id: string;
}

interface LayoutLink extends SimulationLinkDatum<LayoutPoint> {
  similarity: number;
  shared_terms: string;
}

interface MapFilters {
  species: string;
  strategy: string;
  showIsolated: boolean;
}

interface SimilarityMapProps {
  studies: Study[];
  onOpenStudy: (study: Study) => void;
}

const MAP_WIDTH = 1200;
const MAP_HEIGHT = 750;
const ZOOM_FACTOR = 1.4;
const LAYOUT_TICKS = 140;
const ALL_SPECIES = 'All species';
const ALL_STRATEGIES = 'All experiment types';
const palette = [
  '#238b76', '#cc8752', '#597fb1', '#a56d99', '#8b9b45', '#cf6d67',
  '#688d95', '#a88954', '#7571a9', '#66a275', '#b47b71', '#6280a4',
];

function nodeColor(group: string) {
  if (group === 'isolated') return '#b4c5bd';
  const groupNumber = Number(group.match(/\d+/)?.[0] ?? 0);
  return palette[groupNumber % palette.length];
}

function nodeRadius(node: SimilarityNode) {
  const sampleCount = Math.max(0, Number(node.sample_count) || 0);
  return 1.5 * Math.max(5, Math.min(15, 4 + Math.sqrt(sampleCount) * 0.65));
}

function componentKey(node: SimilarityNode) {
  return node.group === 'isolated' ? node.gse : node.group;
}

function componentCenters(points: LayoutPoint[]) {
  const groups = new Map<string, { sum: number; count: number }>();
  for (const point of points) {
    const key = componentKey(point);
    const group = groups.get(key) ?? { sum: 0, count: 0 };
    group.sum += point.x ?? MAP_WIDTH / 2;
    group.count++;
    groups.set(key, group);
  }
  return new Map([...groups].map(([key, group]) => [key, group.sum / group.count]));
}

function frameGraph(points: LayoutPoint[]) {
  const centerX = MAP_WIDTH / 2;
  const centerY = MAP_HEIGHT / 2;
  const bounds = points.reduce((extent, node) => {
    const x = node.x ?? centerX;
    const y = node.y ?? centerY;
    const margin = nodeRadius(node) + 48;
    return {
      left: Math.min(extent.left, x - margin),
      right: Math.max(extent.right, x + margin),
      top: Math.min(extent.top, y - margin),
      bottom: Math.max(extent.bottom, y + margin),
    };
  }, { left: centerX, right: centerX, top: centerY, bottom: centerY });
  const width = Math.max(MAP_WIDTH, bounds.right - bounds.left);
  const height = Math.max(MAP_HEIGHT, bounds.bottom - bounds.top);
  return {
    x: (bounds.left + bounds.right - width) / 2,
    y: (bounds.top + bounds.bottom - height) / 2,
    width,
    height,
  };
}

function placeGraph(nodes: SimilarityNode[], edges: SimilarityEdge[]) {
  // D3 mutates its nodes and links. Keep the API response reusable for search and filters.
  const points = nodes.map<LayoutPoint>(node => ({ ...node, id: node.gse }));
  const links = edges.map<LayoutLink>(edge => ({ ...edge }));
  const simulation = forceSimulation<LayoutPoint, LayoutLink>(points)
    .force('link', forceLink<LayoutPoint, LayoutLink>(links)
      .id(node => node.id)
      .distance(edge => 55 + (1 - edge.similarity) * 80)
      .strength(0.38))
    .force('charge', forceManyBody<LayoutPoint>().strength(-55))
    .force('collision', forceCollide<LayoutPoint>().radius(node => nodeRadius(node) + 5).iterations(2))
    .force('center', forceCenter<LayoutPoint>(MAP_WIDTH / 2, MAP_HEIGHT / 2))
    .stop();

  simulation.alphaDecay(1 - Math.pow(simulation.alphaMin(), 1 / LAYOUT_TICKS));
  simulation.tick(LAYOUT_TICKS);
  const resolvedLinks = links.flatMap(({ source, target, ...edge }) =>
    typeof source === 'object' && typeof target === 'object' ? [{ ...edge, source, target }] : []);
  return { points, links: resolvedLinks, frame: frameGraph(points), centers: componentCenters(points) };
}

interface MapCanvasProps {
  layout: ReturnType<typeof placeGraph>;
  selectedId: string | null;
  highlightedIds: Set<string> | null;
  onSelect: (id: string | null) => void;
}

function MapCanvas({ layout, selectedId, highlightedIds, onSelect }: MapCanvasProps) {
  const svgRef = useRef<SVGSVGElement>(null);
  const plotRef = useRef<SVGGElement>(null);
  const zoomRef = useRef<ZoomBehavior<SVGSVGElement, unknown> | null>(null);
  const [canvasAspect, setCanvasAspect] = useState(0);
  const { x, y, width, height } = layout.frame;
  const displayWidth = Math.max(width, canvasAspect * height);
  const extraWidth = displayWidth / width - 1;

  // Distribute connected components across a wide canvas while preserving their internal shapes.
  function displayX(point: LayoutPoint) {
    const position = point.x ?? MAP_WIDTH / 2;
    const center = layout.centers.get(componentKey(point)) ?? position;
    return position + (center - x) * extraWidth;
  }

  useEffect(() => {
    const element = svgRef.current;
    if (!element) return;
    const svg = select(element);
    const behavior = zoom<SVGSVGElement, unknown>()
      .scaleExtent([0.3, 5])
      .on('zoom', (event: D3ZoomEvent<SVGSVGElement, unknown>) => {
        plotRef.current?.setAttribute('transform', event.transform.toString());
      });
    zoomRef.current = behavior;
    svg.call(behavior);
    const observer = new ResizeObserver(([entry]) => {
      const { width, height } = entry.contentRect;
      if (width > 0 && height > 0) setCanvasAspect(width / height);
    });
    observer.observe(element);

    return () => {
      observer.disconnect();
      svg.on('.zoom', null);
      zoomRef.current = null;
    };
  }, []);

  function zoomBy(factor: number) {
    if (svgRef.current && zoomRef.current) select(svgRef.current).call(zoomRef.current.scaleBy, factor);
  }

  function resetMap() {
    if (svgRef.current && zoomRef.current) select(svgRef.current).call(zoomRef.current.transform, zoomIdentity);
  }

  return (
    <div className="map-canvas">
      <div className="map-controls" role="group" aria-label="Map zoom controls">
        <button type="button" aria-label="Zoom in" onClick={() => zoomBy(ZOOM_FACTOR)}><Plus size={17} aria-hidden="true" /></button>
        <button type="button" aria-label="Zoom out" onClick={() => zoomBy(1 / ZOOM_FACTOR)}><Minus size={17} aria-hidden="true" /></button>
        <button type="button" aria-label="Reset map" onClick={resetMap}><Maximize2 size={16} aria-hidden="true" /></button>
      </div>
      <svg
        ref={svgRef}
        viewBox={`${x} ${y} ${displayWidth} ${height}`}
        role="group"
        aria-label="Similarity network of GEO studies"
        onClick={event => { if (event.target === event.currentTarget) onSelect(null); }}
      >
        <rect x={x} y={y} width={displayWidth} height={height} fill="transparent" onClick={() => onSelect(null)} />
        <g ref={plotRef}>
          {layout.links.map(edge => {
            const active = !selectedId || edge.source.gse === selectedId || edge.target.gse === selectedId;
            return (
              <line
                key={`${edge.source.gse}-${edge.target.gse}`}
                x1={displayX(edge.source)}
                y1={edge.source.y}
                x2={displayX(edge.target)}
                y2={edge.target.y}
                stroke="#759d90"
                strokeWidth={0.65 + edge.similarity * 1.6}
                vectorEffect="non-scaling-stroke"
                opacity={active ? 0.65 : 0.08}
              >
                <title>{`${edge.source.gse} ↔ ${edge.target.gse}: ${edge.similarity.toFixed(3)}\n${edge.shared_terms}`}</title>
              </line>
            );
          })}
          {layout.points.map(node => {
            const active = !highlightedIds || highlightedIds.has(node.gse);
            const selected = selectedId === node.gse;
            const toggleSelection = () => onSelect(selected ? null : node.gse);
            return (
              <g
                key={node.gse}
                transform={`translate(${displayX(node)},${node.y})`}
                role="button"
                tabIndex={0}
                aria-label={`${node.gse}: ${node.title}`}
                aria-pressed={selected}
                onClick={toggleSelection}
                onKeyDown={event => {
                  if (event.key === 'Enter' || event.key === ' ') {
                    event.preventDefault();
                    toggleSelection();
                  }
                }}
                className="graph-node"
              >
                <circle
                  r={nodeRadius(node) + (selected ? 3 : 0)}
                  fill={nodeColor(node.group)}
                  fillOpacity={active ? 0.88 : 0.18}
                  stroke={selected ? '#173c32' : 'white'}
                  strokeWidth={selected ? 2 : 1.5}
                />
                <title>{`${node.gse}: ${node.title}\n${node.sample_count || 0} samples`}</title>
              </g>
            );
          })}
        </g>
      </svg>
      <span className="map-hint">Scroll to zoom · drag to pan</span>
    </div>
  );
}

function matchesFilters(study: Study | undefined, filters: MapFilters) {
  return Boolean(study &&
    (filters.species === ALL_SPECIES || speciesForStudy(study).includes(filters.species)) &&
    (filters.strategy === ALL_STRATEGIES || strategiesForStudy(study).includes(filters.strategy)));
}

function SimilarityExplorer({ graph, studies, onOpenStudy }: SimilarityMapProps & { graph: SimilarityGraph }) {
  const [filters, setFilters] = useState<MapFilters>({
    species: ALL_SPECIES, strategy: ALL_STRATEGIES, showIsolated: true,
  });
  const [query, setQuery] = useState('');
  const [selectedId, setSelectedId] = useState<string | null>(null);

  const studiesById = useMemo(() => new Map(studies.map(study => [study.gse, study])), [studies]);
  const speciesOptions = useMemo(() => [...new Set(studies.flatMap(speciesForStudy))].sort(), [studies]);
  const strategyOptions = useMemo(
    () => [...new Set(studies.flatMap(strategiesForStudy))].sort((a, b) => a.localeCompare(b)),
    [studies],
  );
  const connected = useMemo(() => new Set(graph.edges.flatMap(edge => [edge.source, edge.target])), [graph]);
  const filteredNodes = useMemo(
    () => graph.nodes.filter(node => matchesFilters(studiesById.get(node.gse), filters)),
    [graph, filters, studiesById],
  );
  const visible = useMemo(
    () => filteredNodes.filter(node => filters.showIsolated || connected.has(node.gse)),
    [connected, filteredNodes, filters.showIsolated],
  );
  const visibleIds = useMemo(() => new Set(visible.map(node => node.gse)), [visible]);
  const fullLayout = useMemo(() => placeGraph(graph.nodes, graph.edges), [graph]);
  const layout = useMemo(() => {
    if (visibleIds.size === fullLayout.points.length) return fullLayout;
    const points = fullLayout.points.filter(node => visibleIds.has(node.gse));
    const links = fullLayout.links.filter(edge => visibleIds.has(edge.source.gse) && visibleIds.has(edge.target.gse));
    return { points, links, frame: frameGraph(points), centers: componentCenters(points) };
  }, [fullLayout, visibleIds]);

  const selected = graph.nodes.find(node => node.gse === selectedId);
  const selectedStudy = selected ? studiesById.get(selected.gse) : undefined;
  const neighbors = useMemo(
    () => selectedId ? graph.edges
      .filter(edge => edge.source === selectedId || edge.target === selectedId)
      .map(edge => ({ ...edge, other: edge.source === selectedId ? edge.target : edge.source }))
      .sort((a, b) => b.similarity - a.similarity) : [],
    [graph, selectedId],
  );
  const highlightedIds = selectedId ? new Set([selectedId, ...neighbors.map(neighbor => neighbor.other)]) : null;

  const search = query.trim().toLowerCase();
  const results = search ? filteredNodes
    .filter(node => `${node.gse} ${node.title}`.toLowerCase().includes(search))
    .slice(0, 8) : [];

  function applyFilters(nextFilters: MapFilters) {
    setFilters(nextFilters);
    if (selectedId && (!matchesFilters(selectedStudy, nextFilters)
      || (!nextFilters.showIsolated && !connected.has(selectedId)))) {
      setSelectedId(null);
    }
  }

  function selectResult(node: SimilarityNode) {
    if (node.group === 'isolated') setFilters(current => ({ ...current, showIsolated: true }));
    setSelectedId(node.gse);
    setQuery('');
  }

  function selectNeighbor(id: string) {
    if (!visibleIds.has(id)) {
      setFilters(current => ({
        species: ALL_SPECIES,
        strategy: ALL_STRATEGIES,
        showIsolated: current.showIsolated || !connected.has(id),
      }));
    }
    setSelectedId(id);
  }

  return (
    <section className="collection map-card" aria-label="Study network">
      <div className="map-header">
        <div className="map-count"><Network size={16} aria-hidden="true" /> {connected.size.toLocaleString()} connected · {graph.settings.isolated.toLocaleString()} isolated</div>
        <div className="map-visible-count" aria-live="polite">
          {visible.length === 0 ? 'No studies match these filters' : `Showing ${visible.length.toLocaleString()} studies`}
        </div>
      </div>
      <div className="map-toolbar">
        <div className="map-search-wrap">
          <label className="search">
            <Search size={17} aria-hidden="true" />
            <input
              value={query}
              onChange={event => setQuery(event.target.value)}
              onKeyDown={event => { if (event.key === 'Escape') setQuery(''); }}
              placeholder="Find a study by GSE or title"
              aria-label="Search map studies"
            />
          </label>
          {search && (
            <div className="map-results">
              {results.length > 0 ? results.map(node => (
                <button type="button" key={node.gse} onClick={() => selectResult(node)}>
                  <b>{node.gse}</b><span>{node.title}</span>
                </button>
              )) : <div className="map-no-results" role="status">No matching studies</div>}
            </div>
          )}
        </div>
        <label className="select map-filter">
          <span>Species</span>
          <select value={filters.species} onChange={event => applyFilters({ ...filters, species: event.target.value })}>
            <option>{ALL_SPECIES}</option>
            {speciesOptions.map(value => <option key={value}>{value}</option>)}
          </select>
        </label>
        <label className="select map-filter">
          <span>Experiment type</span>
          <select value={filters.strategy} onChange={event => applyFilters({ ...filters, strategy: event.target.value })}>
            <option>{ALL_STRATEGIES}</option>
            {strategyOptions.map(value => <option key={value}>{value}</option>)}
          </select>
        </label>
        <label className="isolate-toggle">
          <input
            type="checkbox"
            checked={filters.showIsolated}
            onChange={event => applyFilters({ ...filters, showIsolated: event.target.checked })}
          />
          Show isolated studies
        </label>
      </div>
      <div className="map-body">
        <MapCanvas layout={layout} selectedId={selectedId} highlightedIds={highlightedIds} onSelect={setSelectedId} />
        <aside className="map-inspector" aria-label="Study inspector">
          {selected ? (
            <>
              <div className="map-selected-heading">
                <div className="section-kicker">Selected study</div>
                <button type="button" className="map-clear-selection" onClick={() => setSelectedId(null)} aria-label="Clear selected study">
                  <X size={16} aria-hidden="true" /> Clear
                </button>
              </div>
              <h3>{selected.gse}</h3>
              <p>{selected.title}</p>
              <div className="map-facts">
                <span>{selected.sample_count || 0} samples</span>
                <span>{neighbors.length} connections</span>
              </div>
              <button type="button" className="open-study" disabled={!selectedStudy} onClick={() => selectedStudy && onOpenStudy(selectedStudy)}>
                Open study details <ArrowUpRight size={15} aria-hidden="true" />
              </button>
              <div className="neighbor-title">Connected studies <span>{neighbors.length}</span></div>
              {neighbors.length > 0 ? (
                <div className="neighbor-list">
                  {neighbors.map(neighbor => (
                    <button type="button" key={neighbor.other} onClick={() => selectNeighbor(neighbor.other)}>
                      <div><b>{neighbor.other}</b><strong>{neighbor.similarity.toFixed(2)}</strong></div>
                      <span>{neighbor.shared_terms || 'No shared terms provided'}</span>
                    </button>
                  ))}
                </div>
              ) : <p className="neighbor-empty">No qualifying connections in this graph.</p>}
            </>
          ) : (
            <div className="map-placeholder">
              <div className="map-placeholder-icon"><Network size={21} aria-hidden="true" /></div>
              <h3>Explore a study</h3>
              <p>Select a bubble or search for a GSE to see its strongest connections and shared terms.</p>
            </div>
          )}
        </aside>
      </div>
      <div className="map-legend">
        <span><i style={{ background: '#238b76' }} /> Connected group</span>
        <span><i style={{ background: '#b4c5bd' }} /> Isolated study</span>
        <span>Bubble size = sample count</span>
        <span>Line strength = text similarity</span>
      </div>
      <div className="map-caveat">
        Connections reflect shared words in GEO titles and study designs. Colors represent connected components.
        Minimum similarity is {graph.settings.minimum_similarity}.
      </div>
    </section>
  );
}

export default function SimilarityMap(props: SimilarityMapProps) {
  const request = useResource<SimilarityGraph>('/api/similarity', 'Could not load the similarity graph.');
  if (request.status === 'error') {
    return (
      <section className="collection map-message">
        <Status kind="error" title="Unable to load the similarity map">{request.error}</Status>
      </section>
    );
  }
  if (request.status !== 'ready') {
    return (
      <section className="collection map-message">
        <Status kind="loading" title="Loading similarity map…" />
      </section>
    );
  }
  const graph = request.data;
  if (!Array.isArray(graph?.nodes) || !Array.isArray(graph.edges) || !graph.settings) {
    return (
      <section className="collection map-message">
        <Status kind="error" title="The similarity graph response is incomplete." />
      </section>
    );
  }
  return <SimilarityExplorer {...props} graph={graph} />;
}
