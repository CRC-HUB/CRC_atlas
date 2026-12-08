import {ArrowRight, ArrowUpRight, CircleDot, FlaskConical, Microscope, PawPrint, ShieldPlus, TestTubeDiagonal} from 'lucide-react';
import type {LucideIcon} from 'lucide-react';
import {browseSampleGroups} from './normalize';
import type {BrowseSampleType} from './normalize';
import './LandingHero.css';

const sampleIcons: Record<BrowseSampleType, LucideIcon> = {
  cell_line: Microscope, biospecimen: TestTubeDiagonal, organoid: FlaskConical,
  xenograft: PawPrint, spheroid: CircleDot, immune_cells: ShieldPlus,
};

interface LandingProps {
  studyCount: number;
  sampleCount: number | string;
  humanCount: number;
  countsReady: boolean;
  sampleTypeCounts: Map<string, number>;
  selected: readonly string[];
  onBrowse: (id: BrowseSampleType | '') => void;
}

export default function LandingHero({studyCount, sampleCount, humanCount, countsReady, sampleTypeCounts, selected, onBrowse}: LandingProps) {
  return <>
    <section className="atlas-hero" aria-labelledby="atlas-hero-title">
      <div className="atlas-hero-copy">
        <p className="eyebrow">NCBI Gene Expression Omnibus</p>
        <h1 id="atlas-hero-title">Colorectal cancer<br/> study atlas</h1>
        <dl className="atlas-hero-stats">
          {([['GEO studies', studyCount], ['Unique samples', sampleCount], ['Human studies', humanCount]] as const)
            .map(([label, value]) => <div key={label}>
              <dt>{label}</dt><dd>{countsReady ? value.toLocaleString() : '—'}</dd>
            </div>)}
        </dl>
      </div>
    </section>
    <section className="atlas-topics" aria-labelledby="atlas-topics-heading">
      <header className="atlas-topics-header">
        <h2 id="atlas-topics-heading">Browse by sample type</h2>
        <button className="atlas-all" type="button" onClick={() => onBrowse('')}>
          All studies <ArrowRight size={16} aria-hidden="true"/>
        </button>
      </header>
      <div className="atlas-category-grid">
        {browseSampleGroups.map(({id, name, description}) => {
          const Icon = sampleIcons[id];
          const count = sampleTypeCounts.get(id) ?? 0;
          return <button key={id} type="button" className="atlas-category" data-sample-type={id}
            aria-pressed={selected.includes(id)} aria-controls="collection-results" onClick={() => onBrowse(id)}>
            <span className="atlas-category-top">
              <span className="atlas-category-icon"><Icon size={27} strokeWidth={1.65} aria-hidden="true"/></span>
              <ArrowUpRight className="atlas-category-arrow" size={19} aria-hidden="true"/>
            </span>
            <strong>{name}</strong>
            <span className="atlas-category-description">{description}</span>
            {countsReady && <span className="atlas-category-count">{count.toLocaleString()} {count === 1 ? 'study' : 'studies'}</span>}
          </button>;
        })}
      </div>
    </section>
  </>;
}
