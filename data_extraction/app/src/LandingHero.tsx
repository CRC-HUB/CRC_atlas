import {ArrowDown} from 'lucide-react';
import './LandingHero.css';

export default function LandingHero({onSearch}: {onSearch: () => void}) {
  return (
    <section className="atlas-hero" aria-labelledby="atlas-hero-title">
      <div className="atlas-hero-copy">
        <p className="eyebrow">NCBI Gene Expression Omnibus</p>
        <h1 id="atlas-hero-title">Colorectal cancer<br className="hero-break"/> study atlas</h1>
        <p className="atlas-hero-description">
          Find studies, explore sample metadata, and review available files from the curated GEO collection.
        </p>
        <button className="atlas-hero-search" type="button" onClick={onSearch}>
          Search studies <ArrowDown size="1.1em" aria-hidden="true"/>
        </button>
      </div>
    </section>
  );
}
