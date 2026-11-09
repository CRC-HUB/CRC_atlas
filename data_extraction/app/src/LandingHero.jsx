import React from 'react';
import { ArrowDown } from 'lucide-react';
import network from './study-network.svg';
import './LandingHero.css';

export default function LandingHero({ onSearch }) {
  return (
    <section className="atlas-hero" aria-labelledby="atlas-hero-title">
      <div className="atlas-hero-copy">
        <p className="atlas-hero-kicker"><span aria-hidden="true" /> CRC Study Atlas</p>
        <h1 id="atlas-hero-title">Explore colorectal cancer research</h1>
        <p className="atlas-hero-description">
          Search curated studies from NCBI GEO, explore sample metadata, and review available files before downloading.
        </p>
        <button className="atlas-hero-search" type="button" onClick={onSearch}>
          Search studies <ArrowDown size={18} aria-hidden="true" />
        </button>
      </div>
      <div className="atlas-hero-visual" aria-hidden="true">
        <img src={network} alt="" width="520" height="350" />
      </div>
    </section>
  );
}
