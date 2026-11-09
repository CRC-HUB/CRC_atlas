import React, {useMemo} from 'react';
import { PieChart, Database, FlaskConical, Dna, AlertCircle } from 'lucide-react';
import {overviewStats} from './overviewData';
import {speciesForStudy} from './normalize';
const colors=['#268873','#d29358','#6689b9','#a97ba8','#85a857','#d27d75','#a7b8ae'];

function Donut({items,total,label}){
 let offset=0;
 return <div className="overview-chart" role="img" aria-label={`${label}: ${items.map(x=>`${x.label} ${x.count}`).join(', ')}`}>
  <svg viewBox="0 0 120 120" aria-hidden="true"><circle cx="60" cy="60" r="48" fill="none" stroke="#edf3ef" strokeWidth="17"/>{items.map((item,i)=>{const start=offset;offset+=item.count/total*100;return <circle key={item.label} cx="60" cy="60" r="48" fill="none" stroke={colors[i%colors.length]} strokeWidth="17" pathLength="100" strokeDasharray={`${item.count/total*100} ${100-item.count/total*100}`} strokeDashoffset={-start} transform="rotate(-90 60 60)"/>})}</svg>
  <div className="overview-center"><b>{total.toLocaleString()}</b><span>studies</span></div></div>
}
export default function Overview({studies,error}){
 const charts=useMemo(()=>overviewStats(studies),[studies]);
 const samples=studies.reduce((sum,r)=>sum+(Number(r.sample_count)||0),0);
 const human=studies.filter(s=>speciesForStudy(s).includes('Homo sapiens')).length;
 if(error)return <section className="collection map-message"><AlertCircle size={23}/><b>Unable to load collection</b><span>{error}</span></section>;
 if(!studies.length)return <section className="collection map-message">Loading collection overview…</section>;
 return <><div className="heading map-page-heading"><div><div className="eyebrow"><span/> COLLECTION INSIGHTS <i/> GEO SNAPSHOT</div><h1>Metadata overview<span>.</span></h1><p>A closer look at the studies in your colorectal cancer collection.</p></div></div>
 <div className="metrics"><div className="metric"><div className="metric-top"><span>TOTAL STUDIES</span><Database size={18}/></div><strong>{studies.length.toLocaleString()}</strong><small>In the saved collection</small></div><div className="metric"><div className="metric-top"><span>TOTAL SAMPLES</span><FlaskConical size={18}/></div><strong>{samples.toLocaleString()}</strong><small>Reported across studies</small></div><div className="metric"><div className="metric-top"><span>HUMAN STUDIES</span><Dna size={18}/></div><strong>{human.toLocaleString()}</strong><small>Includes mixed-species studies</small></div></div>
 <div className="overview-intro"><div><div className="section-kicker">AT A GLANCE</div><h2>Explore the collection</h2><p>Each chart counts studies, not individual samples. The legend shows the count and share for each category.</p></div><div className="section-icon"><PieChart size={19}/></div></div>
 <div className="overview-grid">{charts.map(chart=><section className="overview-card" key={chart.key}><div className="overview-card-heading"><div><h3>{chart.title}</h3><p>{chart.subtitle}</p></div><span>STUDIES</span></div><div className="overview-card-body"><Donut items={chart.items} total={studies.length} label={chart.title}/><ul className="overview-legend">{chart.items.map((item,i)=><li key={item.label}><i style={{background:colors[i%colors.length]}}/><span title={item.label}>{item.label}</span><b>{item.count.toLocaleString()}</b><small>{(item.count/studies.length*100).toFixed(1)}%</small></li>)}</ul></div></section>)}</div>
 <div className="overview-note"><b>How to read this overview</b><p>Each study appears once in each chart. Studies with multiple reported species or experiment types have their own category. Missing data are shown as “Not reported.” Small categories may be combined. The Homo sapiens filter includes records labeled only “Homo” by project convention. Experiment types come from GEO series records. Instrument models are available in the live sample table when reported.</p></div></>;
}
