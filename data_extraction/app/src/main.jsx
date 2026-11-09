import React, { useEffect, useMemo, useState, useRef } from 'react';
import { createRoot } from 'react-dom/client';
import { Search, Database, FlaskConical, ChevronDown, ArrowUpRight, X, Microscope, FileText, Dna, AlertCircle, LoaderCircle, ChevronLeft, ChevronRight, ExternalLink, ListFilter, RefreshCw } from 'lucide-react';
import './style.css';
import SimilarityMap from './SimilarityMap';
import StudyPage from './StudyPage';
import Overview from './Overview';
import FileReview from './FileReview';
import LandingHero from './LandingHero';
import {speciesForStudy, strategiesForStudy, titleForStudy as title} from './normalize';

const species = speciesForStudy;
const strategies = strategiesForStudy;
const fmt = (x) => x === null || x === undefined ? '—' : typeof x === 'object' ? JSON.stringify(x) : String(x);

function App() {
 const [view,setView]=useState('collection');
 const [chosen,setChosen]=useState([]),[review,setReview]=useState(null);
 const requestId=useRef(0);
 const searchInput=useRef(null);
 const [fullPage,setFullPage]=useState(false),[graph,setGraph]=useState(null),[graphError,setGraphError]=useState('');
 const [data,setData]=useState([]),[loadError,setLoadError]=useState(''),[search,setSearch]=useState(''),[organism,setOrganism]=useState('All species'),[strategy,setStrategy]=useState('All experiment types'),[page,setPage]=useState(1),[selected,setSelected]=useState(null),[samples,setSamples]=useState([]),[loading,setLoading]=useState(false),[error,setError]=useState(''),[tableSearch,setTableSearch]=useState('');
 const [minSamples,setMinSamples]=useState('');
 const [maxSamples,setMaxSamples]=useState('');
 useEffect(()=>{fetch('/api/studies').then(r=>{if(!r.ok)throw Error('Could not load the study collection');return r.json()}).then(setData).catch(e=>setLoadError(e.message))},[]);
 useEffect(()=>{if(!selected || graph || graphError)return;const ctrl=new AbortController();fetch('/api/similarity',{signal:ctrl.signal}).then(async r=>{const body=await r.json();if(!r.ok)throw Error(body.error||'Unable to load similarity data');return body}).then(setGraph).catch(e=>{if(e.name!=='AbortError')setGraphError(e.message)});return()=>ctrl.abort()},[selected,graph,graphError]);
 const organismOptions=useMemo(()=>[...new Set(data.flatMap(species))].sort(),[data]);
 const strategyOptions=useMemo(()=>[...new Set(data.flatMap(strategies))].sort((a,b)=>a.localeCompare(b)),[data]);
 const hasSampleFilter = minSamples !== '' || maxSamples !== '';
 const minimum = minSamples === '' ? 0 : Number(minSamples);
 const maximum = maxSamples === '' ? Infinity : Number(maxSamples);
 const invalidBound = [minSamples, maxSamples].some(value => value !== '' && (!/^\d+$/.test(value) || !Number.isSafeInteger(Number(value))));
 const sampleRangeError = invalidBound ? 'Enter a whole number of samples, zero or higher.'
  : minimum > maximum ? 'The minimum sample count must be at most the maximum.' : '';
 const filtered=useMemo(()=>{
  if (sampleRangeError) return [];
  const q=search.toLowerCase().trim();
  return data.filter(r=>{
   if (hasSampleFilter) {
    const reported=String(r.sample_count ?? '').trim();
    if (!/^\d+$/.test(reported) || Number(reported)<minimum || Number(reported)>maximum) return false;
   }
   return (!q||[r.gse,title(r),...species(r),...strategies(r)].join(' ').toLowerCase().includes(q))
    && (organism==='All species'||species(r).includes(organism))
    && (strategy==='All experiment types'||strategies(r).includes(strategy));
  });
 },[data,search,organism,strategy,hasSampleFilter,minimum,maximum,sampleRangeError]);
 useEffect(()=>setPage(1),[search,organism,strategy,minSamples,maxSamples]);
 const pages=Math.max(1,Math.ceil(filtered.length/10));
 const human=data.filter(r=>species(r).some(s=>s.toLowerCase()==='homo sapiens')).length;
 const totalSamples=data.reduce((n,r)=>n+(Number(r.sample_count)||0),0);
 function focusStudySearch() {
  const input = searchInput.current;
  input.focus({ preventScroll: true });
  const reduceMotion = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  input.scrollIntoView({ behavior: reduceMotion ? 'instant' : 'smooth', block: 'center' });
 }
 async function openStudy(r){const id=++requestId.current;setSelected(r);setSamples([]);setError('');setLoading(true);setTableSearch('');try {let response=await fetch(`/api/studies/${encodeURIComponent(r.gse)}/samples?tag=${encodeURIComponent(r.tag||'default')}`);let json=await response.json();if(!response.ok)throw Error(json.error||'Request failed');if(id===requestId.current)setSamples(json.samples)}catch(e){if(id===requestId.current)setError(e.message)}finally{if(id===requestId.current)setLoading(false)}}
 useEffect(()=>{
  if(!data.length)return;
  function restorePage(){
   const match=window.location.hash.match(/^#\/study\/(GSE\d+)$/i);
   if(match){const record=data.find(r=>r.gse.toUpperCase()===match[1].toUpperCase());if(record){setFullPage(true);openStudy(record);return}}
   ++requestId.current;setFullPage(false);setSelected(null);
  }
  window.addEventListener('popstate',restorePage);
  if(window.location.hash.match(/^#\/study\/GSE\d+$/i))restorePage();
  return()=>window.removeEventListener('popstate',restorePage);
 },[data]);
 function showStudyPage(record, fetchStudy=false){
  window.history.pushState({studyPage:true},'',`#/study/${encodeURIComponent(record.gse)}`);
  setFullPage(true);if(fetchStudy)openStudy(record);window.scrollTo(0,0);
 }
 function backFromStudy(){
  if(window.history.state?.studyPage)window.history.back();
  else{window.history.replaceState(null,'',window.location.pathname+window.location.search);++requestId.current;setFullPage(false);setSelected(null)}
 }
 useEffect(()=>{if(!selected || fullPage)return;const fn=e=>{if(e.key==='Escape')setSelected(null)};window.addEventListener('keydown',fn);return()=>window.removeEventListener('keydown',fn)},[selected,fullPage]);
 const columns=useMemo(()=>[...new Set(samples.flatMap(s=>Object.keys(s)))],[samples]);
 const visibleSamples=useMemo(()=>samples.filter(s=>JSON.stringify(s).toLowerCase().includes(tableSearch.toLowerCase())),[samples,tableSearch]);
 const related=useMemo(()=>!selected||!graph?[]:graph.edges.filter(e=>e.source===selected.gse||e.target===selected.gse).map(e=>({...e,id:e.source===selected.gse?e.target:e.source})).sort((a,b)=>b.similarity-a.similarity),[selected,graph]);
 const studiesById=useMemo(()=>new Map(data.map(s=>[s.gse,s])),[data]);
 if(fullPage && selected)return <StudyPage study={selected} samples={samples} loading={loading} error={error} tableSearch={tableSearch} setTableSearch={setTableSearch} onBack={backFromStudy} onRefresh={()=>openStudy(selected)} onOpenStudy={record=>showStudyPage(record,true)} studies={data} graph={graph} graphError={graphError}/>;
 return <><div className="shell"><aside className="sidebar"><div className="brand"><div className="brandmark"><Dna size={22}/></div><div><strong>CRC Study Atlas</strong><span>RESEARCH WORKSPACE</span></div></div><div className="side-label">WORKSPACE</div><button className={view==='collection'?'nav-active':'nav-item'} onClick={()=>setView('collection')}><Database size={17}/> Study collection <span>{data.length}</span></button><button className={view==='map'?'nav-active':'nav-item'} onClick={()=>setView('map')}><Dna size={17}/> Similarity map</button><button className={view==='overview'?'nav-active':'nav-item'} onClick={()=>setView('overview')}><FlaskConical size={17}/> Metadata overview</button><div className="side-note"><div className="note-icon"><Microscope size={18}/></div><strong>Your research, organized.</strong><p>Explore colorectal cancer studies and their sample metadata in one place.</p></div><div className="side-footer"><span className="status-dot"/> Local collection <small>PEPHub · GEO</small></div></aside>
 <main className="main"><header className="topbar"><div className="breadcrumb">Workspace <span>/</span> <b>{view==='map'?'Similarity map':view==='overview'?'Metadata overview':'Study collection'}</b></div><div className="mobile-nav"><button className={view==='collection'?'mobile-active':''} onClick={()=>setView('collection')}>Studies</button><button className={view==='map'?'mobile-active':''} onClick={()=>setView('map')}>Map</button><button className={view==='overview'?'mobile-active':''} onClick={()=>setView('overview')}>Overview</button></div><div className="top-right"><span className="status-dot"/> Collection loaded <div className="avatar">CR</div></div></header>
 <div className="content">{view==='overview' ? <Overview studies={data} error={loadError}/> : view==='map' ? <><div className="heading map-page-heading"><div><div className="eyebrow"><span/> DATA EXPLORER <i/> STUDY NETWORK</div><h1>Similarity map<span>.</span></h1><p>Discover connections across your study collection.</p></div></div><SimilarityMap studies={data} onOpenStudy={openStudy}/></> : <><LandingHero onSearch={focusStudySearch}/>
 <div className="metrics"><div className="metric"><div className="metric-top"><span>TOTAL STUDIES</span><Database size={18}/></div><strong>{data.length.toLocaleString()}</strong><small>Curated in this collection</small></div><div className="metric"><div className="metric-top"><span>TOTAL SAMPLES</span><FlaskConical size={18}/></div><strong>{totalSamples.toLocaleString()}</strong><small>Across collected studies</small></div><div className="metric"><div className="metric-top"><span>HUMAN STUDIES</span><Dna size={18}/></div><strong>{human.toLocaleString()}</strong><small>Containing Homo sapiens</small></div></div>
 <section className="collection"><div className="file-toolbar"><span>{chosen.length} {chosen.length===1?'study':'studies'} selected</span><button disabled={!chosen.length} onClick={()=>setReview([...chosen])}>Review GEO files</button><button disabled={!chosen.length} onClick={()=>setChosen([])}>Clear selection</button></div><div className="section-head"><div><div className="section-kicker">THE COLLECTION</div><h2>Explore studies <span>{filtered.length}</span></h2><p>Search and filter the studies in your local collection.</p></div><div className="section-icon"><ListFilter size={19}/></div></div>
 <div className="filters study-search-target"><label className="search"><Search size={17}/><input ref={searchInput} value={search} onChange={e=>setSearch(e.target.value)} placeholder="Search by accession, title, or keyword..." aria-label="Search studies"/><kbd>⌕</kbd></label><label className="select"><span>SPECIES</span><select value={organism} onChange={e=>setOrganism(e.target.value)}><option>All species</option>{organismOptions.map(v=><option key={v}>{v}</option>)}</select><ChevronDown size={14}/></label><label className="select"><span>EXPERIMENT TYPE</span><select value={strategy} onChange={e=>setStrategy(e.target.value)}><option>All experiment types</option>{strategyOptions.map(v=><option key={v}>{v}</option>)}</select><ChevronDown size={14}/></label>
 <label className="select sample-bound"><span>MIN SAMPLES</span><input type="number" min="0" step="1" placeholder="Any" aria-label="Minimum samples" aria-invalid={Boolean(sampleRangeError)} aria-describedby={sampleRangeError ? 'sample-range-error' : undefined} value={minSamples} onChange={e=>setMinSamples(e.target.value)}/></label>
 <label className="select sample-bound"><span>MAX SAMPLES</span><input type="number" min="0" step="1" placeholder="Any" aria-label="Maximum samples" aria-invalid={Boolean(sampleRangeError)} aria-describedby={sampleRangeError ? 'sample-range-error' : undefined} value={maxSamples} onChange={e=>setMaxSamples(e.target.value)}/></label>
 {(search||organism!=='All species'||strategy!=='All experiment types'||hasSampleFilter)&&<button className="clear" onClick={()=>{setSearch('');setOrganism('All species');setStrategy('All experiment types');setMinSamples('');setMaxSamples('')}}>Clear</button>}</div>
 {loadError?<div className="empty"><AlertCircle size={24}/><b>Unable to load collection</b><span>{loadError}</span></div>:<><div className="table-wrap"><table className="study-table"><thead><tr><th>SELECT</th><th>STUDY <span>↕</span></th><th>SPECIES</th><th>EXPERIMENT TYPE</th><th>SAMPLES</th><th></th></tr></thead><tbody>{filtered.slice((page-1)*10,page*10).map(r=><tr key={r.gse} onClick={()=>openStudy(r)} tabIndex="0" onKeyDown={e=>{if(e.key==='Enter')openStudy(r)}}><td onClick={e=>e.stopPropagation()} onKeyDown={e=>e.stopPropagation()}><input type="checkbox" aria-label={'Select '+r.gse} checked={chosen.includes(r.gse)} onChange={e=>setChosen(old=>e.target.checked?[...old,r.gse]:old.filter(id=>id!==r.gse))}/></td><td><div className="study-cell"><div className="study-icon"><FileText size={18}/></div><div><div className="accession">{r.gse} <ArrowUpRight size={13}/></div><div className="study-title">{title(r)}</div></div></div></td><td><div className="species">{species(r).length?species(r).map(v=><span key={v}><i/> {v}</span>):'Not reported'}</div></td><td><div className="badges">{strategies(r).length?strategies(r).slice(0,2).map(v=><span className="badge" key={v}>{v}</span>):<span className="muted">Not reported</span>}{strategies(r).length>2&&<span className="badge muted">+{strategies(r).length-2}</span>}</div></td><td><span className="sample-number">{r.sample_count||'—'}</span></td><td><button className="row-arrow" aria-label={'Open '+r.gse}><ArrowUpRight size={17}/></button></td></tr>)}</tbody></table>{sampleRangeError?<div className="empty" id="sample-range-error" role="status"><AlertCircle size={24}/><b>{sampleRangeError}</b></div>:!filtered.length&&<div className="empty"><Search size={24}/><b>No studies found</b><span>Try a different search or filter.</span></div>}</div><div className="pagination"><span>Showing <b>{filtered.length?(page-1)*10+1:0}–{Math.min(page*10,filtered.length)}</b> of <b>{filtered.length}</b> studies</span><div><button disabled={page===1} onClick={()=>setPage(page-1)} aria-label="Previous page"><ChevronLeft size={16}/></button><span className="page-number">{page}</span><span className="of">of {pages}</span><button disabled={page>=pages} onClick={()=>setPage(page+1)} aria-label="Next page"><ChevronRight size={16}/></button></div></div></>}
 </section></>}<footer><span>CRC STUDY ATLAS <i>·</i> RESEARCH WORKSPACE</span><span>Study collection sourced from NCBI GEO</span></footer></div></main></div>
 {review&&<FileReview accessions={review} onClose={()=>setReview(null)}/>}
 {selected&&<div className="overlay" onMouseDown={e=>{if(e.target===e.currentTarget)setSelected(null)}}><div className="drawer" role="dialog" aria-modal="true" aria-label={'Study '+selected.gse}><div className="drawer-top"><div><div className="section-kicker">STUDY DETAILS</div><h2>{selected.gse}</h2></div><button className="close" onClick={()=>setSelected(null)} aria-label="Close study details"><X size={20}/></button></div><h3>{title(selected)}</h3><div className="detail-meta"><div><span>SPECIES</span><b>{species(selected).join(', ')||'Not reported'}</b></div><div><span>COLLECTED SAMPLES</span><b>{selected.sample_count||'Not reported'}</b></div></div><div className="detail-block"><span>GEO SERIES METADATA</span><p><b>Experiment type:</b> {strategies(selected).join(', ')||'Not reported'}</p><p><b>Release status:</b> {selected.geo_release_status||'Not reported'}</p>{selected.geo_overall_design&&<details><summary>Overall design</summary><p style={{whiteSpace:'pre-line'}}>{selected.geo_overall_design}</p></details>}</div><button className="visualize-button" onClick={()=>showStudyPage(selected)}>Visualize sample metadata <ArrowUpRight size={15}/></button><a className="geo-link" target="_blank" rel="noreferrer" href={`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${selected.gse}`}>View GEO record <ExternalLink size={14}/></a><div className="detail-section"><div><div className="section-kicker">LIVE SAMPLE DATA</div><h2>Sample metadata</h2><p>Full sample table, retrieved when you open this study.</p></div><button className="refresh" onClick={()=>openStudy(selected)}><RefreshCw size={15}/> Refresh</button></div>{loading?<div className="empty"><LoaderCircle className="spin" size={23}/><b>Loading sample table</b><span>Connecting to the metadata source…</span></div>:error?<div className="error"><AlertCircle size={19}/><div><b>Couldn’t load the sample table</b><p>{error}</p><span>Check your connection or try again.</span></div></div>:<><label className="search detail-search"><Search size={17}/><input value={tableSearch} onChange={e=>setTableSearch(e.target.value)} placeholder="Search sample metadata" aria-label="Search sample metadata"/></label><div className="sample-count">{visibleSamples.length} of {samples.length} samples · {columns.length} fields</div><div className="sample-table-wrap"><table className="sample-table"><thead><tr>{columns.map(c=><th key={c}>{c}</th>)}</tr></thead><tbody>{visibleSamples.map((s,i)=><tr key={i}>{columns.map(c=><td key={c}>{fmt(s[c])}</td>)}</tr>)}</tbody></table>{!samples.length&&<div className="empty">No sample records were returned.</div>}</div></>}<div className="drawer-related"><div className="section-kicker">DISCOVER CONNECTIONS</div><h2>Explore more similar records</h2><p>Based on shared words, not confirmed biological similarity.</p>{graphError?<p>Similarity data could not be loaded.</p>:!graph?<p>Loading similar records…</p>:related.length?<div className="neighbor-list">{related.map(e=><button key={e.id} disabled={!studiesById.has(e.id)} onClick={()=>openStudy(studiesById.get(e.id))}><div><b>{e.id}</b><strong>{e.similarity.toFixed(2)}</strong></div><span>{e.shared_terms}</span></button>)}</div>:<p>No qualifying connections for this study.</p>}</div></div></div>}
 </>;
}

createRoot(document.getElementById('root')).render(<App/>);
