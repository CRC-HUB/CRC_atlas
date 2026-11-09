import React, {useEffect, useState} from 'react';

export default function FileReview({accessions, onClose}) {
 const [results,setResults]=useState({});
 useEffect(()=>{
  const ctrl=new AbortController();
  accessions.forEach(async id=>{
   try {
    const response=await fetch(`/api/studies/${encodeURIComponent(id)}/files`,{signal:ctrl.signal});
    const body=await response.json();
    if(!response.ok)throw Error(body.error || 'Lookup failed');
    setResults(old=>({...old,[id]:body}));
   } catch(e) {if(e.name!=='AbortError')setResults(old=>({...old,[id]:{error:e.message}}));}
  });
  return ()=>ctrl.abort();
 },[accessions]);
 return <div className="overlay" onMouseDown={e=>{if(e.target===e.currentTarget)onClose()}}><div className="drawer file-review" role="dialog" aria-modal="true" aria-label="Review GEO files">
  <div className="drawer-top"><div><div className="section-kicker">GEO DATA FILES</div><h2>Review files</h2></div><button className="close" onClick={onClose} aria-label="Close file review">×</button></div>
  <p>Download the files you need using the links below. Files are provided by GEO and may be large.</p>
  <p>Series matrices can contain GEO sample characteristics and, for some studies, expression values. Check the reported fields and match sample identifiers to your data.</p>
  <p>“Possible count file” is based on the filename only. Check whether data are raw counts, normalized counts, TPM, or another format before analysis. Raw sequencing reads are often in SRA.</p>
  {accessions.map(id=>{const result=results[id];return <section className="file-study" key={id}><h3>{id}</h3>{!result?<p>Loading GEO files…</p>:result.error?<p role="alert">{result.error}</p>:<><h4>Series matrices</h4>{result.matrix_error?<p role="alert">{result.matrix_error}</p>:!result.matrices?.length?<p>No series matrix files were found.</p>:<ul className="file-list">{result.matrices.map(file=><li key={file.url}><div><strong>{file.filename}</strong><small>Series matrix · {file.accession} · May contain sample metadata</small></div><a href={file.url} target="_blank" rel="noreferrer">Download</a></li>)}</ul>}<h4>Supplementary files</h4>{!result.files.length?<p>No supplementary files were found in GEO metadata.</p>:<ul className="file-list">{result.files.map((file,i)=><li key={i}><div><strong>{file.filename || 'Unnamed file'}</strong><small>{file.level} · {file.accession}{file.count_candidate?' · Possible count file':''}</small></div>{file.issue?<span>Unsupported link</span>:<a href={file.url} target="_blank" rel="noreferrer">Download</a>}</li>)}</ul>}{result.relations?.length>0&&<details><summary>Related records</summary>{result.relations.map((r,i)=><p key={i}>{r}</p>)}</details>}</>}</section>})}
 </div></div>;
}
