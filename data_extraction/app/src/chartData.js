const ignored = /(^|_)(id|accession|name|title|url|uri|path|file|contact|address|email|phone|srr|srx|gsm|biosample|sra|submission|update|status|series|row_count|channel_count|taxid|zip)(_|$)/i;
const priority = /(patholog|diagnos|disease|condition|treatment|group|tissue|source_name|organism|sex|gender|age|stage|instrument|strategy|library|molecule)/i;
const isMissing = v => v == null || (typeof v === 'string' && ['', 'na', 'n/a', 'none', 'null', 'not available', 'unknown'].includes(v.trim().toLowerCase()));

export function buildCharts(samples) {
  if (!Array.isArray(samples) || !samples.length) return [];
  const keys=[...new Set(samples.flatMap(s=>Object.keys(s)))];
  return keys.filter(key=>!ignored.test(key) || /source_name/i.test(key)).map(key=>{
    const values=samples.map(s=>s[key]);
    const valid=values.filter(v=>!isMissing(v));
    if (!valid.length || valid.some(v=>typeof v==='object' || String(v).length>100)) return null;
    const counts=new Map();
    for (const v of valid){const value=String(v).trim();counts.set(value,(counts.get(value)||0)+1)}
    const numeric = valid.every(v => /^-?\d+(?:\.\d+)?$/.test(String(v).trim()));
    if (numeric && counts.size >= 5) {
      const numbers=valid.map(Number), min=Math.min(...numbers), max=Math.max(...numbers);
      const width=(max-min)/5;
      const bins=Array.from({length:5},(_,i)=>({label:`${(min+i*width).toFixed(1)}–${(min+(i+1)*width).toFixed(1)}`,count:0}));
      numbers.forEach(n=>bins[Math.min(4,Math.floor((n-min)/width))].count++);
      return {key,label:key.replace(/^sample_/,'').replace(/_ch\d+$/,'').replace(/_/g,' '),entries:bins,missing:values.length-valid.length,reported:valid.length,distinct:counts.size,priority:priority.test(key)};
    }
    // Identifiers and prose create mostly unique labels and do not form useful distributions.
    if (counts.size>12 || (valid.length>=6 && counts.size>valid.length*.6)) return null;
    const sorted=[...counts].sort((a,b)=>b[1]-a[1]||a[0].localeCompare(b[0]));
    const entries=sorted.slice(0,8).map(([label,count])=>({label,count}));
    if(sorted.length>8) entries.push({label:'Other values',count:sorted.slice(8).reduce((a,b)=>a+b[1],0)});
    return {key, label:key.replace(/^sample_/,'').replace(/_ch\d+$/,'').replace(/_/g,' '), entries, missing:values.length-valid.length, reported:valid.length, distinct:counts.size, priority:priority.test(key)};
  }).filter(Boolean).sort((a,b)=>Number(b.distinct>1)-Number(a.distinct>1)||Number(b.priority)-Number(a.priority)||a.key.localeCompare(b.key)).slice(0,8);
}
