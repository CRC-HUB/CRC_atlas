import {speciesForStudy, strategiesForStudy} from './normalize';
import type {Study} from './types';

const normalize = (s: string) => s.trim();
const isMissing = (s: string) => !s || /^(unknown|none|null|n\/a|not available)$/i.test(s);

function bucket(items: string[], max=5) {
  const counts=new Map<string, number>();
  for(const item of items) counts.set(item,(counts.get(item)||0)+1);
  const sorted=[...counts].sort((a,b)=>b[1]-a[1]||a[0].localeCompare(b[0]));
  if(sorted.length<=max+1)return sorted.map(([label,count])=>({label,count}));
  return [...sorted.slice(0,max).map(([label,count])=>({label,count})),{label:'Other categories',count:sorted.slice(max).reduce((sum,[,n])=>sum+n,0)}];
}
function speciesGroup(r: Study){
  const items=speciesForStudy(r);
  if(!items.length)return 'Not reported';
  if(items.length>1)return 'Multiple species';
  return items[0];
}
function strategyGroup(r: Study){
  const items=strategiesForStudy(r).map(normalize).filter(x=>!isMissing(x));
  const names=[...new Map(items.map(x=>[x.toLowerCase(),x.toLowerCase()==='other'?'Other / unspecified':x])).values()];
  if(!names.length)return 'Not reported';
  if(names.length>1)return 'Multiple reported types';
  return names[0];
}
function instrumentGroup(r: Study){
  const names=[...new Map(Object.keys(r.sample_instrument_model?.values||{}).map(normalize).filter(x=>!isMissing(x)).map(x=>[x.toLowerCase(),x])).values()];
  if(!names.length)return 'Not reported';
  if(names.length>1)return 'Multiple instruments';
  return names[0];
}
function sizeGroup(r: Study){
  const raw=String(r.sample_count??'').trim();if(!raw)return 'Not reported';
  const n=Number(raw);if(!Number.isFinite(n)||n<0)return 'Not reported';
  return n<10?'Fewer than 10':n<50?'10–49':n<100?'50–99':'100 or more';
}
export function overviewStats(studies: Study[]){
 const instruments = studies.map(instrumentGroup);
 return [
  {key:'species',title:'Species',subtitle:'Studies by reported organism',items:bucket(studies.map(speciesGroup))},
  {key:'strategy',title:'Experimental type',subtitle:'Experiment types reported by GEO',items:bucket(studies.map(strategyGroup))},
  ...(instruments.some(value => value !== 'Not reported')
    ? [{key:'instrument',title:'Sequencing instrument',subtitle:'Studies by reported instrument model',items:bucket(instruments)}]
    : []),
  {key:'size',title:'Study size',subtitle:'Studies by number of samples',items:bucket(studies.map(sizeGroup))},
 ];
}

