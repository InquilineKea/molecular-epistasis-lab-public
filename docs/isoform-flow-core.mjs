import {finite,endpoints,groupEdges,branchShares} from './splice-flow-core.mjs';
const valid=v=>finite(v)&&v>=0;
export function pathEdges(exons,strand){
 if(!Array.isArray(exons)||!exons.length||!['+','-'].includes(strand))return null;
 if(exons.some(e=>!Array.isArray(e)||e.length!==2||!e.every(Number.isFinite)||e[1]<=e[0]))return null;
 const steps=[];
 for(let i=1;i<exons.length;i++){
  let a=exons[i-1],b=exons[i];
  if(strand==='+'?a[1]>=b[0]:b[1]>=a[0])return null;
  const donor=strand==='+'?a[1]:a[0],acceptor=strand==='+'?b[0]:b[1];
  steps.push({from:i-1,to:i,donor,acceptor,start:Math.min(donor,acceptor),end:Math.max(donor,acceptor)});
 }
 return steps;
}
export function validateRoute(route,graph,strand){
 const exons=route.altExons,steps=pathEdges(exons,strand);if(!steps)return {valid:false,reason:'Reference reconstruction has absent or non-forward exon intervals.'};
 const declared=new Set(route.edgeIndices??[]),hits=new Set();
 const result=steps.map(p=>{
  const indexes=graph.edges.flatMap((e,i)=>e.start===p.start&&e.end===p.end?[i]:[]);
  if(indexes.length>1)return {...p,index:null,ambiguous:true,declared:false};
  let index=indexes[0]??null,isDeclared=declared.has(index);if(isDeclared)hits.add(index);
  return {...p,index,declared:isDeclared,ambiguous:false};
 });
 if(!declared.size||[...declared].some(i=>!Number.isInteger(i)||!hits.has(i)))return {valid:false,reason:'The declared route-specific junction endpoints do not all map to the reconstructed exon path.'};
 return {valid:true,exons,steps:result,declared:[...declared],missingArchive:result.filter(x=>x.index===null).length};
}
export function localGroup(graph,index,strand,role,states,mode='returned'){
 const e=graph.edges[index];if(!e)return null;
 let at=endpoints(e,strand)[role],group=groupEdges(graph.edges,strand,role,at),ss=branchShares(group,states,mode);
 return {role,anchor:at,group,index,states:ss};
}
export function localShares(graph,index,strand,states,mode='returned'){
 let donor=localGroup(graph,index,strand,'donor',states,mode),acceptor=localGroup(graph,index,strand,'acceptor',states,mode);
 if(!donor||!acceptor)return null;
 return states.map((state,i)=>({state,value:valid(graph.edges[index].values[state])?graph.edges[index].values[state]:null,donor:donor.states[i].shares.get(index)??null,acceptor:acceptor.states[i].shares.get(index)??null,donorData:donor.states[i],acceptorData:acceptor.states[i]}));
}
export function frechet(a,b){
 if(!valid(a)||!valid(b)||a>1||b>1)return null;
 return {low:Math.max(0,a+b-1),high:Math.min(a,b)};
}
export const completeGroup=(x)=>!!x&&x.union>0&&x.returned===x.union&&x.excluded===0&&x.sum>0;
export function conditionalCeiling(graph,path,strand,state){
 if(!path?.valid)return {available:false,reason:'Path not validated.'};
 const step=path.steps.find(s=>s.declared);
 if(!step||step.index===null)return {available:false,reason:'No anchored route-specific junction.'};
 const x=localGroup(graph,step.index,strand,'donor',[state]),d=x.states[0],p=d.shares.get(step.index);
 if(!completeGroup(d)||!valid(p))return {available:false,reason:'A complete positive archived outgoing denominator is not available at the route entry donor.',step,returned:d.returned,total:d.union};
 return {available:true,step,low:0,high:p,returned:d.returned,total:d.union,conditional:true,assumption:'If junction scores behave as relative counts within the complete outgoing group, every molecule realizing the entire compatible route must take its first route-specific junction. Among molecules leaving that donor the fraction is at most that share, and may be zero; global isoform frequency is not identified.'};
}
export function pairedOverlap(graph,path,strand,state,relativeTolerance=1e-6){
 if(!path?.valid)return [];
 const rs=[];
 for(let i=1;i<path.steps.length;i++){
  let e=path.steps[i-1],f=path.steps[i];if(!e.declared||!f.declared)continue;
  const inc=localGroup(graph,e.index,strand,'acceptor',[state]).states[0],out=localGroup(graph,f.index,strand,'donor',[state]).states[0],a=inc.shares.get(e.index),b=out.shares.get(f.index);
  let base={incoming:e,outgoing:f,exon:path.exons[i],inc,out,a,b};
  if(!completeGroup(inc)||!completeGroup(out)||!valid(a)||!valid(b)){rs.push({...base,available:false,reason:'Incomplete/sparse or zero incoming or outgoing archived group.'});continue;}
  const rel=Math.abs(inc.sum-out.sum)/Math.max(inc.sum,out.sum,Number.MIN_VALUE);
  if(rel>relativeTolerance){rs.push({...base,available:false,relativeDifference:rel,reason:'Native incoming and outgoing sums disagree; a shared conserved exon-visit count pool is not established.'});continue;}
  // Matching sums are necessary but not sufficient. No exact common molecule pool observed.
  rs.push({...base,relativeDifference:rel,available:true,...frechet(a,b),assumption:'Only under a hypothetical same-exon molecule-visit pool, complete comparable count marginals, and no alternative boundary/start/end/retention contributions; matching sums alone do not verify these assumptions. Conditional on such visits, not a full-gene isoform percentage.'});
 }
 return rs;
}
