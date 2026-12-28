// Public, measured reporter construct analysis only. No private variants or model output.
import {delta,gridFor,logOdds} from './public-reference-core.mjs';
export const sign=(v,margin=0)=>v>margin?1:v< -margin?-1:0;
export const mean=xs=>xs.length?xs.reduce((a,b)=>a+b,0)/xs.length:null;
export const fmt=(x,d=2)=>Number.isFinite(x)?x.toFixed(d):'—';
export const signed=(x,d=2)=>Number.isFinite(x)?(x>0?'+':'')+x.toFixed(d):'—';
// Worst-case contrast error for independent arbitrary corner perturbations ±epsilon is 4 epsilon.
// Classification requires the entire interval to clear the chosen minimum effect threshold.
export function face(y,{epsilon=0,threshold=0,scale='psi'}={}){
 if(y.length!==4||y.some(v=>!Number.isFinite(v))||epsilon<0||threshold<0)throw Error('Expected four finite corners and nonnegative tolerances');
 const j=delta(y),edges=[y[1]-y[0],y[2]-y[0],y[3]-y[2],y[3]-y[1]];
 const boundedSign=sign(j,threshold+4*epsilon),edgeSigns=edges.map(v=>sign(v,threshold+2*epsilon));
 const reverses=(a,b)=>edgeSigns[a]*edgeSigns[b]===-1,fa=reverses(0,2),fb=reverses(1,3);
 const kind=fa&&fb?'reciprocal sign epistasis':fa||fb?'sign epistasis':edges.every((v,i)=>edgeSigns[i]!==0)?'no sign reversal detected':'ambiguous edge signs';
 let buffering=null;if(edgeSigns[0]===-1&&edgeSigns[1]===-1&&boundedSign===1)buffering='buffered loss';
 if(edgeSigns[0]===1&&edgeSigns[1]===1&&boundedSign===-1)buffering='buffered gain';
 if(edgeSigns[0]===-1&&edgeSigns[1]===-1&&boundedSign===-1)buffering='amplified loss';
 if(edgeSigns[0]===1&&edgeSigns[1]===1&&boundedSign===1)buffering='amplified gain';
 return {y,j,edges,sign:boundedSign,edgeSigns,kind,buffering,interval:[j-4*epsilon,j+4*epsilon],logJ:scale==='psi'?delta(y.map(logOdds)):null,accessibleUp:(edgeSigns[0]===1&&edgeSigns[3]===1?1:0)+(edgeSigns[1]===1&&edgeSigns[2]===1?1:0),accessibleDown:(edgeSigns[0]===-1&&edgeSigns[3]===-1?1:0)+(edgeSigns[1]===-1&&edgeSigns[2]===-1?1:0)};
}
export function fasPairs(data){const out=[];for(let a=0;a<data.alleles.length;a++)for(let b=a+1;b<data.alleles.length;b++)for(let x=1;x<=data.alleles[a].length;x++)for(let z=1;z<=data.alleles[b].length;z++)out.push([[a,x],[b,z]]);return out}
export const pairID=p=>p.map(x=>x.join(':')).join(',');
export function fasFaces(data,axes,opts={}){
 const active=new Set(axes.map(a=>a[0])),rows=[];
 for(const key of Object.keys(data.records)){
  const bg=key.split('').map(Number);if([...active].some(i=>bg[i]!==0))continue;
  const r=gridFor(data,axes,bg,0),y=r.map(x=>x.y);
  const accepted=opts.quality===false||r.every(x=>Number.isFinite(x.sd)&&x.sd<10&&x.y>=0&&x.y<=100);
  if(!accepted)continue;
  rows.push({key,bg,records:r,...face(y,opts)});
 }
 return rows;
}
function components(keys,adj){
 let unseen=new Set(keys),out=[];while(unseen.size){let seed=unseen.values().next().value;unseen.delete(seed);let size=0,queue=[seed];while(queue.length){const a=queue.pop();size++;for(const b of adj.get(a)||[])if(unseen.delete(b))queue.push(b)}out.push(size)}return out.sort((a,b)=>b-a);
}
export function backgroundGraph(data,axes,rows){
 const active=new Set(axes.map(a=>a[0])),by=new Map(rows.map(r=>[r.key,r])),adj=new Map(rows.map(r=>[r.key,[]])),edges=[];
 for(const row of rows)for(let i=0;i<row.bg.length;i++)if(!active.has(i)){
  for(let next=row.bg[i]+1;next<=data.alleles[i].length;next++){
   const bg=[...row.bg];bg[i]=next;const k=bg.join(''),r=by.get(k);if(!r)continue;
   const change=r.j-row.j;edges.push({a:row.key,b:k,site:i,from:row.bg[i],to:next,j0:row.j,j1:r.j,change,switch:row.sign*r.sign===-1});adj.get(row.key).push(k);adj.get(k).push(row.key)
  }
 }
 const total=rows.length,counts={positive:rows.filter(r=>r.sign===1).length,negative:rows.filter(r=>r.sign===-1).length,ambiguous:rows.filter(r=>r.sign===0).length};
 return {total,...counts,edges,switches:edges.filter(e=>e.switch),components:components(rows.map(r=>r.key),adj),positiveComponents:components(rows.filter(r=>r.sign===1).map(r=>r.key),adj),negativeComponents:components(rows.filter(r=>r.sign===-1).map(r=>r.key),adj),topEdges:[...edges].sort((a,b)=>Math.abs(b.change)-Math.abs(a.change)).slice(0,30),reciprocal:rows.filter(r=>r.kind==='reciprocal sign epistasis').length,reversal:rows.filter(r=>r.kind==='sign epistasis').length,min:total?Math.min(...rows.map(r=>r.j)):null,max:total?Math.max(...rows.map(r=>r.j)):null};
}
export function rankFas(data,opts){return fasPairs(data).map(axes=>{let rows=fasFaces(data,axes,opts),g=backgroundGraph(data,axes,rows);return {axes,total:g.total,positive:g.positive,negative:g.negative,switches:g.switches.length,edges:g.edges.length,reciprocal:g.reciprocal,reversal:g.reversal,range:(g.max??0)-(g.min??0)}}).sort((a,b)=>b.switches-a.switches||b.range-a.range)}
export function compassRows(data,{gene='',minReads=100,minCells=2,epsilon=0,threshold=0}={}){
 let out=[];for(let index=0;index<data.faces.length;index++){
  let raw=data.faces[index];if(gene&&raw[0]!==gene)continue;
  let cells=raw[9].map(r=>r&&r.slice(4).every(n=>n>=minReads)?{...face(r.slice(0,4),{epsilon,threshold}),counts:r.slice(4)}:null);
  let eligible=cells.filter(Boolean);if(eligible.length<minCells)continue;
  let plus=eligible.filter(v=>v.sign===1).length,minus=eligible.filter(v=>v.sign===-1).length,ambiguous=eligible.length-plus-minus;
  let js=eligible.map(v=>v.j),range=Math.max(...js)-Math.min(...js);
  let classification=plus&&minus?'switching':!ambiguous&&plus?'positive in all':!ambiguous&&minus?'negative in all':'unresolved';
  out.push({raw,index,cells,plus,minus,ambiguous,classification,range,n:eligible.length,signReversalContexts:eligible.filter(c=>c.kind==='sign epistasis'||c.kind==='reciprocal sign epistasis').length});
 }
 return out;
}
export function crossCellMatrix(rows,n){
 return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
  const both=rows.filter(r=>r.cells[i]&&r.cells[j]);let switches=0,same=0,indeterminate=0,deltaAbs=0;
  for(const r of both){const a=r.cells[i],b=r.cells[j];if(!a.sign||!b.sign)indeterminate++;else if(a.sign*b.sign===-1)switches++;else same++;deltaAbs+=Math.abs(a.j-b.j);}
  return {n:both.length,switches,same,indeterminate,rate:both.length?switches/both.length:null,meanAbs:both.length?deltaAbs/both.length:null}
 }));
}
