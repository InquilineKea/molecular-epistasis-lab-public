// Exact lower-order cancellation on one selected factorial face.
import {axes,bits,contrast,letter,termLabel} from './walsh-interpret-core.mjs';
const pop=m=>{let n=0;while(m){m&=m-1;n++}return n};
export function subsetMasks(mask){let a=[];for(let m=mask;;m=(m-1)&mask){a.push(m);if(m===0)break}return a.sort((a,b)=>pop(a)-pop(b)||a-b)}
export function workedFace(model,term,bg){
 bg&=~term.mask;const {y,n}=model,k=term.k,m=term.mask,subsets=subsetMasks(m);
 const terms=subsets.map(s=>({mask:s,order:pop(s),value:contrast(y,s,bg),state:bg|s}));
 const byOrder=Array.from({length:k+1},(_,order)=>terms.filter(t=>t.order===order).reduce((a,t)=>a+t.value,0));
 const cumulative=byOrder.map((_,i)=>byOrder.slice(0,i+1).reduce((s,x)=>s+x,0));
 const actual=y[bg|m],lower=cumulative[k-1],local=byOrder[k];
 const inclusion=subsets.map(s=>{let sign=(k-pop(s))%2?-1:1;return {mask:s,full:bg|s,order:pop(s),sign,value:y[bg|s],signed:sign*y[bg|s]}})
 const inclusionByOrder=Array.from({length:k+1},(_,j)=>{let a=inclusion.filter(v=>v.order===j);return {order:j,count:a.length,sign:a[0].sign,sum:a.reduce((s,v)=>s+v.value,0),contribution:a.reduce((s,v)=>s+v.signed,0)}});
 const stages=term.active.map((i,j)=>{let prefix=term.active.slice(0,j).reduce((s,i)=>s|1<<i,0),rest=m&~(prefix|1<<i);return {step:j+1,prefix,axis:i,rest,nodes:subsetMasks(rest).map(s=>{let lo=contrast(y,prefix,bg|s),hi=contrast(y,prefix,bg|s|1<<i);return {fixed:bg|s,low:lo,high:hi,delta:hi-lo}})}});
 let plus=[],minus=[];for(let r=0;r<y.length;r++)((k-pop(r&m))%2?minus:plus).push(y[r]);
 const avg=z=>z.reduce((s,v)=>s+v,0)/z.length;
 return {bg,k,m,actual,lower,local,terms,byOrder,cumulative,inclusion,inclusionByOrder,stages,parity:{plus:avg(plus),minus:avg(minus),nPlus:plus.length,nMinus:minus.length},localAxes:axes(m,n)};
}
