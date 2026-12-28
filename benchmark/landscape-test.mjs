import assert from 'node:assert/strict';
import fs from 'node:fs';
import {transform,decompose,truncate,marginalJ,index,digits,basis} from '../docs/landscape-core.mjs';
const fas=JSON.parse(fs.readFileSync(new URL('../docs/public-reference-data/fas.json',import.meta.url)));
for(let r of [[2,2],[3,2,2]]){let n=r.reduce((a,b)=>a*b),x=Float64Array.from({length:n},(_,i)=>Math.sin(i*.7));let c=transform(x,r),y=transform(c,r,true);for(let i=0;i<n;i++){assert.equal(index(digits(i,r),r),i);assert.ok(Math.abs(x[i]-y[i])<1e-12)}}
for(let n of [2,3]){let B=basis(n);for(let a=0;a<n;a++)for(let b=0;b<n;b++)assert.ok(Math.abs(B[a].reduce((s,x,i)=>s+x*B[b][i],0)/n-+(a===b))<1e-12)}
const q=decompose({alleles:[['G','T'],['G']],records:{'00':[0,1],'10':[1,1],'20':[2,1],'01':[3,1],'11':[4,1],'21':[5,1]}});
assert.ok(q.orders[2]<1e-20);assert.ok(truncate(q,1).rmse<1e-12);
for(let first of ['all','G','T'])for(let scale of ['raw','clip','logit']){
 let d=decompose(fas,scale,first),last=Infinity;
 assert.equal(d.n,first==='all'?3072:2048);assert.ok(Math.abs(d.direct-d.variance)<1e-8);
 for(let k=0;k<=11;k++){let t=truncate(d,k);assert.ok(t.rmse<=last+1e-10);assert.ok(Math.abs(t.rmse**2-d.orders.slice(k+1).reduce((a,b)=>a+b,0))<1e-8);last=t.rmse}
 assert.ok(last<1e-10);let j=marginalJ(d,0,1,1,1);assert.equal(j.counts[0],512);const p=truncate(d,2).pred;let zz={...d,y:p};assert.ok(Math.abs(j.J-marginalJ(zz,0,1,1,1).J)<1e-8);
}
let d=decompose(fas),rank=[...d.groups.values()].filter(g=>g.active.length===2).sort((a,b)=>b.variance-a.variance),t=truncate(d,2);
console.log(JSON.stringify({passed:true,genotypes:d.n,variance:d.variance,shares:Array.from(d.orders,v=>v/d.variance),order2RMSE:t.rmse,topPair:rank[0].active.map(i=>fas.positions[i]),topPairShare:rank[0].variance/d.variance,overshoot:d.records.filter(r=>r.overshoot).length,highSD:d.records.filter(r=>r.highSD).length},null,2))
