import {face} from './explore-core.mjs';
import {classifyFace} from './epistasis-classes.mjs';
export const letter=i=>String.fromCharCode(65+i);
export const bits=(r,n)=>Array.from({length:n},(_,i)=>(r>>i)&1).join('');
export function inspect(g,a,b,r){const ids=face(g.n,a,b,r),v=ids.map(i=>g.values[i]);return {a,b,r:ids[0],ids,v,...classifyFace(v,1e-9)}}
export function allFaces(g){let o=[];for(let a=0;a<g.n;a++)for(let b=a+1;b<g.n;b++)for(let r=0;r<2**g.n;r++)if(!(r&((1<<a)|(1<<b))))o.push(inspect(g,a,b,r));return o}
export function pairFaces(g,a,b){return allFaces(g).filter(x=>x.a===a&&x.b===b)}
export function fixedFaces(g,r){let o=[];for(let a=0;a<g.n;a++)for(let b=a+1;b<g.n;b++)o.push(inspect(g,a,b,r));return o}
export function interpolate(q,a,b){return {value:q.v[0]+q.A*a+q.B*b+q.J*a*b,additive:q.v[0]+q.A*a+q.B*b,da:q.A+q.J*b,db:q.B+q.J*a,mixed:q.J}}
export function thirdDifferences(g,a,b,r){const q=inspect(g,a,b,r);return g.labels.flatMap((l,i)=>i===a||i===b?[]:[{i,label:l,other:inspect(g,a,b,r^(1<<i)).J,delta:inspect(g,a,b,r^(1<<i)).J-q.J}])}
export function findHotspots(pos,v,count=5,window=50){let result=[];for(let j=0;j<count;j++){let max=-1,idx=-1;for(let i=0;i<v.length;i++)if(Number.isFinite(v[i])&&Math.abs(v[i])>max&&!result.some(p=>Math.abs(p.x-pos[i])<window)){max=Math.abs(v[i]);idx=i}if(idx<0)break;result.push({x:pos[idx],v:v[idx]});}return result}
export function gridVector(ds,pos,matrix,spec){const n=pos.length,v=new Float64Array(n);for(let k=0;k<n;k++)v[k]=spec.ids?matrix[spec.ids[3]*n+k]-matrix[spec.ids[1]*n+k]-matrix[spec.ids[2]*n+k]+matrix[spec.ids[0]*n+k]:matrix[spec.i*n+k];return v}
