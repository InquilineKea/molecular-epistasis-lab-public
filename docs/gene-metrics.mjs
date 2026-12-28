import {walsh,pop,face} from './core.mjs';
export function metrics(g){
 let y=g.values,b=walsh(y,g.n),p=Array(g.n+1).fill(0);
 for(let i=1;i<b.length;i++)p[pop(i)]+=b[i]**2;
 let total=p.reduce((s,v)=>s+v,0),inter=p.slice(2).reduce((s,v)=>s+v,0),higher=p.slice(3).reduce((s,v)=>s+v,0),faces=[];
 for(let a=0;a<g.n;a++)for(let c=a+1;c<g.n;c++)for(let r=0;r<y.length;r++)if(!(r&((1<<a)|(1<<c)))){let q=face(y,a,c,r),v=q.vals;faces.push({a,b:c,r,j:q.delta,vals:v,expected:v[1]+v[2]-v[0],buffer:v[1]<v[0]&&v[2]<v[0]&&q.delta>0,amplify:v[1]<v[0]&&v[2]<v[0]&&q.delta<0});}
 return {total,inter:Math.sqrt(inter),higher:Math.sqrt(higher),share:total?inter/total:0,p,b,faces,maxBuffer:Math.max(0,...faces.filter(f=>f.buffer).map(f=>f.j)),maxJ:Math.max(0,...faces.map(f=>Math.abs(f.j))),lo:Math.min(...y),hi:Math.max(...y)}
}
export const GROUPS={public:'Public experimental reporter',synthetic:'Synthetic teaching grid'};
