// FAS reporter quadrants, held out as complete non-overlapping faces for each fixed pair.
// This estimates internal portability, never independent-cohort or endogenous effects.
export function pairs(data){
 const out=[];for(let a=0;a<data.alleles.length;a++)for(let b=a+1;b<data.alleles.length;b++)for(let i=1;i<=data.alleles[a].length;i++)for(let j=1;j<=data.alleles[b].length;j++)out.push([[a,i],[b,j]]);return out;
}
export function labelPair(data,axes){return axes.map(([s,a])=>data.alleles[s][a-1]).join(' × ')}
export function measuredFaces(data,axes,qc=true){
 const out=[];for(const key of Object.keys(data.records).sort()){
 const bg=key.split('').map(Number);if(axes.some(([i])=>bg[i]!==0))continue;
 const corners=Array.from({length:4},(_,mask)=>{const code=[...bg];axes.forEach(([i,a],j)=>code[i]=mask&(1<<j)?a:0);const k=code.join('');return {key:k,row:data.records[k]};});
 if(corners.some(c=>!c.row||!Number.isFinite(c.row[0])))continue;
 const y=corners.map(c=>c.row[0]),sd=corners.map(c=>c.row[1]),eligible=corners.every((c,i)=>Number.isFinite(sd[i])&&sd[i]<10&&y[i]>=0&&y[i]<=100);
 if(qc&&!eligible)continue;out.push({key,bg,corners:corners.map(c=>c.key),y,sd,eligible,j:y[3]-y[2]-y[1]+y[0]});
 }return out;
}
export function hamming(a,b){return a.reduce((s,v,i)=>s+(v===b[i]?0:1),0)}
export function heldOut(rows){
 if(rows.length<2)return [];
 const sum=rows.reduce((s,r)=>s+r.j,0);
 return rows.map((r,i)=>{let near=Infinity,n=0,local=0;
  for(let k=0;k<rows.length;k++)if(k!==i){const d=hamming(r.bg,rows[k].bg);if(d<near){near=d;n=0;local=0}if(d===near){n++;local+=rows[k].j}}
  return {...r,zero:0,global:(sum-r.j)/(rows.length-1),local:local/n,nearest:near,nNear:n};
 });
}
export function score(rows,method,margin=0){
 if(!rows.length)return {mae:null,rmse:null,n:0,signCorrect:0,signN:0};
 const sign=x=>x>margin?1:x< -margin?-1:0;
 let abs=0,sq=0,c=0,n=0;
 for(const r of rows){const d=r[method]-r.j;abs+=Math.abs(d);sq+=d*d;const truth=sign(r.j);if(truth){n++;if(sign(r[method])===truth)c++}}
 return {mae:abs/rows.length,rmse:Math.sqrt(sq/rows.length),n:rows.length,signCorrect:c,signN:n};
}
