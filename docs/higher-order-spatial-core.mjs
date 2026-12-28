// Exact contrasts on the intersection of homologous retained reference positions.
// Bit convention: source row mask is A = bit 0, state 0=-1 and state 1=+1.
export const popcount=m=>{let n=0;while(m){m&=m-1;n++}return n};
export const letters=(m,n)=>Array.from({length:n},(_,i)=>i).filter(i=>m&(1<<i)).map(i=>String.fromCharCode(65+i)).join('×')||'mean';
export function validateSpatial(matrix,positions,n){
 const length=positions?.length??0;if(!Number.isInteger(n)||n<1||n>8||!length||matrix?.length!==2**n*length)throw Error('Incomplete factorial spatial dimensions.');
 for(let i=1;i<length;i++)if(positions[i]<=positions[i-1])throw Error('Coordinates are not a unique sorted homologous intersection.');
 for(let value of matrix)if(!Number.isFinite(value))throw Error('Missing nonfinite model state in the spatial cube; refusing to replace with zero.');
 return length;
}
export function spatialWalsh(matrix,length,n){
 if(matrix.length!==length*2**n)throw Error('Missing factorial corner.');
 const out=Float64Array.from(matrix),N=2**n;
 // Row-wise fast Hadamard transform, followed by source 0=-1 convention.
 for(let bit=1;bit<N;bit*=2)for(let r=0;r<N;r+=2*bit)for(let j=0;j<bit;j++){
  let a=(r+j)*length,b=(r+j+bit)*length;for(let i=0;i<length;i++){let x=out[a+i],y=out[b+i];out[a+i]=x+y;out[b+i]=x-y}
 }
 for(let r=0;r<N;r++){let sign=popcount(r)%2?-1:1;for(let i=0,off=r*length;i<length;i++)out[off+i]*=sign/N}
 return out;
}
export function conditionalSpatial(matrix,length,n,mask,bg){
 if(!mask||mask>=2**n||!Number.isInteger(mask)||!Number.isInteger(bg)||bg<0||bg>=2**n||bg&mask||matrix.length!==length*2**n)throw Error('Invalid conditional term or fixed background');
 const out=new Float64Array(length),k=popcount(mask);
 for(let s=mask;;s=(s-1)&mask){
  let sign=(k-popcount(s))%2?-1:1,off=(bg|s)*length;for(let i=0;i<length;i++)out[i]+=sign*matrix[off+i];if(s===0)break;
 }
 return out;
}
export function orderSpatial(coefs,length,n){
 if(coefs.length!==length*2**n)throw Error('Incomplete coefficient cube');
 const orders=Array.from({length:n+1},()=>new Float64Array(length)),energy=new Float64Array(n+1),terms=[];
 for(let r=1;r<2**n;r++){const k=popcount(r);let ss=0,off=r*length;
  for(let i=0;i<length;i++){let v=coefs[off+i],q=v*v;orders[k][i]+=q;ss+=q}
  terms.push({mask:r,k,rms:Math.sqrt(ss/length),energy:ss});energy[k]+=ss;
 }
 const total=energy.reduce((s,v)=>s+v,0);
 for(let k=1;k<=n;k++)for(let i=0;i<length;i++)orders[k][i]=Math.sqrt(orders[k][i]);
 return {orders,energy,total,terms};
}
export function curveStats(curve,indices=null){
 let count=0,ss=0,sum=0,min=Infinity,max=-Infinity,positive=0,negative=0;for(let i of indices??curve.keys()){
  let v=curve[i];if(!Number.isFinite(v))continue;count++;sum+=v;ss+=v*v;min=Math.min(min,v);max=Math.max(max,v);positive+=v>0;negative+=v<0;
 }
 return {count,ss,mean:count?sum/count:null,rms:count?Math.sqrt(ss/count):null,min:count?min:null,max:count?max:null,positive,negative};
}
export function hotspotBins(positions,curve,bin=100,limit=12){
 const found=new Map();for(let i=0;i<positions.length;i++){let k=Math.floor(positions[i]/bin),v=curve[i];if(!Number.isFinite(v))continue;let old=found.get(k);if(!old||Math.abs(v)>Math.abs(old.value))found.set(k,{index:i,pos:positions[i],value:v,lo:k*bin,hi:(k+1)*bin})}
 return Array.from(found.values()).sort((a,b)=>Math.abs(b.value)-Math.abs(a.value)).slice(0,limit);
}
export function energyConcentration(positions,curve,transcript,body){
 const n=positions.length,ex=[...transcript.exons].sort((a,b)=>a[0]-b[0]),boundaries=ex.flat().sort((a,b)=>a-b),tss=transcript.strand==='-'?transcript.end:transcript.start,promoter=transcript.strand==='-'?[tss-200,tss+1000]:[tss-1000,tss+200];
 let stat={all:{n:0,energy:0},body:{n:0,energy:0},exon:{n:0,energy:0},intron:{n:0,energy:0},promoter:{n:0,energy:0},splice10:{n:0,energy:0}};let iEx=0,iB=0;
 const add=(k,e)=>{stat[k].n++;stat[k].energy+=e};
 for(let i=0;i<n;i++){const p=positions[i],e=curve[i]**2;if(!Number.isFinite(e))continue;add('all',e);if(body?.[i])add('body',e);
  while(iEx<ex.length&&ex[iEx][1]<=p)iEx++;
  if(iEx<ex.length&&ex[iEx][0]<=p&&p<ex[iEx][1])add('exon',e);else if(p>=transcript.start&&p<transcript.end)add('intron',e);
  if(p>=promoter[0]&&p<promoter[1])add('promoter',e);
  while(iB+1<boundaries.length&&boundaries[iB+1]<=p)iB++;if(Math.min(Math.abs(p-boundaries[iB]),Math.abs(p-(boundaries[iB+1]??Infinity)))<=10)add('splice10',e);
 }
 const mags=Array.from(curve,x=>x*x).filter(Number.isFinite).sort((a,b)=>b-a),topN=Math.ceil(mags.length*.05),top=mags.slice(0,topN).reduce((s,x)=>s+x,0);
 return {...stat,top5:{n:topN,energy:top}};
}
// Annotated transcript junctions only (not measured RNA readcounts).
export function spliceSites(t){
 let ex=t.strand==='-'?[...t.exons].reverse():t.exons,sites=[];
 for(let i=0;i<ex.length-1;i++){let a=ex[i],b=ex[i+1];sites.push({donor:t.strand==='-'?a[0]:a[1],acceptor:t.strand==='-'?b[1]:b[0],edge:'E'+(i+1)+'→E'+(i+2)})}
 return sites;
}
