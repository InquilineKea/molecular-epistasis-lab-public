export const pop = x => {let c=0;while(x){x&=x-1;c++}return c};
export const range = n => Array.from({length:n},(_,i)=>i);
export const term = (m,n) => m ? range(n).filter(i=>m&(1<<i)).map(i=>String.fromCharCode(65+i)).join('') : 'I';
export const bits = (m,n) => range(n).map(i=>m>>i&1).join('');
export const sign = (r,m) => (pop(m)-pop(r&m))%2 ? -1 : 1;
export const terms = (n,d) => range(1<<n).filter(m=>pop(m)<=d).sort((a,b)=>pop(a)-pop(b)||a-b);
export const walsh = (y,n) => range(1<<n).map(m=>y.reduce((s,v,r)=>s+v*sign(r,m),0)/y.length);
export const reconstruct = (b,n) => range(1<<n).map(r=>b.reduce((s,v,m)=>s+v*sign(r,m),0));
export function rng(seed){let a=seed>>>0;return ()=>{a=(a+0x6D2B79F5)|0;let t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return ((t^t>>>14)>>>0)/4294967296}}
export const shuffle=(arr,seed)=>{let r=rng(seed),a=arr.slice();for(let i=a.length-1;i>0;i--){let j=Math.floor(r()*(i+1));[a[i],a[j]]=[a[j],a[i]]}return a};
export function landscape(n,kind,scale=1,seed=4){
  let b=Array(1<<n).fill(0),random=rng(seed);
  b[0]=-4;for(let i=0;i<n;i++) b[1<<i]=-1.5-random()*2.2;
  if(kind==='buffer'){b[3]=4.3*scale;if(n>2)b[5]=-.8*scale;if(n>3)b[11]=1.5*scale;if(n>4)b[19]=-.4*scale}
  if(kind==='synergy'){b[3]=-4*scale;if(n>2)b[6]=2.2*scale;if(n>3)b[14]=-2.1*scale}
  if(kind==='rugged'){for(let m of range(1<<n))if(pop(m)>=2)b[m]=(random()*2-1)*8*scale/(pop(m)**1.45)}
  if(kind==='triple'&&n>2){b[7]=4.25*scale;if(n>3)b[13]=-2.7*scale}
  const y=reconstruct(b,n);return y.map(v=>v-y[0]);
}
// A regular 2^(n-p) design is parameterized by independent base factors and product generators.
export function generators(n,p){
  const k=n-p;let span=[0],out=[];
  for(let i=k;i<n;i++){
    let best=0,score=-Infinity;
    for(const x of range(1<<k).filter(v=>pop(v)>=2)){
      const w=x|(1<<i),cand=span.map(s=>s^w),counts=Array(n+1).fill(0);for(const v of cand) counts[pop(v)]++;
      // Lexicographically favor resolution, then minimum aberration among added words.
      const q=-counts.reduce((a,c,j)=>a+c*Math.pow(2**n+1,n-j),0);
      if(q>score){score=q;best=x}
    }
    if(!best)best=(1<<k)-1;
    const w=best|(1<<i);span=span.concat(span.map(s=>s^w));out.push(best);
  }
  return out;
}
export function fraction(n,p,gen,phase=0){
  let k=n-p;
  return range(1<<n).filter(r=>gen.every((g,j)=> sign(r,1<<(k+j))===sign(r,g)*((phase>>j&1)?-1:1)))
}
export function defining(n,p,gen){
  let words=[0];for(let j=0;j<p;j++){let w=gen[j]|1<<(n-p+j);words=words.concat(words.map(x=>x^w))}return words;
}
export function aliases(rows,n){
  if(!rows.length)return [];
  let groups=new Map();
  for(let m of range(1<<n)){
    let base=sign(rows[0],m),key=rows.map(r=>sign(r,m)*base===1?'1':'0').join('');
    if(!groups.has(key))groups.set(key,[]);
    groups.get(key).push({m,s:base});
  }
  return [...groups.values()].map(g=>{g.sort((a,b)=>pop(a.m)-pop(b.m)||a.m-b.m);return g.map(x=>({m:x.m,s:x.s*g[0].s}))}).sort((a,b)=>pop(a[0].m)-pop(b[0].m)||a[0].m-b[0].m)
}
export function rank(rows,ms){
 let a=rows.map(r=>ms.map(m=>sign(r,m))),k=0;
 for(let c=0;c<ms.length&&k<a.length;c++){let p=k;for(let i=k+1;i<a.length;i++)if(Math.abs(a[i][c])>Math.abs(a[p][c]))p=i;if(Math.abs(a[p][c])<1e-8)continue;[a[k],a[p]]=[a[p],a[k]];for(let i=k+1;i<a.length;i++){let q=a[i][c]/a[k][c];for(let j=c;j<ms.length;j++)a[i][j]-=q*a[k][j]}k++}return k;
}
export function solve(A,b){
 const n=b.length,a=A.map((r,i)=>r.concat(b[i]));
 for(let c=0;c<n;c++){let p=c;for(let i=c+1;i<n;i++)if(Math.abs(a[i][c])>Math.abs(a[p][c]))p=i;[a[c],a[p]]=[a[p],a[c]];if(Math.abs(a[c][c])<1e-12)throw Error('Singular system');const v=a[c][c];for(let j=c;j<=n;j++)a[c][j]/=v;for(let i=0;i<n;i++)if(i!==c){let q=a[i][c];if(q)for(let j=c;j<=n;j++)a[i][j]-=q*a[c][j]}}
 return a.map(r=>r[n])
}
export function fit(y,rows,ms,lambda=.02){
 let k=ms.length,A=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>rows.reduce((s,r)=>s+sign(r,ms[i]^ms[j]),0)+(i===j?Math.max(lambda,.00000001):0)));
 let b=ms.map(m=>rows.reduce((s,r)=>s+sign(r,m)*y[r],0)),beta=solve(A,b);
 let pred=y.map((_,r)=>ms.reduce((s,m,i)=>s+beta[i]*sign(r,m),0));return {beta,pred}
}
export function rmse(a,b,idx){return idx.length?Math.sqrt(idx.reduce((s,r)=>s+(a[r]-b[r])**2,0)/idx.length):null}
// Greedy D-optimal augmentation from ridge prior covariance with rank-one updates; no response access.
export function dOptimal(n,ms,budget,initial=[],seed=14){
 let k=ms.length,N=1<<n,rows=[...new Set(initial)],used=new Set(rows),X=range(N).map(r=>ms.map(m=>sign(r,m)));
 let C=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>i===j?10:0));
 const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
 function update(r){let x=X[r],v=C.map(a=>dot(a,x)),den=1+dot(v,x);for(let i=0;i<k;i++)for(let j=0;j<k;j++)C[i][j]-=v[i]*v[j]/den}
 for(const r of rows)update(r);
 let order=shuffle(range(N),seed);let next=null;
 while(rows.length<Math.min(budget,N)){
  let score=-Infinity;next=null;
  for(const r of order)if(!used.has(r)){let x=X[r],q=dot(x,C.map(a=>dot(a,x)));if(q>score+1e-9){score=q;next=r}}
  if(next===null)break;used.add(next);rows.push(next);update(next);
 }
 return rows;
}
export function face(y,a,b,bg){let base=bg&~(1<<a)&~(1<<b);let vals=[y[base],y[base|1<<a],y[base|1<<b],y[base|1<<a|1<<b]];return {base,vals,add:vals[1]+vals[2]-vals[0],delta:vals[3]-vals[1]-vals[2]+vals[0]}}
export function parseCSV(text){
 const lines=text.trim().split(/\r?\n/);let parse=l=>{let a=[],s='',q=false;for(let i=0;i<l.length;i++){let c=l[i];if(c==='"'){if(q&&l[i+1]==='"'){s+='"';i++}else q=!q}else if(c===','&&!q){a.push(s);s=''}else s+=c}a.push(s);return a}
 let header=parse(lines[0]).map(s=>s.trim()),records=lines.slice(1).filter(l=>l.trim()).map(parse);
 let bitCol=header.findIndex(x=>/^(bits|condition|construct|mask|genotype|corner|recipe|state|haplotype|combo|condition_id|corner_id|state_bits|bitstring|construct_id)$/i.test(x));
 if(bitCol<0)bitCol=0;
 const clean=s=>String(s??'').trim().replace(/^F(?=[01]+$)/i,'').replace(/^\[|\]$/g,'').replace(/[\s,|]/g,'');
 let bs=records.map(r=>clean(r[bitCol]));let n=bs[0]?.length;if(n<2||n>7||bs.some(b=>b.length!==n||!/^[01]+$/.test(b)))throw Error('Need 2–7 binary factors, e.g. bits 0000 or F0000, in the first/condition column.');
 const cols=header.map((h,j)=>({h,j})).filter(({j})=>j!==bitCol&&records.every(r=>r[j]!==undefined&&r[j].trim()!==''&&Number.isFinite(Number(r[j]))));
 let grids=[];
 for(const {h,j} of cols){let y=Array(1<<n).fill(null),invalid=false;for(let r=0;r<records.length;r++){let m=[...bs[r]].reduce((v,b,i)=>v+Number(b)*(1<<i),0);if(y[m]!==null)invalid=true;y[m]=Number(records[r][j])}if(!invalid&&y.every(Number.isFinite))grids.push({name:h,n,y})}
 if(!grids.length)throw Error('Need exactly one row per corner and at least one complete numeric response column.');return grids;
}
export function parseJSON(text){
 let doc=JSON.parse(text),out=[];
 const add=(name,arr,nHint,meta={})=>{if(!Array.isArray(arr)||!arr.every(v=>typeof v==='number'&&Number.isFinite(v)))return;let n=Math.log2(arr.length);if(Number.isInteger(n)&&n>=2&&n<=7&&(nHint==null||nHint===n)){let row={name,n,y:arr};if(Array.isArray(meta.labels)&&meta.labels.length===n&&meta.labels.every(x=>typeof x==='string'))row.labels=meta.labels.slice();if(typeof meta.description==='string')row.description=meta.description;if(typeof meta.unit==='string')row.unit=meta.unit;if(typeof meta.gene==='string')row.gene=meta.gene;out.push(row)}};
 function walk(v,path='',depth=0){
   if(depth>8||!v||typeof v!=='object')return;
   if(Array.isArray(v)){if(v.every(x=>typeof x==='number'))return;for(let i=0;i<v.length&&out.length<150;i++)walk(v[i],path+' '+(i+1),depth+1);return}
   let name=String(v.name??v.gene??v.label??v.id??path??'Grid');
   for(const key of ['vertices','y','values','responses','phenotypes','outcomes','endpoint_values','corner_values','grid_values','y_by_mask','y_pp','values_pp','y_by_bitmask','response_by_mask']){let val=v[key];if(Array.isArray(val))add(name+' · '+key,val,typeof v.n==='number'?v.n:undefined,v);else if(val&&typeof val==='object'){for(const [k,a] of Object.entries(val))add(name+' · '+k,a,undefined,v);let ks=Object.keys(val),n=ks[0]?.length;if(n>=2&&n<=7&&ks.length===1<<n&&ks.every(k=>k.length===n&&/^[01]+$/.test(k))){let arr=Array(1<<n);ks.forEach(k=>arr[[...k].reduce((r,b,i)=>r+Number(b)*(1<<i),0)]=val[k]);add(name+' · '+key,arr,undefined,v)}}}
   for(const [k,x] of Object.entries(v))if(x&&typeof x==='object'&&(!Array.isArray(x)||!x.every(a=>typeof a==='number')))walk(x,name+' '+k,depth+1)
 }
 if(Array.isArray(doc))add('Imported grid',doc);walk(doc,'Imported');if(!out.length)throw Error('No complete numeric grids detected. Use {"name":"gene/readout","values":[...]} or upload a CSV. Values are indexed by mask (A is low bit).');return out;
}
