// Exact mixed-level orthogonal ANOVA under equal genotype weights, not a fitted model.
export const basis = n => n===2 ? [[1,1],[-1,1]] : n===3 ? [[1,1,1],[-Math.sqrt(1.5),Math.sqrt(1.5),0],[-1/Math.sqrt(2),-1/Math.sqrt(2),Math.sqrt(2)]] : (()=>{throw Error('Only 2- or 3-level factors supported')})();
const size=r=>r.reduce((a,b)=>a*b,1);
export const digits=(i,r)=>r.map(n=>{let x=i%n;i=Math.floor(i/n);return x});
export function index(d,r){return d.reduceRight((s,x,i)=>s*r[i]+x,0)}
export function transform(input,r,inverse=false){
 if(input.length!==size(r)||Array.from(input).some(x=>!Number.isFinite(x))) throw Error('Require a complete, finite balanced factorial');
 let a=Float64Array.from(input),stride=1;
 for(let n of r){const B=basis(n),b=new Float64Array(a.length),span=n*stride;
 for(let g=0;g<a.length;g+=span)for(let j=0;j<stride;j++)for(let k=0;k<n;k++){
 let s=0;for(let l=0;l<n;l++)s+=a[g+j+l*stride]*(inverse?B[l][k]:B[k][l]/n);
 b[g+j+k*stride]=s;}
 a=b;stride=span;}
 return a;
}
export function decompose(fas,scale='raw',first='all'){
 if(!['raw','clip','logit'].includes(scale)||!['all','G','T'].includes(first))throw Error('Unknown scale or first-site choice');
 const levels=fas.alleles.map((a,i)=>i===0&&first!=='all'?[0,first==='G'?1:2]:Array.from({length:a.length+1},(_,k)=>k));
 const rad=levels.map(l=>l.length),n=size(rad),records=[];
 for(let i=0;i<n;i++){const d=digits(i,rad).map((v,j)=>levels[j][v]),key=d.join(''),row=fas.records[key];if(!row)throw Error('Missing exact genotype '+key);
 const raw=row[0],clip=Math.max(0,Math.min(100,raw)),y=scale==='raw'?raw:scale==='clip'?clip:Math.log(Math.max(.01,Math.min(.99,raw/100))/(1-Math.max(.01,Math.min(.99,raw/100))));
 records.push({key,raw,sd:row[1],y,overshoot:raw<0||raw>100,highSD:!Number.isFinite(row[1])||row[1]>=10})}
 const y=Float64Array.from(records,r=>r.y),coeff=transform(y,rad),groups=new Map(),orders=new Float64Array(rad.length+1),orderByIndex=new Uint8Array(n);
 for(let i=1;i<n;i++){let d=digits(i,rad),active=d.map((v,j)=>v?j:-1).filter(v=>v>=0),o=active.length,key=active.join(','),value=coeff[i]**2;orders[o]+=value;orderByIndex[i]=o;
 let g=groups.get(key)||{active,variance:0,terms:[]};g.variance+=value;g.terms.push({digits:d,coefficient:coeff[i],index:i});groups.set(key,g)}
 let variance=orders.reduce((a,b)=>a+b,0),direct=y.reduce((s,x)=>s+(x-coeff[0])**2,0)/n;
 return {records,rad,levels,y,coeff,groups,orders,orderByIndex,variance,direct,n,mean:coeff[0],scale,first};
}
export function truncate(d,k){if(!Number.isInteger(k)||k<0||k>d.rad.length)throw Error('Order outside design');let c=d.coeff.map((v,i)=>d.orderByIndex[i]<=k?v:0),pred=transform(c,d.rad,true),rmse=Math.sqrt(pred.reduce((s,x,i)=>s+(x-d.y[i])**2,0)/d.n);return {pred,rmse,varianceFraction:d.variance?d.orders.slice(1,k+1).reduce((a,b)=>a+b,0)/d.variance:1}}
export function marginalJ(d,i,j,a=1,b=1){if(i===j||a<=0||a>=d.rad[i]||b<=0||b>=d.rad[j])throw Error('Invalid pair');let sums=new Float64Array(4),counts=new Uint32Array(4);for(let k=0;k<d.n;k++){let z=digits(k,d.rad);if(![0,a].includes(z[i])||![0,b].includes(z[j]))continue;let f=(z[i]===a?1:0)+(z[j]===b?2:0);sums[f]+=d.y[k];counts[f]++}const means=sums.map((v,k)=>v/counts[k]);return {means,counts,J:means[3]-means[2]-means[1]+means[0]}}
