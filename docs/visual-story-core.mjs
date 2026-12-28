export const contrast=y=>{const [q,a,b,z]=y;return {q,a,b,z,da:a-q,db:b-q,daB:z-b,dbA:z-a,expected:a+b-q,j:z-a-b+q}};
export function pathSteps(y,first='A'){
 const c=contrast(y),mid=first==='A'?c.a:c.b,other=first==='A'?'B':'A';
 return [{state:'00',value:c.q,change:0,edit:'Neither edit'},{state:first==='A'?'10':'01',value:mid,change:mid-c.q,edit:first+' switched on'},{state:'11',value:c.z,change:c.z-mid,edit:other+' switched on'}]
}
export function higherFaces(y){const n=Math.log2(y.length);if(!Number.isInteger(n)||n<2||n>4||y.some(x=>!Number.isFinite(x)))throw new Error('Expected complete two-, three- or four-factor face');return Array.from({length:2**(n-2)},(_,g)=>({background:g,values:y.slice(4*g,4*g+4),j:contrast(y.slice(4*g,4*g+4)).j}))}
export function higherContrast(y){const f=higherFaces(y);return f.length===1?f[0].j:f.length===2?f[1].j-f[0].j:f[3].j-f[2].j-f[1].j+f[0].j}
export function spliceSplit(p){if(!Number.isFinite(p)||p<0||p>100)throw Error('Inclusion must be a measured proportion');return {included:p,skipped:100-p}}
