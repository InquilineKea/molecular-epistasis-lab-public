// The coding convention is state 0 = -1 and state 1 = +1.
// This is the same convention as the experiment designer.
import {walsh,pop} from './core.mjs';
export const bits=(m,n)=>Array.from({length:n},(_,i)=>String((m>>i)&1)).join('');
export const axes=(m,n)=>Array.from({length:n},(_,i)=>i).filter(i=>m&(1<<i));
export const letter=i=>String.fromCharCode(65+i);
export function contrast(values,mask,bg){
 let total=0,k=pop(mask);
 for(let s=mask;;s=(s-1)&mask){total+=((k-pop(s))&1?-1:1)*values[bg|s];if(s===0)break}
 return total
}
export function analyzeWalsh(values,n){
 if(!Number.isInteger(n)||n<1||n>10||!values||values.length!==2**n||!Array.from(values).every(Number.isFinite))return null;
 const y=Array.from(values),w=walsh(y,n),energy=Array(n+1).fill(0);for(let m=1;m<w.length;m++)energy[pop(m)]+=w[m]**2;
 const variance=energy.slice(1).reduce((s,x)=>s+x,0),tol=1e-10*Math.max(1,...y.map(Math.abs));
 const terms=w.slice(1).map((coef,i)=>{let mask=i+1,k=pop(mask),active=axes(mask,n),fixed=axes(((1<<n)-1)^mask,n),backgrounds=[];
 for(let bg=0;bg<y.length;bg++)if(!(bg&mask)){let delta=contrast(y,mask,bg);let pair=null;if(k===2){let [a,b]=active,base=y[bg],A=y[bg|1<<a]-base,B=y[bg|1<<b]-base,joint=y[bg|mask]-base;pair={A,B,joint,expected:A+B,kind:A< -tol&&B< -tol&&delta>tol?'Subadditive loss':A< -tol&&B< -tol&&delta< -tol?'Superadditive loss':A>tol&&B>tol&&delta>tol?'Superadditive gain':A>tol&&B>tol&&delta< -tol?'Subadditive gain':'Mixed or near-zero marginal effects'};}backgrounds.push({bg,delta,pair})}
 const min=Math.min(...backgrounds.map(b=>b.delta)),max=Math.max(...backgrounds.map(b=>b.delta));
 return {mask,k,active,fixed,coef,delta:2**k*coef,power:coef*coef,share:variance?coef*coef/variance:null,min,max,backgrounds,signFlip:min< -tol&&max>tol,positive:backgrounds.filter(b=>b.delta>tol).length,negative:backgrounds.filter(b=>b.delta< -tol).length,nearZero:backgrounds.filter(b=>Math.abs(b.delta)<=tol).length}
 });
 return {n,y,mean:w[0],variance,energy,terms,tol}
}
export function conditionalLabel(t,n,bg){return t.fixed.length?t.fixed.map(i=>letter(i)+'='+((bg>>i)&1)).join(', '):'No remaining factors'}
export function termLabel(mask,n){return axes(mask,n).map(letter).join(' × ')}
