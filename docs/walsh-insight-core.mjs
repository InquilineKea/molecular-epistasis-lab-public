import {analyzeWalsh,contrast,letter} from './walsh-interpret-core.mjs';
export function factorSensitivity(model){
 return Array.from({length:model.n},(_,i)=>{const bit=1<<i,t=model.terms.find(x=>x.mask===bit),d=t.backgrounds.map(b=>b.delta),m=d.reduce((s,v)=>s+Math.abs(v),0)/d.length,rms=Math.sqrt(d.reduce((s,v)=>s+v*v,0)/d.length),involved=model.terms.filter(z=>z.mask&bit),energy=involved.reduce((s,z)=>s+z.power,0);return {i,mask:bit,mean:t.delta,meanAbs:m,rms,min:t.min,max:t.max,positive:t.positive,negative:t.negative,nearZero:t.nearZero,signFlip:t.signFlip,mainShare:model.variance?t.power/model.variance:null,involvedShare:model.variance?energy/model.variance:null,interactionShare:model.variance?(energy-t.power)/model.variance:null}})
}
export function cancellation(t){
 let a=t.backgrounds.reduce((s,b)=>s+Math.abs(b.delta),0)/t.backgrounds.length;
 return a>0?Math.max(0,Math.min(1,1-Math.abs(t.delta)/a)):null;
}
export function rankWithinOrders(model){
 return Array.from({length:model.n},(_,i)=>{let k=i+1,t=model.terms.filter(x=>x.k===k);
 const avg=[...t].sort((a,b)=>Math.abs(b.coef)-Math.abs(a.coef))[0],extreme=[...t].sort((a,b)=>Math.max(Math.abs(b.min),Math.abs(b.max))-Math.max(Math.abs(a.min),Math.abs(a.max)))[0],context=extreme.backgrounds.reduce((a,b)=>Math.abs(a.delta)>=Math.abs(b.delta)?a:b),flips=t.filter(x=>x.signFlip);
 return {k,avg,extreme,context,flips:flips.length,count:t.length}
 });
}
// This transform is valid ONLY for percent-relative-to-one-fixed-reference outputs, and
// strictly positive reconstructed response ratios. Do not silently apply it to splice scores
// (or raw negative output, log fold change, mixed denominators, or unknown user units).
export function scaleEligibility(x,fit,model){
 if(fit)return {ok:false,reason:'The fitted response surface is an estimate. Use revealed complete archived responses to audit both scales.'};
 const unit=String(x?.unit||'').toLowerCase(),desc=String(x?.description||x?.notes||'').toLowerCase();
 const recorded=!!x?.factorMeta?.length||!!x?.originalLabels?.length||/percent.ref|percentage points.*reference|percent relative.*reference|%.*reference/.test(desc);
 if(!((unit==='pp'&&recorded)||/pp\s*\(percent[- ]?reference\)/.test(unit)))return {ok:false,reason:'A common percent-reference RNA denominator is not established for this readout. Native splice, chromatin and other scores are not automatically convertible to fold changes.'};
 if(!model.y.every(v=>Number.isFinite(v)&&v> -100))return {ok:false,reason:'At least one reference-relative output is zero or negative after conversion to a response ratio. A logarithm would be undefined.'};
 return {ok:true,reason:'Positive percent-reference response ratios with a shared archived denominator.'}
}
export function scaleAudit(model,t,cached=null){
 const logs=cached?.y??model.y.map(v=>Math.log2(1+v/100));
 if(!logs.every(Number.isFinite))return null;
 const logModel=cached??analyzeWalsh(logs,model.n),lt=logModel?.terms.find(z=>z.mask===t.mask);
 if(!lt)return null;
 const rows=t.backgrounds.map(b=>{const actual=model.y[b.bg|t.mask],linearExpected=actual-b.delta,logActual=logs[b.bg|t.mask],logDelta=contrast(logs,t.mask,b.bg),logExpected=logActual-logDelta,multExpected=100*Math.expm1(Math.LN2*logExpected),multResidual=actual-multExpected;
 const tolerance=Math.max(model.tol,1e-8),rawSign=Math.abs(b.delta)<=tolerance?0:Math.sign(b.delta),multSign=Math.abs(multResidual)<=tolerance?0:Math.sign(multResidual);
 return {bg:b.bg,actual,linearExpected,linearResidual:b.delta,logActual,logExpected,logDelta,multExpected,multResidual,rawSign,multSign,status:rawSign&&multSign&&rawSign!==multSign?'Opposite signs':rawSign===0||multSign===0?'Near zero on at least one scale':'Same sign'}
 });
 if(rows.some(r=>!Number.isFinite(r.multExpected)||!Number.isFinite(r.multResidual)))return null;
 const counts={same:rows.filter(r=>r.status==='Same sign').length,opposite:rows.filter(r=>r.status==='Opposite signs').length,near:rows.filter(r=>r.status.startsWith('Near zero')).length};
 return {rows,counts,logTerm:lt,logModel}
}

export function scaleGridAudit(model,logModel){
 let results=[],counts={same:0,opposite:0,near:0,unavailable:0};
 for(let t of model.terms.filter(t=>t.k>=2)){
  let a=scaleAudit(model,t,logModel);if(!a){counts.unavailable++;continue}
  for(let key of ['same','opposite','near'])counts[key]+=a.counts[key];
  for(let r of a.rows.filter(x=>x.status==='Opposite signs'))results.push({...r,mask:t.mask,k:t.k,strength:Math.min(Math.abs(r.linearResidual),Math.abs(r.multResidual))});
 }
 results.sort((a,b)=>b.strength-a.strength);
 return {results,counts}
}
