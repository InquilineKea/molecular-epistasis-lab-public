import {renderWalshPanel} from './walsh-interpret.mjs';
import {renderRecordPanel} from './factor-record-panel.mjs';
import * as M from './core.mjs';
import archived from './gene-data.mjs';
import {GROUPS} from './gene-metrics.mjs';
const $=id=>document.getElementById(id), val=id=>$(id).value, num=id=>Number(val(id)), esc=s=>String(s).replace(/[&<>"']/g,m=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[m]));
const fmt=(v,d=2)=>v===null||!Number.isFinite(v)?'—':Math.abs(v)>0&&Math.abs(v)<.5*10**-d?v.toPrecision(3):v.toFixed(d),signed=v=> (v>0?'+':'')+fmt(v), rom=['','I','II','III','IV','V','VI','VII'];
const state={n:5,p:1,gen:M.generators(5,1),rows:[],phase:0,seed:14,aliasTerm:3,imported:[],kind:'buffer',a:0,b:1,bg:0};
let current={};
function opt(el,items,selected){el.innerHTML=items.map(([v,t])=>'<option value="'+esc(v)+'">'+esc(t)+'</option>').join('');el.value=String(selected);if(el.selectedIndex<0)el.selectedIndex=0}
function factors(){let n=state.n;state.p=Math.min(state.p,n-2);state.gen=M.generators(n,state.p);state.phase=0;
 opt($('fraction'),M.range(n-1).map(p=>[p,p===0?'Full · '+(1<<n)+' runs':'1 / '+(1<<p)+' · '+(1<<(n-p))+' runs']),state.p);syncFraction();$('budget').max=1<<n;$('budget').value=Math.min(1<<n,Math.max(1,num('budget')));
 opt($('pairA'),M.range(n).map(i=>[i,M.term(1<<i,n)+(state.kind==='import'&&state.imported[num('importSelect')]?.labels?' · '+state.imported[num('importSelect')].labels[i]:'')]),0);opt($('pairB'),M.range(n).map(i=>[i,M.term(1<<i,n)+(state.kind==='import'&&state.imported[num('importSelect')]?.labels?' · '+state.imported[num('importSelect')].labels[i]:'')]),1);state.a=0;state.b=1;state.bg=0;syncBackground();}
function syncFraction(){
 let k=state.n-state.p;opt($('phase'),M.range(1<<state.p).map(x=>[x,x===0?'Principal (+) fraction':M.range(state.p).map(i=>x>>i&1?'−':'+').join(' ')+' fraction']),state.phase);
 $('gen').value=state.gen.map((g,i)=>M.term(1<<(k+i),state.n)+'='+M.term(g,state.n)).join('; ');$('gen').disabled=state.p===0;$('applyGen').disabled=state.p===0;
}
function syncBackground(){let mask=(1<<state.a)|(1<<state.b);let opts=M.range(1<<state.n).filter(r=>!(r&mask));if(!opts.includes(state.bg))state.bg=0;opt($('background'),opts.map(r=>[r,M.range(state.n).filter(i=>!(mask>>i&1)).map(i=>M.term(1<<i,state.n)+'='+(r>>i&1)).join(' · ')]),state.bg)}
function setDesign(){let n=state.n,N=1<<n,b=Math.min(N,Math.max(1,num('budget'))),d=val('design');state.seed=Math.max(0,Math.floor(num('seed')||0));
 if(d==='regular'){state.rows=M.fraction(n,state.p,state.gen,state.phase);$('budget').value=state.rows.length}
 if(d==='random')state.rows=M.shuffle(M.range(N),state.seed).slice(0,b);
 if(d==='dopt')state.rows=M.dOptimal(n,M.terms(n,num('order')),b,[],state.seed);
 if(d==='manual')state.rows=state.rows.filter(r=>r<N);
 state.rows.sort((a,b)=>a-b);render()}
function manual(){ $('design').value='manual';state.rows=[...new Set(state.rows)].sort((a,b)=>a-b);$('budget').value=Math.max(1,state.rows.length);render() }
function data(){let n=state.n,base=val('kind')==='import'?state.imported[num('importSelect')].y:M.landscape(n,val('kind'),num('scale'),4);let r=M.rng(state.seed+178),sigma=num('noise');let noisy=base.map(v=>v+sigma*Math.sqrt(-2*Math.log(Math.max(1e-9,r())))*Math.cos(2*Math.PI*r()));return {base,noisy}}
function render(){
 let n=state.n,N=1<<n,rows=state.rows,ms=M.terms(n,num('order')),ranks=M.rank(rows,ms),{base,noisy}=data(),real=M.walsh(base,n),fit=M.fit(noisy,rows,ms,num('lambda')),held=M.range(N).filter(r=>!rows.includes(r)),reveal=$('truth').checked,d=val('design'),aliases=M.aliases(rows,n);
 current={n,N,rows,ms,ranks,base,noisy,real,fit,held,aliases,reveal};
 $('nval').textContent=n+' factors';$('sval').textContent=num('scale').toFixed(1)+'×';$('noiseval').textContent=num('noise').toFixed(1);$('lval').textContent=num('lambda').toFixed(2);$('bval').textContent=rows.length+' / '+N;
 $('fractionControls').hidden=d!=='regular';$('budgetControls').hidden=d==='regular'||d==='manual';$('n').disabled=val('kind')==='import';$('scale').disabled=val('kind')==='import';
 $('runs').textContent=rows.length+' / '+N;$('frac').textContent=fmt(100*rows.length/N,1)+'% of full factorial';$('rank').textContent=ranks+' / '+ms.length;$('rankNote').textContent=ranks===ms.length?'Full column rank':(ms.length-ranks)+' unidentifiable directions';
 const words=M.defining(n,state.p,state.gen),resolution=d==='regular'&&state.p?Math.min(...words.filter(Boolean).map(M.pop)):null;
 $('res').textContent=d==='regular'?(state.p?'R '+rom[resolution]:'Full'): '—';$('resNote').textContent=d==='regular'?(state.p?'Shortest defining word: '+resolution:'Every corner included'):'Nonregular / custom';
 $('rmse').textContent=rows.length?fmt(M.rmse(fit.pred,base,held)): '—';
 let aliasPair=aliases.filter(g=>g.filter(x=>M.pop(x.m)>0&&M.pop(x.m)<=num('order')).length>1).length;
 let def=d==='regular'?'I = '+words.filter(Boolean).map(w=>(M.sign(rows[0],w)<0?'−':'')+M.term(w,n)).join(' = ')+(state.p?'':' full design')+'. ':'';
 $('designInfo').innerHTML=(def?'<b>'+esc(def)+'</b> ':'')+(ranks===ms.length?'The selected model is identifiable in this design, assuming omitted higher-order terms are negligible.':rows.length?'The fit is underidentified: '+(ms.length-ranks)+' model directions cannot be estimated separately. Ridge chooses one solution; it does not resolve confounding.':'No corners measured. Click tiles or add informative runs to begin.')+(aliasPair?' '+aliasPair+' exact alias classes contain multiple fitted non-intercept terms.':'');
 // genotype grid: Gray code path makes neighboring tiles differ in one factor.
 let values=(reveal?base:fit.pred),max=Math.max(1,...values.map(Math.abs));$('cubeView').innerHTML=M.range(N).map(i=>i^(i>>1)).map(r=>{
  let measured=rows.includes(r),v=measured?noisy[r]:reveal?base[r]:fit.pred[r],q=Math.min(.6,Math.abs(v)/max*.58),c=v<0?'rgba(202,71,116,'+q+')':'rgba(25,165,147,'+q+')';let title=M.bits(r,n)+' · '+(measured?'Observed '+fmt(noisy[r]):'Not measured')+' · Fitted '+fmt(fit.pred[r])+(reveal?' · Truth '+fmt(base[r]):'');
  return '<button data-corner="'+r+'" title="'+esc(title)+'" style="background:'+c+'" class="tile '+(measured?'obs':'hid')+'"><span>'+M.bits(r,n)+'</span><b>'+fmt(v,1)+'</b><span class="tag">'+(measured?'read':reveal?'oracle':'fit')+'</span></button>'
 }).join('');
 $('cornerDetail').textContent='Order: A is leftmost bit, factor A is mask bit 0. Teal border = measured. '+(reveal?'Unmeasured tiles show withheld oracle truth for teaching; fitting never receives them.':'Unmeasured tiles show model estimates only.');
 renderAliases();renderCoefficients();renderFace();$('bench').textContent='Click Run benchmark to compare designs using '+rows.length+' runs / '+N+' total corners.';
}
function renderAliases(){let {n,aliases,ms}=current;
 if(!aliases.length){$('aliasGrid').innerHTML='';$('aliasCount').textContent='0 classes';$('aliasDetail').textContent='No design rows: nothing is estimable.';return}
 $('aliasCount').textContent=aliases.length+' distinct column classes';let keep=aliases.filter(g=>g.some(x=>ms.includes(x.m)));$('aliasGrid').innerHTML=keep.map((g,i)=>{
  let first=g.find(x=>ms.includes(x.m)),strings=g.map(x=>(x.s<0?'−':'')+M.term(x.m,n)),selected=g.some(x=>x.m===state.aliasTerm);
  return '<button class="alias '+(g.length>1?'conf ':'')+(selected?'selected':'')+'" data-alias="'+first.m+'"><b>'+strings[0]+'</b> '+(g.length>1?'≡ '+strings[1]:'· unique column')+'<small>'+strings.slice(2).join(' · ')+(g.length>1?' ('+g.length+' terms)':'')+'</small></button>'
 }).join('');
 let g=aliases.find(g=>g.some(x=>x.m===state.aliasTerm))??aliases[0],s=g.find(x=>x.m===state.aliasTerm)?.s??1;
 $('aliasDetail').innerHTML='<b>Signed alias class:</b> '+g.map((x,i)=>(i?(x.s*s<0?' − ':' + '):(x.s*s<0?'−':''))+M.term(x.m,n)).join('')+'. '+(g.length>1?'A noiseless contrast estimates a signed combination of these coefficients, not the listed effects independently.':'No exact column alias across all Walsh terms; check model rank for partial confounding.');
}
function renderCoefficients(){let {n,N,real,ms,fit,held,reveal}=current;let imp=val('kind')==='import'?state.imported[num('importSelect')]:null;renderWalshPanel({...imp,n,name:imp?.name||'Synthetic design landscape',values:reveal?current.base:fit.pred,labels:imp?.labels??Array.from({length:n},(_,i)=>'Synthetic factor '+String.fromCharCode(65+i))},{fit:!reveal});let bs=new Map(ms.map((m,i)=>[m,fit.beta[i]])),show=M.range(N).filter(m=>m&&(reveal?Math.abs(real[m])>1e-8||bs.has(m):bs.has(m))).sort((a,b)=>popOrder(a,b));
 function popOrder(a,b){return M.pop(a)-M.pop(b)||(reveal?Math.abs(real[b])-Math.abs(real[a]):Math.abs(bs.get(b)||0)-Math.abs(bs.get(a)||0))||a-b}
 let max=Math.max(.01,...show.flatMap(m=>[reveal?Math.abs(real[m]):0,Math.abs(bs.get(m)||0)]));function bar(v,cls){return '<span class="bar '+cls+'" style="left:'+(v<0?50-49*Math.abs(v)/max:50)+'%;width:'+(49*Math.abs(v)/max)+'%"></span>'}
 $('coef').innerHTML='<div class="coefs">'+show.map(m=>'<div class="coef-row"><span class="label">'+M.term(m,n)+'</span><div class="pairbar">'+(reveal?bar(real[m],'truth'):'')+(bs.has(m)?bar(bs.get(m),'pred'):'')+'</div><span class="coef-num">'+(reveal?fmt(real[m])+' / ':'')+(bs.has(m)?fmt(bs.get(m)):'not fit')+'</span></div>').join('')+'</div>';
 let powers=M.range(n+1).map(k=>real.reduce((sum,v,m)=>sum+(M.pop(m)===k?v*v:0),0)),p=powers.slice(1).reduce((a,b)=>a+b,0),pairs=M.range(N).filter(m=>M.pop(m)===2);
 $('power').textContent=reveal?'Uniform non-intercept Walsh power: '+powers.slice(1).map((v,i)=>'order '+(i+1)+' '+fmt(p?100*v/p:0,1)+'%').join(' · ')+'. Pair coefficient RMSE: '+fmt(Math.sqrt(pairs.reduce((s,m)=>s+((bs.get(m)||0)-real[m])**2,0)/pairs.length))+'.':'Oracle coefficients hidden. Fitted coefficients alone cannot establish their accuracy.';
 if(!reveal){$('compare').innerHTML='';return}
 let min=Math.min(...current.base,...fit.pred),maxV=Math.max(...current.base,...fit.pred);if(maxV-min<1e-8)maxV=min+1;let W=620,H=230,S=180,x=v=>80+(v-min)/(maxV-min)*S,y=v=>195-(v-min)/(maxV-min)*S;
 let circles=M.range(N).map(r=>'<circle cx="'+x(current.base[r])+'" cy="'+y(fit.pred[r])+'" r="3.6" fill="'+(current.rows.includes(r)?'#71e7c7':'#ffcb7b')+'" opacity=".72"><title>'+M.bits(r,n)+': actual '+fmt(current.base[r])+' · prediction '+fmt(fit.pred[r])+'</title></circle>').join('');
 $('compare').innerHTML='<svg viewBox="0 0 '+W+' '+H+'" role="img" aria-label="Observed truth versus predictions scatter plot"><line x1="80" y1="195" x2="260" y2="15" stroke="#647e99" stroke-dasharray="5 4"/><path d="M80 15V195H260" stroke="#8ea3bd" fill="none"/>'+circles+'<text x="170" y="222" fill="#a7b8cf" text-anchor="middle" font-size="12">TRUE RESPONSE</text><text x="30" y="105" fill="#a7b8cf" text-anchor="middle" transform="rotate(-90 30 105)" font-size="12">FITTED</text><text x="80" y="210" fill="#a7b8cf" font-size="10">'+fmt(min,1)+'</text><text x="248" y="210" fill="#a7b8cf" font-size="10">'+fmt(maxV,1)+'</text><text x="294" y="48" fill="#edf5ff" font-size="21" font-weight="700">Hidden corners</text><text x="294" y="78" fill="#ffcb7b" font-size="28" font-weight="700">'+fmt(M.rmse(fit.pred,current.base,held))+'</text><text x="294" y="102" fill="#a7b8cf" font-size="13">RMSE · '+held.length+' withheld</text><circle cx="302" cy="138" r="5" fill="#71e7c7"/><text x="314" y="143" fill="#a7b8cf" font-size="13">Measured</text><circle cx="302" cy="164" r="5" fill="#ffcb7b"/><text x="314" y="169" fill="#a7b8cf" font-size="13">Unmeasured</text></svg>';
}
function renderFace(){
 let {n,base,fit,reveal,rows}=current,{a,b,bg}=state;let f=M.face(reveal?base:fit.pred,a,b,bg),g=M.face(fit.pred,a,b,bg),[v0,v1,v2,v3]=f.vals;
 let min=Math.min(...f.vals,f.add),max=Math.max(...f.vals,f.add);if(max-min<.01)max=min+1;let Y=v=>170-(v-min)/(max-min)*135;
 const codes=[f.base,f.base|1<<a,f.base|1<<b,f.base|1<<a|1<<b];
 let positions=[40,110,180,250];let bars=f.vals.map((v,i)=>'<circle cx="'+positions[i]+'" cy="'+Y(v)+'" r="6" fill="'+(rows.includes(codes[i])?'#71e7c7':'#a7b8cf')+'"/><text x="'+positions[i]+'" y="'+(Y(v)-12)+'" text-anchor="middle" fill="#edf5ff" font-size="12">'+fmt(v,1)+'</text><text x="'+positions[i]+'" y="193" text-anchor="middle" fill="#a7b8cf" font-size="13">'+['00','10','01','11'][i]+'</text>').join('');
 $('faceGraph').innerHTML='<svg viewBox="0 0 310 216" role="img" aria-label="Four-corner interaction graph"><path d="M40 '+Y(v0)+' L110 '+Y(v1)+' M40 '+Y(v0)+' L180 '+Y(v2)+' M110 '+Y(v1)+' L250 '+Y(v3)+' M180 '+Y(v2)+' L250 '+Y(v3)+'" stroke="#4a84a5" stroke-width="1.5" fill="none"/><path d="M250 '+Y(v3)+' V'+Y(f.add)+'" stroke="#ffcb7b" stroke-width="2" stroke-dasharray="4 3"/><path d="M240 '+Y(f.add)+' H260" stroke="#ffcb7b" stroke-width="3"/>'+bars+'<text x="250" y="'+(Y(f.add)+16)+'" text-anchor="middle" fill="#ffcb7b" font-size="10">additive '+fmt(f.add,1)+'</text><text x="150" y="212" fill="#a7b8cf" font-size="11" text-anchor="middle">FOCAL VARIANT STATES</text></svg>';
 let inc1=v1-v0,inc2=v2-v0,net=v3-v0,predAdd=inc1+inc2;let msg=inc1<0&&inc2<0&&f.delta>0?'Subadditive loss: both singleton changes are negative, but the joint is less negative than additive expectation.':inc1<0&&inc2<0&&f.delta<0?'Superadditive loss: the joint is more negative than expected.':'Interaction changes the response relative to the conditioned additive null; inspect the sign of both singleton changes.';
 $('faceText').innerHTML='<p class="eyebrow">'+(reveal?'ORACLE CONTRAST':'FITTED CONTRAST')+' · '+M.term((1<<a)|(1<<b),n)+'</p><div style="font-size:36px;font-weight:700" class="'+(f.delta>=0?'pos':'neg')+'">'+signed(f.delta)+'</div><p><b>J = y₁₁ − y₁₀ − y₀₁ + y₀₀</b></p><p class="small">Singletons: '+signed(inc1)+' and '+signed(inc2)+'<br>Expected joint shift: '+signed(predAdd)+'<br>Actual joint shift: '+signed(net)+'<br>Fitted J: '+signed(g.delta)+' · '+codes.filter(r=>rows.includes(r)).length+'/4 corners measured</p><p>'+msg+'</p>';
 const actual=val('kind')==='import'&&state.imported[num('importSelect')],unit=actual?.unit==='pp'?' pp':actual?.unit==='native'?' native units':' units',title=actual?.name||'Synthetic teaching landscape';
 $('plainTitle').textContent=title+' — '+(reveal?'complete-grid interaction':'estimated interaction');
 $('plainCards').innerHTML=[['If effects simply add',signed(predAdd)+unit,'Expected joint change from 00'],['Joint change',signed(net)+unit,reveal?'Original model response minus 00':'Fitted joint response minus 00'],['Interaction J',signed(f.delta)+unit,'Difference between those shifts']].map(([l,v,n])=>'<div><span>'+esc(l)+'</span><strong>'+esc(v)+'</strong><small>'+esc(n)+'</small></div>').join('');
 $('plainMeaning').textContent=(reveal?'Original responses: ':'Fit only (hidden answers unavailable): ')+msg+' On this selected background, A changes the response by '+signed(inc1)+unit+'; B by '+signed(inc2)+unit+'. '+(actual?'This response is a published reporter result, synthetic example, or imported grid; see its provenance.':'This example is simulated.');
let mask=(1<<a)|(1<<b);$('faceMap').innerHTML='<h3>Interaction across all remaining backgrounds</h3><div class="face-matrix">'+M.range(1<<n).filter(r=>!(r&mask)).map(r=>{let d=M.face(reveal?base:fit.pred,a,b,r).delta;return '<button class="face-cell secondary" data-bg="'+r+'" title="Set background '+M.bits(r,n)+'" style="'+(r===bg?'border-color:#ffcb7b;':'')+'"><span>'+M.range(n).filter(i=>!(mask>>i&1)).map(i=>r>>i&1).join('')+'</span><strong class="'+(d>=0?'pos':'neg')+'">'+signed(d)+'</strong></button>'}).join('')+'</div>';
}
function benchmark(){
 let {n,N,rows,base,noisy,ms,real}=current,b=rows.length;if(b<1){$('bench').textContent='Measure at least one corner before benchmarking.';return}
 $('bench').textContent='Computing design comparisons…';setTimeout(()=>{
   let pair=M.range(N).filter(m=>M.pop(m)===2),metrics=(r)=>{let f=M.fit(noisy,r,ms,num('lambda')),m=new Map(ms.map((v,i)=>[v,f.beta[i]])),hidden=M.range(N).filter(x=>!r.includes(x));return {rank:M.rank(r,ms),test:M.rmse(f.pred,base,hidden),pair:Math.sqrt(pair.reduce((s,k)=>s+((m.get(k)||0)-real[k])**2,0)/pair.length)}};
   let out=[{name:'Current design',...metrics(rows)}];
   let rand=M.range(8).map(i=>metrics(M.shuffle(M.range(N),state.seed+100+i).slice(0,b)));let mean=k=>rand.every(x=>x[k]===null)?null:rand.reduce((s,x)=>s+(x[k]??0),0)/rand.length;
   out.push({name:'Random (mean of 8)',rank:mean('rank'),test:mean('test'),pair:mean('pair')});out.push({name:'Greedy D-optimal',...metrics(M.dOptimal(n,ms,b,[],state.seed))});
   let p=n-Math.log2(b);if(Number.isInteger(p)&&p>=0&&p<=n-2)out.push({name:'Regular fraction',...metrics(M.fraction(n,p,M.generators(n,p)))});
   let best=Math.min(...out.filter(o=>o.test!==null).map(o=>o.test));$('bench').innerHTML='<div class="chart-scroll"><table><thead><tr><th>Design</th><th>Model rank</th><th>Hidden RMSE ↓</th><th>Pair β RMSE ↓</th></tr></thead><tbody>'+out.map(x=>'<tr><td>'+esc(x.name)+'</td><td>'+fmt(x.rank,1)+' / '+ms.length+'</td><td class="'+(x.test===best?'pos':'')+'">'+fmt(x.test,3)+'</td><td>'+fmt(x.pair,3)+'</td></tr>').join('')+'</tbody></table></div><p class="small">Same run budget, same noise realization and ridge λ. No simulated outcomes were queried in selecting D-optimal corners. Full design has no held-out set; pair recovery remains measurable. The random mean is descriptive, not a significance test.</p>';
 },20)
}
function download(name,text,type='text/csv'){let url=URL.createObjectURL(new Blob([text],{type})),a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000)}
function exportCSV(all=false){let {n,base,noisy,fit,rows}=current;download(all?'full-factorial-truth.csv':'fractional-design.csv','bits,measured,observed,predicted'+(all?',truth':'')+'\n'+M.range(1<<n).map(r=>[M.bits(r,n),rows.includes(r)?1:0,rows.includes(r)?noisy[r]:'',fit.pred[r],...(all?[base[r]]:[])].join(',')).join('\n'))}
$('n').oninput=()=>{state.n=num('n');state.rows=[];factors();if(val('design')==='manual')$('design').value='regular';setDesign()};
$('kind').onchange=()=>{if(val('kind')==='import'){if(!state.imported.length){$('kind').value=state.kind;$('filemsg').textContent='Choose a local CSV or JSON first.';return}loadImport()}else{state.kind=val('kind');render()}};
['scale','noise','lambda'].forEach(id=>$(id).oninput=render);
$('truth').onchange=render;$('order').onchange=()=>val('design')==='dopt'?setDesign():render();$('seed').onchange=setDesign;$('budget').oninput=setDesign;$('design').onchange=setDesign;
$('fraction').onchange=()=>{state.p=num('fraction');state.gen=M.generators(state.n,state.p);state.phase=0;syncFraction();setDesign()};
$('phase').onchange=()=>{state.phase=num('phase');setDesign()};
$('applyGen').onclick=()=>{try{
 let n=state.n,k=n-state.p,parts=val('gen').toUpperCase().split(';').map(s=>s.trim()).filter(Boolean);if(parts.length!==state.p)throw Error('Use one equation for each dependent factor.');let gen=[];for(let j=0;j<parts.length;j++){let [a,b]=parts[j].split('=').map(s=>s?.trim());if(a!==M.term(1<<(k+j),n)||!b||[...b].some(c=>c<'A'||c>=String.fromCharCode(65+k))||new Set(b).size!==b.length)throw Error('Each dependent factor must be the product of distinct independent factors.');let mask=[...b].reduce((m,c)=>m|1<<(c.charCodeAt(0)-65),0);if(!mask)throw Error('Empty product');gen.push(mask)}state.gen=gen;syncFraction();setDesign()
 }catch(e){$('designInfo').textContent=e.message}};
$('regen').onclick=()=>{$('seed').value=(state.seed+1)%1000000;setDesign()};
$('fold').onclick=()=>{if(val('design')==='regular'&&state.p){let other=M.fraction(state.n,state.p,state.gen,state.phase^((1<<state.p)-1));state.rows=state.rows.concat(other)}else state.rows=state.rows.concat(state.rows.map(r=>r^((1<<state.n)-1)));manual()};
$('next').onclick=()=>{state.rows=M.dOptimal(state.n,M.terms(state.n,num('order')),state.rows.length+1,state.rows,state.seed);manual()};
$('clear').onclick=()=>{state.rows=[];manual()};
$('cubeView').onclick=e=>{let t=e.target.closest('[data-corner]');if(!t)return;let r=Number(t.dataset.corner);state.rows=state.rows.includes(r)?state.rows.filter(x=>x!==r):state.rows.concat(r);manual();$('cornerDetail').textContent='Corner '+M.bits(r,state.n)+(state.rows.includes(r)?' measured.':' hidden.')+' Model re-fitted using only selected rows.'};
$('aliasGrid').onclick=e=>{let t=e.target.closest('[data-alias]');if(t){state.aliasTerm=Number(t.dataset.alias);renderAliases()}};
$('pairA').onchange=()=>{state.a=num('pairA');if(state.a===state.b){state.b=(state.a+1)%state.n;$('pairB').value=state.b}syncBackground();renderFace()};
$('pairB').onchange=()=>{state.b=num('pairB');if(state.a===state.b){state.a=(state.b+1)%state.n;$('pairA').value=state.a}syncBackground();renderFace()};
$('background').onchange=()=>{state.bg=num('background');renderFace()};
$('faceMap').onclick=e=>{let t=e.target.closest('[data-bg]');if(t){state.bg=Number(t.dataset.bg);$('background').value=state.bg;renderFace()}};
$('benchmark').onclick=benchmark;$('export').onclick=()=>exportCSV(false);$('exportAll').onclick=()=>exportCSV(true);
$('sample').onclick=()=>download('complete-grid-template.csv','bits,response\n'+M.landscape(4,'buffer').map((v,r)=>M.bits(r,4)+','+v).join('\n'));
function loadImport(){let g=state.imported[num('importSelect')];renderRecordPanel(g);state.n=g.n;state.kind='import';$('n').value=g.n;state.rows=[];$('design').value='regular';factors();setDesign();$('filemsg').textContent='Loaded '+g.name+' · '+g.y.length+' exact model corners.';$('realContext').textContent=g.description?g.description+' Units: '+(g.unit==='pp'?'percentage points':g.unit==='native'?'native response units':(g.unit||'user-supplied units')):'Imported user grid.'}
$('file').onchange=async e=>{let file=e.target.files?.[0];if(!file)return;try{if(file.size>15*1024*1024)throw Error('Maximum 15 MB for local grid files.');let t=await file.text();state.imported=file.name.toLowerCase().endsWith('.csv')?M.parseCSV(t):M.parseJSON(t);opt($('importSelect'),state.imported.map((g,i)=>[i,g.name+' ('+g.y.length+' corners)']),0);$('importControls').hidden=false;$('kind').value='import';loadImport()}catch(err){$('filemsg').textContent='Import rejected: '+err.message}finally{e.target.value=''}};
$('importSelect').onchange=()=>{$('kind').value='import';loadImport()};
$('teachHalf').onclick=()=>{$('design').value='random';$('budget').value=Math.max(1,(1<<state.n)/2);$('truth').checked=false;setDesign();$('teachStatus').textContent='Half of the saved responses are revealed. The other tiles and the interaction estimate are fitted guesses. Compare the result with Reveal all corners.';};
$('teachFull').onclick=()=>{$('design').value='regular';state.p=0;state.gen=M.generators(state.n,0);syncFraction();$('fraction').value=0;$('truth').checked=true;setDesign();$('teachStatus').textContent='All original corners are revealed. The interaction above is now calculated directly from the complete model-response grid.';};

function chooseReal(id){$('teachStatus').textContent='';
 const g=archived.find(x=>x.id===Number(id));if(!g)return;
 state.imported=[{...g,y:g.values}];opt($('importSelect'),[[0,g.name]],0);$('importControls').hidden=true;$('kind').value='import';$('noise').value=0;state.p=g.n>2?1:0;
 loadImport();
}
function filterReal(selected){
 const gene=val('realGene'),gs=archived.filter(g=>g.gene===gene).sort((a,b)=>(a.group==='example'?-1:0)-(b.group==='example'?-1:0)||a.id-b.id);
 opt($('realGrid'),gs.map(g=>[g.id,GROUPS[g.group]+' · '+g.readout+' ('+(1<<g.n)+' corners)']),selected??gs[0]?.id);chooseReal(val('realGrid'));
}
let requested=archived.find(g=>g.id===Number(new URLSearchParams(location.search).get('grid'))&&new URLSearchParams(location.search).has('grid')),defaultGene=requested?.gene||'Synthetic locus';
opt($('realGene'),[...new Set(archived.map(g=>g.gene))].sort().map(g=>[g,g]),defaultGene);
$('realGene').onchange=()=>filterReal();$('realGrid').onchange=()=>chooseReal(val('realGrid'));
filterReal(requested?.id);
