import {pairs,labelPair,measuredFaces,heldOut,score} from './portability-core.mjs';
const $=id=>document.getElementById(id),fmt=x=>Number.isFinite(x)?x.toFixed(2):'—', signed=x=>Number.isFinite(x)?(x>0?'+':'')+fmt(x):'—';
const names={zero:'Additive null',global:'Other-background mean',local:'Nearest shell'};
let data,axesList,rows=[],chosen;
function audit(r){chosen=r;if(!r){$('audit').textContent='No eligible holdout. Change pair or QC.';return}let t='<p><b>'+r.key+'</b> · measured J <b>'+signed(r.j)+'</b> pp</p><table class="port-table"><thead><tr><th>Corner / exact allele-state code</th><th>PSI</th><th>SD</th></tr></thead><tbody>';
 for(let i=0;i<4;i++)t+='<tr><td>'+['00','10','01','11'][i]+' · '+r.corners[i]+'</td><td>'+fmt(r.y[i])+'</td><td>'+fmt(r.sd[i])+'</td></tr>';
 t+='</tbody></table><p><b>Expected from additivity:</b> '+fmt(r.y[1]+r.y[2]-r.y[0])+' vs observed 11 = '+fmt(r.y[3])+'</p><p>All-other mean J '+signed(r.global)+' · nearest-shell J '+signed(r.local)+' · shell distance '+r.nearest+' across '+r.nNear+' training backgrounds.</p>';
 $('audit').innerHTML=t;
}
function paint(){
 const margin=Math.max(0,Math.min(30,Number($('margin').value)||0)),method=$('method').value;
 $('summary').innerHTML=['zero','global','local'].map(k=>{const z=score(rows,k,margin);return '<div class="port-metric"><b>'+names[k]+'</b><strong>'+fmt(z.mae)+' pp</strong> MAE<p>RMSE '+fmt(z.rmse)+' · sign '+z.signCorrect+'/'+z.signN+'</p></div>'}).join('');
 const lim=Math.max(1,...rows.flatMap(r=>[Math.abs(r.j),Math.abs(r[method])]))*1.08,l=58,r=523,t=16,b=340,X=v=>l+(r-l)*(v+lim)/(2*lim),Y=v=>b-(b-t)*(v+lim)/(2*lim);
 let s='<rect x="'+l+'" y="'+t+'" width="'+(r-l)+'" height="'+(b-t)+'" fill="#112434" stroke="#456173"/>';
 for(const v of [-lim,0,lim])s+='<line x1="'+X(v)+'" x2="'+X(v)+'" y1="'+t+'" y2="'+b+'" stroke="#324c62"/><text x="'+X(v)+'" y="'+(b+19)+'" text-anchor="middle" fill="#bbd3e2" font-size="11">'+fmt(v)+'</text><line x1="'+l+'" x2="'+r+'" y1="'+Y(v)+'" y2="'+Y(v)+'" stroke="#324c62"/><text x="'+(l-5)+'" y="'+(Y(v)+4)+'" text-anchor="end" fill="#bbd3e2" font-size="11">'+fmt(v)+'</text>';
 s+='<line x1="'+l+'" x2="'+r+'" y1="'+b+'" y2="'+t+'" stroke="#f2c777" stroke-dasharray="5 4"/><text x="292" y="380" fill="#c2d7e5" font-size="12" text-anchor="middle">Measured J (PSI points)</text><text x="13" y="180" fill="#c2d7e5" font-size="12" transform="rotate(-90 13 180)" text-anchor="middle">Predicted J</text>';
 rows.forEach((q,i)=>{s+='<circle tabindex="0" data-index="'+i+'" cx="'+X(q.j)+'" cy="'+Y(q[method])+'" r="4" fill="'+(q.j>0?'#6de5cd':'#f3b868')+'" stroke="#0e2331"><title>'+q.key+' · observed '+fmt(q.j)+'; predicted '+fmt(q[method])+'</title></circle>'});
 $('plot').innerHTML=s;
 $('plot').querySelectorAll('[data-index]').forEach(e=>{const choose=()=>audit(rows[Number(e.dataset.index)]);e.onclick=choose;e.onkeydown=k=>{if(k.key==='Enter'||k.key===' ')choose()}});
 const ordered=[...rows].sort((a,b)=>Math.abs(b[method]-b.j)-Math.abs(a[method]-a.j));
 $('rows').innerHTML=ordered.map(q=>'<tr><td><button data-bg="'+q.key+'">'+q.key+'</button></td><td>'+signed(q.j)+'</td><td>'+signed(q.global)+'</td><td>'+signed(q.local)+'</td><td>'+q.nearest+'</td><td>'+q.nNear+'</td><td>'+fmt(Math.abs(q[method]-q.j))+'</td></tr>').join('');
 $('rows').querySelectorAll('[data-bg]').forEach(e=>e.onclick=()=>audit(rows.find(r=>r.key===e.dataset.bg)));
 audit(rows.find(r=>r.key===chosen?.key)??ordered[0]);
}
function update(){const p=axesList[Number($('pair').value)],total=measuredFaces(data,p,false).length,filtered=measuredFaces(data,p,$('quality').checked);rows=heldOut(filtered);$('status').textContent=labelPair(data,p)+': '+filtered.length+'/'+total+' admitted complete quartets; '+rows.length+' leave-one-out folds (requires ≥2). No test quartet used to predict itself.';chosen=null;paint()}
try{const r=await fetch('public-reference-data/fas.json');if(!r.ok)throw Error(r.status);data=await r.json();axesList=pairs(data);$('pair').innerHTML=axesList.map((p,i)=>'<option value="'+i+'">'+labelPair(data,p)+'</option>').join('');$('pair').value=axesList.findIndex(a=>a[0][0]===4&&a[1][0]===7);for(const id of ['pair','quality'])$(id).onchange=update;for(const id of ['margin','method'])$(id).onchange=paint;update()}catch(e){$('status').textContent='Unable to load public archive: '+e.message}
