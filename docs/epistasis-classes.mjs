export function classifyFace(v,tolerance=0){
 const [z,a,b,y]=v;if(!v.every(Number.isFinite))return {valid:false,tags:[]};const A=a-z,B=b-z,AwithB=y-b,BwithA=y-a,J=y-a-b+z,sum=A+B,joint=y-z;
 const sign=x=>Math.abs(x)<=tolerance?0:Math.sign(x);
 const reversalA=sign(A)*sign(AwithB)<0,reversalB=sign(B)*sign(BwithA)<0,signs=[sign(A),sign(B)],tags=[];
 if(sign(J)===0)tags.push('Additive at chosen tolerance');else tags.push(J>0?'Positive signed J':'Negative signed J');
 if(signs[0]&&signs[1]&&signs[0]===signs[1]){
  let gain=signs[0]>0,dir=gain?'gain':'loss';
  if(sign(joint)===-signs[0])tags.push('Joint response reverses the singleton '+dir);
  else if(sign(J)===signs[0])tags.push('Super-additive '+dir);
  else if(sign(J)===-signs[0])tags.push('Subadditive '+dir+' / buffering');
 }else if(signs[0]*signs[1]<0)tags.push('Opposing singleton directions');
 if(reversalA&&reversalB)tags.push('Reciprocal sign epistasis');else if(reversalA||reversalB)tags.push('Sign epistasis ('+(reversalA?'A':'B')+' reverses)');
 else if(sign(J)!==0)tags.push('No sign reversal at chosen tolerance');
 return {valid:true,A,B,AwithB,BwithA,J,sum,joint,expected:a+b-z,reversalA,reversalB,tags,signs};
}
export function paths(v,maximize=true){let s=maximize?1:-1;let p=[[0,1,3],[0,2,3]];return p.map(indices=>({indices,deltas:[v[indices[1]]-v[indices[0]],v[indices[2]]-v[indices[1]]],accessible:s*(v[indices[1]]-v[indices[0]])>0&&s*(v[indices[2]]-v[indices[1]])>0}))}
export function averageEffects(v,pA,pB){let {A,B,J}=classifyFace(v);return {mean:v[0]+A*pA+B*pB+J*pA*pB,avgA:A+J*pB,avgB:B+J*pA,thresholdA:J?-A/J:null,thresholdB:J?-B/J:null}}
export function tagsHTML(v,tolerance=0){let k=classifyFace(v,tolerance);return k.tags.map(t=>'<span class="epi-tag '+(t.includes('Reciprocal')||t.includes('Sign epistasis')?'sign-epi':t.includes('Subadditive')?'sub-epi':t.includes('Super-additive')?'super-epi':'')+'">'+t+'</span>').join('')}
