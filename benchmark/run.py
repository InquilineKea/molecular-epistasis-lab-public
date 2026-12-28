#!/usr/bin/env python3
"""Leakage-safe LO(G)O COMPASS benchmark; Python 3 + NumPy only.
Usage: OPENBLAS_NUM_THREADS=1 python benchmark/run.py /path/compass.csv.gz
The public reporter source is read locally; all generated artifacts are public.
"""
import csv,gzip,json,hashlib,sys,re,itertools,collections,pathlib,math
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parents[1]; OUT=ROOT/'docs/benchmark-data'
OUT.mkdir(exist_ok=True)
BUDGETS=[0,1,2,4,8,16]; SEEDS=[17,29,43,71,101]; ALPHAS=[.01,.1,1,10]
MODELS=['cell mean','additive','pair ridge']; DESIGNS=['balanced random','D-optimal','residual-guided']
def digest(b):return hashlib.sha256(b).hexdigest()
def write(name,obj): (OUT/name).write_text(json.dumps(obj,allow_nan=False,separators=(',',':')))
def f(x):return None if not np.isfinite(x) else round(float(x),6)
def mean(x):return float(np.mean(x)) if len(x) else float('nan')
def j(y):return y[...,0]-y[...,1]-y[...,2]+y[...,3]
assert j(np.array([10,8,6,7]))==3
d=json.loads((ROOT/'docs/public-reference-data/compass.json').read_text())
source=pathlib.Path(sys.argv[1]); assert digest(source.read_bytes())==d['sha256']
ids={str(i) for r in d['faces'] for i in r[8]}
raw={}
with gzip.open(source,'rt') as h:
 for r in csv.DictReader(h):
  if r['Reference'] in ids:
   assert r['Reference'] not in raw
   raw[r['Reference']]=r
assert set(raw)==ids
assert len({r['full_seq'] for r in raw.values()})==len(raw), 'Duplicate sequences need explicit replicate aggregation before sampling'
genes=sorted({r[0].split(' exon ')[0] for r in d['faces']}); parent={g:g for g in genes}
def root(g):
 while parent[g]!=g:
  parent[g]=parent[parent[g]];g=parent[g]
 return g
def union(a,b):
 a,b=root(a),root(b)
 if a!=b:parent[max(a,b)]=min(a,b)
owner={}; refs={}; intervals=collections.defaultdict(set); obs={}; faces=[]; duplicates=0
for r in d['faces']:
 gene=r[0].split(' exon ')[0]; wt=r[8][0]; members=[raw[i] for i in r[8]]
 base=members[0]; seq=base['full_seq']; assert len(seq)==161
 edits=[(),(r[4],),(r[5],),tuple(sorted([r[4],r[5]]))]
 for i,m,ed in zip(r[8],members,edits):
  pred=list(seq)
  for edit in ed:
   p,subst=edit.split(':');a,b=subst.split('>');p=int(p);assert pred[p]==a;pred[p]=b
  assert ''.join(pred)==m['full_seq']
  for token in [('row',i),('wt',wt),('event',r[2]),('transcript',r[3]),('insert',digest(m['full_seq'].encode()))]:
   if token in owner:union(gene,owner[token])
   owner[token]=gene
 chrom,span,strand=r[2].split(':');lo,hi=map(int,span.split('-'));intervals[chrom].add((lo,hi,gene))
 for ci,panel in enumerate(r[9]):
  if panel is None:continue
  keys=[]
  for k,(rid,ed) in enumerate(zip(r[8],edits)):
   # Repeated exact insert in the same library may have independently measured IDs.
   # Same ID × cell is one observation. Identical insert hashes are grouped across genes.
   key=(rid,ci); keys.append(key)
   record=(gene,r[2],wt,ed,r[10],r[11],float(panel[k]),float(panel[k+4]),ci)
   if key in obs:
    assert obs[key]==record,(key,obs[key],record)
    duplicates+=1
   else:obs[key]=record
  faces.append((gene,ci,tuple(keys)))
for chrom,ivs in intervals.items():
 active=[]
 for lo,hi,g in sorted(ivs):
  active=[(h,x) for h,x in active if h>=lo]
  for h,x in active:union(g,x)
  active.append((hi,g))
groups=collections.defaultdict(list)
for g in genes:groups[root(g)].append(g)
groups=dict(sorted(groups.items()))
# Build fixed, bounded input features, no fitted transform or response data.
def base_features(wt,left,exon,cell):
 s=raw[wt]['full_seq']; enc=[float(cell==i) for i in range(5)]
 # WT sequence composition and literal motif indicators immediately at exon boundaries.
 gc=lambda x:(x.count('G')+x.count('C'))/max(1,len(x))
 b=[1]+enc+[left/161,exon/161,(161-left-exon)/161,gc(s),gc(s[left:left+exon]),gc(s[:left]),gc(s[left+exon:])]
 for p in [left-2,left-1,left,left+exon-1,left+exon,left+exon+1]:
  nt=s[p] if 0<=p<len(s) else '-'
  b.extend(float(nt==x) for x in 'ACGT')
 return np.array(b)
def edit_features(ed,left,exon):
 p,sub=ed.split(':');p=int(p);a,b=sub.split('>')
 end=left+exon
 # Position relative to each boundary and substitution identity.
 return np.array([1,p/160,(p-left)/161,(p-end)/161,
  math.exp(-abs(p-left)/5),math.exp(-abs(p-end)/5),float(left<=p<end)]
  +[float(a+b==x+y) for x in 'ACGT' for y in 'ACGT' if x!=y])
def feature(rec):
 g,event,wt,ed,left,exon,y,dep,c=rec
 base=base_features(wt,left,exon,c)
 a=[edit_features(e,left,exon) for e in ed]
 sx=sum(a,np.zeros(19))
 # Pair terms only when both edits present: symmetric products and separation.
 pair=np.zeros(21)
 if len(a)==2:
  pair[:19]=a[0]*a[1]; pair[19]=abs(a[0][1]-a[1][1]);pair[20]=math.exp(-pair[19]*32)
 return np.r_[base,sx,pair]
G={}; obs_by_group=collections.defaultdict(list); faces_by_group=collections.defaultdict(list)
for key,r in obs.items():obs_by_group[root(r[0])].append(key)
for gene,ci,keys in faces:faces_by_group[root(gene)].append((gene,ci,keys))
for group,keys in sorted(obs_by_group.items()):
 keys=sorted(keys);lookup={k:i for i,k in enumerate(keys)}; records=[obs[k] for k in keys]
 X=np.array([feature(r) for r in records]); y=np.array([r[6] for r in records]); cells=np.array([r[8] for r in records]); dep=np.array([r[7] for r in records])
 ff=faces_by_group[group]; F=np.array([[lookup[k] for k in keys] for _,_,keys in ff])
 gene=np.array([r[0] for r in records]); fc=np.array([x[1] for x in ff]); fg=np.array([x[0] for x in ff])
 assert len(set(keys))==len(keys) and all(root(x)==group for x in gene)
 G[group]=dict(X=X,y=y,cell=cells,depth=dep,F=F,keys=keys,gene=gene,fg=fg,fc=fc,records=records)
# Ensure independently merged groups can't share source IDs, transcript/event or insert hashes.
for token,g in owner.items():assert root(g) in G
split={'source_sha256':d['sha256'],'groups':groups,'n_groups':len(G),'n_genes':len(genes),'n_faces':len(d['faces']),'cell_faces':len(faces),'unique_observations':len(obs),'duplicate_occurrences_removed':duplicates,
 'grouping':'Union all genes sharing source row, WT, transcript, construct event, exact 161-nt sequence SHA256, or overlapping 161-nt genomic windows on either strand. Source row × cell is the observation; repeated insert IDs stay in the same fold.',
 'folds':{},'seed':207,'budget':BUDGETS,'design_seeds':SEEDS,'alpha_grid':ALPHAS,'source_rows':len(raw),'unique_exact_insert_sequences':len({r['full_seq'] for r in raw.values()})}
names=list(G); rng=np.random.default_rng(207)
for held in names:
 train=[g for g in names if g!=held]; perm=rng.permutation(train).tolist()
 split['folds'][held]={'test':held,'inner':[perm[i::5] for i in range(5)]}
 assert held not in perm and len(set(perm))==len(train)
write('split-manifest.json',split)
print('LOCKED',len(G),'groups',len(obs),'observations',len(faces),'cell faces',flush=True)
# Per-group equal weight sufficient statistics (each group gets one vote).
sizes=[6,56,77]
assert next(iter(G.values()))['X'].shape[1]==sizes[-1]
stats={g:(x['X'].T@x['X']/len(x['y']),x['X'].T@x['y']/len(x['y'])) for g,x in G.items()}
allXX=sum(v[0] for v in stats.values()); allXY=sum(v[1] for v in stats.values())
def fit(XX,XY,n,k,alpha):
 # Normalize per group; intercept unpenalized; fixed bounded features.
 p=np.eye(k)*alpha; p[0,0]=1e-9
 return np.linalg.solve(XX[:k,:k]/n+p,XY[:k]/n)
def clip(x):return np.clip(x,0,100)
def evaluate(x,p,seen):
 y=x['y'];mask=~seen; err=p-y;F=x['F'];fc=x['fc'];s=seen[F].sum(axis=1); Jerr=j(np.where(seen,y,p)[F])-j(y[F])
 result={'n':int(mask.sum()),'mae':f(mean(abs(err[mask]))),'rmse':f(math.sqrt(mean(err[mask]**2))),'bias':f(mean(err[mask])),
  'j_n':int((s==0).sum()),'j_mae':f(mean(abs(Jerr[s==0]))),'partial_j_n':int(((s>0)&(s<4)).sum()),'partial_j_mae':f(mean(abs(Jerr[(s>0)&(s<4)]))),
  'cells':{},'strata':{},'genes':{}}
 for ci,cell in enumerate(d['cells']):
  m=mask&(x['cell']==ci); jf=(s==0)&(fc==ci)
  result['cells'][cell]={'n':int(m.sum()),'mae':f(mean(abs(err[m]))),'j_n':int(jf.sum()),'j_mae':f(mean(abs(Jerr[jf])))}
 # No outcome-derived inputs; observed read depth and WT PSI only stratify reported errors.
 wtpsi={ (r[2],r[8]):r[6] for r in x['records'] if len(r[3])==0 }
 for i,r in enumerate(x['records']):
  if not mask[i]:continue
  left,exon=r[4:6]; ed=r[3]; dist=min((min(abs(int(e.split(':')[0])-left),abs(int(e.split(':')[0])-(left+exon))) for e in ed),default=999)
  z=wtpsi.get((r[2],r[8]),float('nan'))
  labels=['depth:'+('100–499' if r[7]<500 else '500–1999' if r[7]<2000 else '2000+'),
    'WT PSI:'+('missing' if not np.isfinite(z) else '0–20' if z<20 else '20–80' if z<80 else '80–100'),
    'edits:'+str(len(ed)), 'variant class:'+('WT' if not ed else 'transition only' if all(e.split(':')[1] in ('A>G','G>A','C>T','T>C') for e in ed) else 'contains transversion'),'splice distance:'+('WT' if not ed else '≤2 nt' if dist<=2 else '3–10 nt' if dist<=10 else '>10 nt')]
  for label in labels:
   a=result['strata'].setdefault(label,[0,0.]);a[0]+=1;a[1]+=abs(err[i])
 result['strata']={k:{'n':v[0],'mae':f(v[1]/v[0])} for k,v in result['strata'].items()}
 for gene in sorted(set(x['gene'])):
  m=mask&(x['gene']==gene); result['genes'][gene]={'n':int(m.sum()),'mae':f(mean(abs(err[m])))}
 return result
# Local Bayesian/ridge correction on frozen population predictions.
# Fixed prior design: intercept, cell, edit number, relative locations, event-local intercept.
# Selection sees feature rows and revealed residuals only; no pool response array in selector.
def adaptation_features(x):
 rec=x['records']; events=sorted({(r[2],r[1]) for r in rec}); lookup={e:i for i,e in enumerate(events)}
 Z=np.zeros((len(rec),10+len(events)))
 for i,r in enumerate(rec):
  Z[i,0]=1;Z[i,1+r[8]]=.7;Z[i,6]=len(r[3])/2;Z[i,7]=x['X'][i,37];Z[i,8]=x['X'][i,38];Z[i,9]=x['X'][i,39]
  Z[i,10+lookup[(r[2],r[1])]]=1
 return Z
def choose(design,Z,C,beta,seen,rng,strata):
 remaining=np.flatnonzero(~seen)
 if design=='balanced random':
  # Select least-represented available cell × edit-count stratum.
  counts=collections.Counter(strata[i] for i in np.flatnonzero(seen))
  minimum=min(counts[strata[i]] for i in remaining)
  return int(rng.choice([i for i in remaining if counts[strata[i]]==minimum]))
 v=np.einsum('ij,jk,ik->i',Z[remaining],C,Z[remaining])
 if design=='residual-guided':
  # Outcome-adaptive heuristic; prioritizes uncertainty near observed model bias.
  v=v*(1+np.abs(Z[remaining]@beta)/25)
 best=remaining[np.flatnonzero(np.isclose(v,v.max(),atol=1e-10,rtol=1e-10))]
 return int(rng.choice(best))
def adapt(x,p,design,seed):
 y=x['y']; Z=adaptation_features(x); C=np.eye(Z.shape[1]); beta=np.zeros(Z.shape[1]); seen=np.zeros(len(y),bool)
 rng=np.random.default_rng(seed); strata=[(r[8],len(r[3])) for r in x['records']]
 rows=[]; order=[]; predictions={}
 for budget in BUDGETS:
  if budget>=len(y):continue
  while len(order)<budget:
   i=choose(design,Z,C,beta,seen,rng,strata)
   assert not seen[i];seen[i]=True;order.append(i)
   z=Z[i];v=C@z;K=v/(1+z@v); beta=beta+K*(y[i]-p[i]-z@beta);C=C-np.outer(K,v)
  pred=clip(p+Z@beta); ev=evaluate(x,pred,seen);ev.update(budget=budget,design=design,seed=seed,queries=[list(x['keys'][i]) for i in order]);rows.append(ev);predictions[budget]=(pred.copy(),seen.copy())
 return rows,predictions
zero=[]; adaptation=[]; model_tuning=[]; common_deltas=[]
for i,held in enumerate(names):
 x=G[held];xx=allXX-stats[held][0];xy=allXY-stats[held][1];n=len(names)-1
 final={}
 for name,k in zip(MODELS,sizes):
  choices=[]
  for alpha in ALPHAS:
   fold_losses=[]
   for val in split['folds'][held]['inner']:
    vx=sum(stats[g][0] for g in val);vy=sum(stats[g][1] for g in val)
    w=fit(xx-vx,xy-vy,n-len(val),k,alpha)
    fold_losses.extend(mean(abs(clip(G[g]['X'][:,:k]@w)-G[g]['y'])) for g in val)
   choices.append(mean(fold_losses))
  a=ALPHAS[int(np.argmin(choices))];w=fit(xx,xy,n,k,a)
  p=clip(x['X'][:,:k]@w);final[name]=p
  r=evaluate(x,p,np.zeros(len(p),bool));r.update(group=held,model=name,alpha=a);zero.append(r)
  model_tuning.append({'group':held,'model':name,'alpha':a,'inner_macro_mae':[f(v) for v in choices]})
 for seed in SEEDS:
  predictions={}
  for design in DESIGNS:
   rows,ps=adapt(x,final['pair ridge'],design,seed); predictions[design]=ps
   for r in rows: r['group']=held;adaptation.append(r)
  for budget in BUDGETS:
   if budget not in predictions[DESIGNS[0]]:continue
   base,mask=predictions[DESIGNS[0]][budget]
   for design in DESIGNS[1:]:
    p,seen=predictions[design][budget]; both=~(mask|seen)
    if both.any():common_deltas.append({'group':held,'seed':seed,'budget':budget,'design':design,'n':int(both.sum()),'delta':f(mean(abs(p[both]-x['y'][both])-abs(base[both]-x['y'][both])))})
 if i%10==0:print('held out',i+1,'/',len(names),held,flush=True)
# report paired group-level bootstrap; seeds averaged inside held-out group.
def summarize(rows):
 by=collections.defaultdict(list)
 for r in rows:
  if r['mae'] is not None:by[r['group']].append(r)
 return {g:{k:f(mean([r[k] for r in rr if r[k] is not None])) for k in ['mae','rmse','bias','j_mae','partial_j_mae']} for g,rr in by.items()}
def summary(by):
 vals=[z['mae'] for z in by.values()]
 return {'groups':len(vals),'mae':f(mean(vals)),'median':f(np.median(vals)),'iqr':[f(v) for v in np.quantile(vals,[.25,.75])],
   'rmse':f(mean([v['rmse'] for v in by.values() if v['rmse'] is not None])),'bias':f(mean([v['bias'] for v in by.values() if v['bias'] is not None])),
   'j_mae':f(mean([v['j_mae'] for v in by.values() if v['j_mae'] is not None])),'j_groups':sum(v['j_mae'] is not None for v in by.values())}
def paired(a,b):
 common=sorted(set(a)&set(b));delta=np.array([a[g]['mae']-b[g]['mae'] for g in common])
 if not len(delta):return None
 r=np.random.default_rng(519); boot=delta[r.integers(0,len(delta),(10000,len(delta)))].mean(axis=1);ci=np.quantile(boot,[.025,.975])
 return {'n':len(delta),'delta':f(delta.mean()),'ci':[f(v) for v in ci],'resolved':bool(len(delta)>=30 and ci[0]*ci[1]>0)}
Z={m:summarize([r for r in zero if r['model']==m]) for m in MODELS}
A={str(b):{m:summarize([r for r in adaptation if r['budget']==b and r['design']==m]) for m in DESIGNS} for b in BUDGETS}
result={'metadata':{k:v for k,v in split.items() if k!='folds'},'models':MODELS,'designs':DESIGNS,'budgets':BUDGETS,'zero':{},'adaptation':{},'paired_zero':{},'paired_adaptation':{},
 'limitations':['QC-selected four-corner reporter subset; not endogenous expression or clinical prediction.','Frozen outer model; nested training-group tuning only. Local correction has fixed unit prior/noise ratio, not optimized on held-out targets.','Response-guided selection is an explicit residual heuristic, not guaranteed optimal; D-optimal and fixed-model information gain coincide for rank-one updates.','Group-macro absolute error in percentage points; groups can merge overlapping genes. Cells and faces are not independent.','Exact sequence hashes used to group, but gene-specific context remains limited to 161-nt reporters.','Precomputed public truth is inspectable; blindness is enforced by offline harness, not browser access control.','Query budgets score unrevealed row × cell units; J only completely unseen faces; partial faces separately.','Paired 95% group bootstrap intervals are descriptive, not adjusted for multiple comparisons.']}
for m,b in Z.items():result['zero'][m]={'summary':summary(b),'groups':b}
for m in MODELS[1:]:result['paired_zero'][m+' vs cell mean']=paired(Z[m],Z['cell mean'])
result['paired_zero']['pair ridge vs additive']=paired(Z['pair ridge'],Z['additive'])
for b,v in A.items():
 result['adaptation'][b]={m:{'summary':summary(data),'groups':data} for m,data in v.items()}
 result['paired_adaptation'][b]={m:paired(v[m],v['balanced random']) for m in DESIGNS[1:]}
result['paired_common_unseen']={}
for b in BUDGETS:
 result['paired_common_unseen'][str(b)]={}
 for m in DESIGNS[1:]:
  grouped=collections.defaultdict(list)
  for r in common_deltas:
   if r['budget']==b and r['design']==m:grouped[r['group']].append(r['delta'])
  a={g:{'mae':mean(v)} for g,v in grouped.items()}
  result['paired_common_unseen'][str(b)][m]=paired(a,{g:{'mae':0} for g in a})
write('results.json',result);write('zero-detail.json',zero)
for b in BUDGETS:write('adaptation-'+str(b)+'.json',[r for r in adaptation if r['budget']==b])
write('common-unseen-detail.json',common_deltas);write('tuning.json',model_tuning)
print('ZERO',json.dumps({m:summary(b) for m,b in Z.items()}),flush=True)
print('16',json.dumps({m:summary(b) for m,b in A['16'].items()}),flush=True)
