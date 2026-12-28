"""Separate single-gene capacity stress test; not cross-gene validation."""
import json,itertools,pathlib,numpy as np
p=pathlib.Path(__file__).resolve().parents[1]/'docs'
d=json.loads((p/'public-reference-data/fas.json').read_text())
keys=sorted(k for k in d['records'] if set(k)<={'0','1'})
assert len(keys)==2048 and len(d['records'])==3072
x=np.array([list(map(int,k)) for k in keys]);y=np.array([d['records'][k][0] for k in keys])
lookup={k:i for i,k in enumerate(keys)}
faces=[]
for a,b in itertools.combinations(range(11),2):
 for k in keys:
  if k[a]=='1' or k[b]=='1':continue
  t=list(k);t[a]='1';ka=''.join(t);t[a]='0';t[b]='1';kb=''.join(t);t[a]='1';kab=''.join(t)
  faces.append([lookup[k],lookup[ka],lookup[kb],lookup[kab]])
F=np.array(faces)
def j(z):return z[:,0]-z[:,1]-z[:,2]+z[:,3]
actual=j(y[F])
bases={deg:np.array([np.prod(2*x[:,comb]-1,axis=1) for size in range(deg+1) for comb in itertools.combinations(range(11),size)]).T for deg in [1,2,3]}
rows=[]
for seed in [17,29,43,71,101]:
 order=np.random.default_rng(seed).permutation(len(x))
 for budget in [16,32,64,128,256]:
  train=order[:budget];mask=np.ones(len(x),bool);mask[train]=False
  unseen=mask[F].all(axis=1)
  for degree,X in bases.items():
   a=X[train];reg=np.eye(a.shape[1])*1;reg[0,0]=1e-9
   w=np.linalg.solve(a.T@a+reg,a.T@y[train])
   pred=X@w;err=pred-y
   rows.append({'seed':seed,'budget':budget,'order':degree,'n':int(mask.sum()),'mae':float(abs(err[mask]).mean()),'j_n':int(unseen.sum()),'j_mae':float(abs(j(pred[F])-actual)[unseen].mean()) if unseen.any() else None})
out={'dataset':'FAS exon 6','scope':'Single-gene within-grid stress test; 2,048 genotypes in declared 11-factor binary subcube, using level 1 at triallelic position 18 and excluding level 2. Full 3,072 available in experiment library. Fixed ridge penalty 1, nested random observation prefixes. Calibrated PSI can exceed 100; not literal percent or generalization to other genes. No across-gene CI.','n':len(keys),'face_count':len(F),'positions':d['positions'],'alleles':[a[0] for a in d['alleles']],'rows':rows}
(p/'benchmark-data/fas-results.json').write_text(json.dumps(out,separators=(',',':')))
print('FAS 2048 states,',len(F),'pair faces;',len(rows),'fit reports')
