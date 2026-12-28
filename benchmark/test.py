"""Independent integrity checks against the public face data and saved manifests."""
import json,pathlib,collections,numpy as np
p=pathlib.Path(__file__).resolve().parents[1]/'docs';b=p/'benchmark-data'
read=lambda f:json.loads((b/f).read_text())
m=read('split-manifest.json');r=read('results.json')
d=json.loads((p/'public-reference-data/compass.json').read_text())
gene_group={gene:g for g,genes in m['groups'].items() for gene in genes}
groups=set(m['groups']);obs=collections.defaultdict(set);faces=collections.defaultdict(set)
for row in d['faces']:
 g=gene_group[row[0].split(' exon ')[0]]
 for cell,values in enumerate(row[9]):
  if values is None:continue
  keys=tuple((rid,cell) for rid in row[8]);obs[g].update(keys);faces[g].add(keys)
assert sum(map(len,obs.values()))==m['unique_observations']
assert sum(map(len,faces.values()))==m['cell_faces']
allkeys=set()
for g in groups:
 assert not allkeys&obs[g];allkeys.update(obs[g])
 split=m['folds'][g];inner=[x for fold in split['inner'] for x in fold]
 assert split['test']==g and len(inner)==len(set(inner)) and set(inner)==groups-{g}
prior={};count=0
for budget in m['budget']:
 for row in read('adaptation-'+str(budget)+'.json'):
  g=row['group'];q=[tuple(v) for v in row['queries']];key=(g,row['design'],row['seed'])
  assert row['budget']==budget and len(q)==len(set(q))==budget
  assert set(q)<=obs[g] and row['n']==len(obs[g])-budget
  assert prior.get(key,[])==q[:len(prior.get(key,[]))]
  prior[key]=q
  # Unseen face count and partial face counts use the same global mask.
  seen=set(q);counts=[len(seen.intersection(face)) for face in faces[g]]
  assert row['j_n']==counts.count(0)
  assert row['partial_j_n']==sum(0<s<4 for s in counts)
  count+=1
for name,x in r['zero'].items():
 assert set(x['groups'])==groups
 assert abs(x['summary']['mae']-np.mean([v['mae'] for v in x['groups'].values()]))<2e-6
fas=read('fas-results.json');assert fas['n']==2048 and fas['face_count']==28160
print('PASS:',len(groups),'locked independent groups,',len(allkeys),'unique observations,',count,'budgeted fits; every query prefix and withheld face count verified')
