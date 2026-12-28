"""Extract public, non-personal experimental records from GEO deposits.
Usage: python scripts/prepare-public-reference.py /path/to/downloads
Expected files fas1.xlsx and compass.csv.gz as cited in output metadata.
"""
import csv,gzip,collections,json,sys,math,re,hashlib,pathlib,statistics
import openpyxl
src=pathlib.Path(sys.argv[1]); out=pathlib.Path('dist/public-reference-data'); out.mkdir(exist_ok=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write(name,x): (out/name).write_text(json.dumps(x,separators=(',',':'),allow_nan=False))
f=src/'fas1.xlsx'
ws=openpyxl.load_workbook(f,read_only=True,data_only=True).active; rows=list(ws.values); h=rows.pop(0)
wt=next(x[0] for x in rows if x[2]==0)
axes=sorted({m for x in rows for m in x[1].split(';') if m},key=lambda s:(int(s.split('-')[1]),s))
positions=sorted({int(m.split('-')[1]) for m in axes})
alleles=[[m for m in axes if int(m.split('-')[1])==pos] for pos in positions]
assert len(positions)==11 and sorted(map(len,alleles))==[1]*10+[2]
records={}
for row in rows:
    ms=row[1].split(';') if row[1] else []; bits=[]; seq=list(wt)
    for opts,pos in zip(alleles,positions):
        active=[i+1 for i,m in enumerate(opts) if m in ms]; assert len(active)<=1; bits.append(active[0] if active else 0)
        if active:
            a,p,b=opts[active[0]-1].split('-'); assert seq[pos-1]==a; seq[pos-1]=b
    # source labels relative to reference sequence; compare literal sequence.
    assert ''.join(seq)==row[0]
    key=''.join(map(str,bits)); assert key not in records
    # Reporting calibration from author code (ancestral exon inclusion ~96%).
    # GEO deposits fraction-scale estimates, including >1 assay calibration overshoot.
    vals=[float(row[h.index(k)]) for k in ['Mean.PSI','PSI.Standard.Deviation','Mean.ES']]
    reps=[float(row[h.index('PSI.'+str(i))]) for i in range(1,10)]
    assert abs(statistics.mean(reps)-vals[0])<1e-10
    assert abs(statistics.stdev(reps)-vals[1])<1e-10
    records[key]=[*[round(100*x,7) for x in vals[:2]],round(vals[2],7)]
assert len(records)==3072
write('fas.json',{'dataset':'FAS exon 6','title':'FAS exon 6 combinatorial splicing landscape','doi':'10.1016/j.cell.2018.12.010','geo':'GSE111316','source':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111316/suppl/GSE111316_Processed_Data_File_01.xlsx','method':'https://github.com/lehner-lab/Scaling_Law/blob/master/003_HEK293_Phylogeny_Library_Analysis/002_psi_scores.md','sha256':sha(f),'reference':wt,'positions':positions,'alleles':alleles,'records':records,'fields':['100 × Mean.PSI (calibrated exon inclusion estimate, may exceed 100)','100 × PSI.Standard.Deviation','Mean.ES (relative enrichment)'],'replicates':9,'n':len(records)})
# Process exact MAPT/SMN2 style and other MANE-canonical sequence-matched quartets.
# Only main MANE rows with same wild-type construct ID and transcript/event.
p=src/'compass.csv.gz'; cells=['HeLa','K562','MCF7','HMC3','HEK']; groups=collections.defaultdict(dict); duplicates=set(); n=0
def mutations(s):return tuple(sorted((x.strip() for x in s.split(';') if x.strip()!='none'),key=lambda x:int(x.split(':')[0])))
def value(r,c):
    try:
        y=float(r[c+'_pooled_psi_raw']); a=float(r[c+'_pooled_included']); b=float(r[c+'_pooled_excluded']); t=float(r[c+'_total_pooled'])
        if not all(map(math.isfinite,(y,a,b,t))) or min(a,b)<0 or t<100 or abs(a+b-t)>1e-4 or abs(a/t-y)>1e-7 or not 0<=y<=1:return None
        return [round(100*y,6),round(t,4)]
    except (ValueError,TypeError,ZeroDivisionError):return None
with gzip.open(p,'rt') as fi:
 for r in csv.DictReader(fi):
    n+=1
    if r['source_table']!='main' or r['transcript_class']!='MANE' or not r['wt_reference']:continue
    try:key=(r['event_id_161'],r['transcript_id'],str(int(float(r['wt_reference']))))
    except ValueError:continue
    try:m=mutations(r['snp'])
    except ValueError:continue
    if len(m)>2 or not all(re.fullmatch(r'\d+:[ACGT]>[ACGT]',s) for s in m):continue
    if len(m)!=len(set(x.split(':')[0] for x in m)):continue
    if m in groups[key]:duplicates.add((key,m));continue
    groups[key][m]=[r['Reference'],r['gene_exon'],r['event_id'],r['full_seq'],r['variant_hg38'],[value(r,c) for c in cells],len(r['intron1']),len(r['exon'])]
def check_seq(wt,mut,seq):
    pred=list(wt)
    for v in mut:
        i,change=v.split(':');i=int(i); a,b=change.split('>')
        if not 0<=i<len(pred) or pred[i]!=a:return False
        pred[i]=b
    return ''.join(pred)==seq
faces=[]; skip=collections.Counter()
for key,rows in groups.items():
    base=rows.get(())
    if not base or base[0]!=key[2] or (key,()) in duplicates:continue
    for m,d in rows.items():
        if len(m)!=2:continue
        res=[base,rows.get((m[0],)),rows.get((m[1],)),d]
        if any(r is None for r in res) or any((key,a) in duplicates for a in [(),(m[0],),(m[1],),m]):skip['missing_or_duplicate_corner']+=1;continue
        if not all(check_seq(base[3],a,r[3]) for a,r in zip([(),(m[0],),(m[1],),m],res)):skip['sequence_mismatch']+=1;continue
        panels=[]
        for idx,c in enumerate(cells):
            v=[r[5][idx] for r in res]
            panels.append([*[k[0] for k in v],*[k[1] for k in v]] if all(k is not None for k in v) else None)
        if not any(v is not None for v in panels):skip['no_cell_complete_at_100_reads']+=1;continue
        faces.append([base[1],base[2],key[0],key[1],m[0],m[1],res[1][4],res[2][4],[r[0] for r in res],panels,base[6],base[7]])
# Preserve all eligible complete quartets; stable gene/order sorting.
faces.sort(key=lambda r:(r[0],r[2],r[4],r[5]))
write('compass.json',{'dataset':'COMPASS human splicing MPRA','doi':'https://pmc.ncbi.nlm.nih.gov/articles/PMC12633039/','geo':'GSE307247','source':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307247/suppl/GSE307247_Processed_PSIs_All_Cells_with_SI.csv.gz','sha256':sha(p),'nSourceRows':n,'criteria':'main MANE, exact WT construct ID/event/transcript, complete unique four corners, literal 161 nt sequence verification from WT, minimum 100 pooled reads each corner per cell, PSI raw checked against included/total','cells':cells,'fields':['gene exon','hg38 exon event','hg38 construct event','transcript','construct factor A','construct factor B','hg38 A','hg38 B','source reference row IDs 00,10,01,11','per-cell corners PSI % then pooled read totals 00,10,01,11 or null','left intron length','exon length'],'faces':faces,'skipped':dict(skip)})
print('FAS',len(records),'high confidence SD < 10',sum(x[1]<10 for x in records.values()),'overshoot',sum(x[0]>100 for x in records.values()))
print('COMPASS',n,'source rows',len(faces),'sequence matched faces',len({r[0].split(' exon ')[0] for r in faces}),'genes',sum(v is not None for p in faces for v in p[9]),'cell-specific quartets',skip)
print('Best examples')
flat=[(abs(v[3]-v[1]-v[2]+v[0]),r[0],r[4],r[5],c,v[:4]) for r in faces for c,v in zip(cells,r[9]) if v]
print(*sorted(flat,reverse=True)[:6],sep='\n')
