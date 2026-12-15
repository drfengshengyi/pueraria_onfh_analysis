"""Reproduce S9g-i from the supplied donor-level inputs and full result tables."""
from pathlib import Path
import csv,gzip,statistics
import numpy as np
here=Path(__file__).resolve().parent
base=here.parent/'results'/'tables'
dest=here/'recalculated'
dest.mkdir(exist_ok=True)
def read(p):
 with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8-sig',newline='') as f:
  return list(csv.DictReader(f,delimiter='\t'))
def ts(s):return read(next(base.glob(s+'_*.tsv')))
def save(s,rows):
 with (dest/(s+'.tsv')).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
  w.writeheader();w.writerows(rows)
 print(s,len(rows))
def rank(x):
 _,j,n=np.unique(x,return_inverse=True,return_counts=True)
 return (np.cumsum(n)-.5*(n-1))[j]
def partial(x,y,z):
 a=np.column_stack([rank(x),rank(y)])
 e=a-z@np.linalg.lstsq(z,a,rcond=1e-11)[0]
 return float(np.corrcoef(e.T)[0,1])
covariates='log1p_umi log1p_genes percent_mt subtype_arterial subtype_capillary subtype_venous subtype_lymphatic function_immediate_early_stress function_cell_cycle'.split()
cells=read(here/'inputs'/'derived_cell_values.tsv.gz')
gdata=read(here/'inputs'/'arterial_top_genes.tsv.gz')
pairs=[(cells[int(r['row_1based'])-1],r) for r in gdata]
donors=sorted({x['donor'] for x,r in pairs})
assert donors==['onfh1','onfh3','onfh5','onfh6']
assert len({r['row_1based'] for r in gdata})==len(pairs)==319 and all(x['arterial']=='1' for x,y in pairs)
groups={d:[(x,y) for x,y in pairs if x['donor']==d] for d in donors}
wt={r['gene']:float(r['weight']) for r in ts('S5d') if r['program']=='P3'}
omit={'ICAM1','SELE','TNFAIP3','CXCL8'}
assert len(wt)==100 and omit<set(wt)
scores=[]
for d in donors:
 rows=groups[d]
 xx=lambda k:np.array([float(x[k]) for x,g in rows])
 zz=np.column_stack([np.ones(len(rows))]+[rank(xx(k)) for k in covariates])
 bg=np.array([float(g['mean1535']) for x,g in rows])
 target=xx('PPARG')
 val=dict(donor=d,n_cells=len(rows),rho_LODO=partial(target,xx('P3'),zz))
 for code in ('weighted100','equal100','weighted96'):
  genes=sorted(k for k in wt if k not in omit or code!='weighted96')
  a=np.array([wt[k] if code!='equal100' else 1. for k in genes])
  m=np.array([[float(g[k]) for k in genes] for _,g in rows])
  val['rho_'+code]=partial(target,m@(a/a.sum())-bg,zz)
 check=next(r for r in ts('S9a') if r['program']=='P3' and r['donor']==d)
 assert max(abs(val[k]-float(check[v])) for k,v in zip(list(val)[2:],('PPARG_NMF','PPARG_weighted_centered','PPARG_equal_centered')))<1e-10
 scores.append(val)
scores.append(dict(donor='median',n_cells=len(pairs),**{k:statistics.median(row[k] for row in scores) for k in list(val)[2:]}))
save('S9g',scores)
# Keep the full original multiplicity adjustment for both permutation sequences.
orig=ts('S9d')
prec=[r for r in ts('S9f') if r['weight']=='top100']
assert len(prec)==42
for run in ('primary_200000','check_200000'):
 u=1.
 for j,r in enumerate(sorted(prec,key=lambda x:float(x[run+'_p']),reverse=True)):
  u=min(u,len(prec)*float(r[run+'_p'])/(len(prec)-j))
  assert abs(u-float(r[run+'_q_BH']))<1e-12
both=[]
for r in orig:
 name=r['representation']
 count=int(r['evaluable'])
 npos,nneg=map(int,r['signs'].split('/'))
 rho=float(r['median_rho'])
 flag=count>=4 and abs(rho)>=0.15 and max(npos,nneg)/count>=.75
 assert flag==bool(int(r['passes_descriptive_filter'])) and count==npos+nneg
 ox=next(b for b in prec if b['contrast'].endswith('_oxLDL') and b['indicator']==name)
 bone=next(b for b in prec if b['contrast'].startswith('GSE60332') and b['indicator']==name)
 assert all(abs(float(a)-float(b))<1e-12 for a,b in [(r['bone_q'],bone['primary_200000_q_BH']),(r['KD_oxLDL_q'],ox['primary_200000_q_BH']),(r['KD_oxLDL'],ox['centered'])])
 good=float(r['KD_oxLDL_q'])<.05
 both.append(dict(indicator=name,donors=count,median_rho=rho,positive=npos,negative=nneg,screen=('yes' if flag else 'no') if count>=4 else 'NE',
  KD_oxLDL=r['KD_oxLDL'],KD_q_BH=r['KD_oxLDL_q'],KD_q_BY=ox['primary_200000_q_BY'],KD_check_q_BH=ox['check_200000_q_BH'],KD_check_q_BY=ox['check_200000_q_BY'],
  joint_posthoc=('yes' if flag and good else 'no') if count>=4 else 'NE',hydrocortisone=r['bone'],HC_q_BH=r['bone_q'],HC_q_BY=bone['primary_200000_q_BY']))
save('S9h',both)
joint=[r for r in ts('S10k') if r['in_P3_top100']==r['migration_regulation']==r['adhesion']=='1']
matrix=set(next(r for r in ts('S10b') if r['program']=='P3' and r['GO_ID']=='GO:0007160')['genes'].split('|'))
hits=[]
for row in sorted(joint,key=lambda r:int(r['P3_rank'])):
 k=row['gene']
 counts={d+'_of_'+str(len(group)):sum(float(y[k])>0 for x,y in group) for d,group in groups.items()}
 hits.append(dict(gene=k,P3_rank=row['P3_rank'],in_panel=int(k in omit),GO_0007160=int(k in matrix),**counts,detected=sum(counts.values()),n_cells=len(pairs),fraction=sum(counts.values())/len(pairs)))
save('S9i',hits)
