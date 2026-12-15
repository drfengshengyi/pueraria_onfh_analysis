"""Recalculate S9a-S9e from the shipped derived data. Python 3 and NumPy."""
from pathlib import Path
from itertools import combinations
import csv,gzip,statistics
import numpy as np
here=Path(__file__).resolve().parent
result=here.parent/'results'
outdir=here/'recalculated'
outdir.mkdir(exist_ok=True)
med=statistics.median
def tab(f):
 with (gzip.open if f.suffix=='.gz' else open)(f,'rt',encoding='utf-8-sig',newline='') as h:
  return list(csv.DictReader(h,delimiter='\t'))
index={x['id']:here.parent/x['file']for x in tab(result/'table_index.tsv')}
def t(i):return tab(index[i])
def save(label,rows):
 with (outdir/(label+'.tsv')).open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,delimiter='\t',fieldnames=list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
 print(label,len(rows))
ds=tab(here/'inputs/derived_cell_values.tsv.gz')
gene_data=tab(here/'inputs/arterial_top_genes.tsv.gz')
ar={int(r['row_1based'])-1:r for r in gene_data}
assert len(ar)==len(gene_data)==319
covs='log1p_umi log1p_genes percent_mt subtype_arterial subtype_capillary subtype_venous subtype_lymphatic function_immediate_early_stress function_cell_cycle'.split()
def rank(x):
 u,j,c=np.unique(x,return_inverse=True,return_counts=True)
 return (np.cumsum(c)-.5*(c-1))[j]
def adjust(cols,co):
 M=np.stack([rank(x) for x in cols],axis=1)
 L=np.stack([np.ones(M.shape[0])]+[rank(x) for x in co],axis=1)
 return np.corrcoef(M-L@np.linalg.lstsq(L,M,rcond=1e-11)[0],rowvar=False)
D=['onfh1','onfh3','onfh5','onfh6']
res=[];err=[]
for d in D:
 sel=[i for i,r in enumerate(ds) if r['donor']==d and r['arterial']=='1']

 co=[np.array([float(ds[j][k]) for j in sel]) for k in covs]
 bg=np.array([float(ar[j]['mean1535']) for j in sel])
 pp=np.array([float(ds[j]['PPARG']) for j in sel])
 for pr in ('P1','P3','P5'):
  wt={r['gene']:float(r['weight']) for r in t('S5d') if r['program']==pr}
  genes=sorted(wt)
  wgt=np.array([wt[g] for g in genes])
  assert len(genes)==100 and min(wgt)>0
  expr=np.array([[float(ar[j][g]) for g in genes] for j in sel])
  sc=expr@(wgt/wgt.sum())
  eq=expr.mean(axis=1)
  nmf=np.array([float(ds[i][pr])for i in sel])
  r=adjust([pp,nmf,sc,sc-bg,eq-bg],co)
  expected=float(next(row[pr] for row in t('S8b')if row['scope']=='arterial' and row['donor']==d))
  err.append(abs(r[0,1]-expected))
  res.append(dict(program=pr,donor=d,n=len(sel),feature_count=1535,top_count=(wgt>0).sum(),PPARG_NMF=r[0,1],NMF_weighted_raw=r[1,2],NMF_weighted_centered=r[1,3],PPARG_weighted_raw=r[0,2],PPARG_weighted_centered=r[0,3],PPARG_equal_centered=r[0,4]))
assert max(err)<1e-10
save('S9a',res)
out=[];mat2=t('S2d')
for pr in ('P1','P3','P5','baseline_hypoxia_glycolysis','baseline_inflammatory_adhesion','baseline_barrier_junction'):
 gr={}
 for s in ['all','capillary','venous','arterial']:
  gr[s]={x['donor_id']:float(x['adjusted_spearman_v8'])for x in mat2 if x['scope']==s and x['target']=='PPARG' and x['state']==pr and x['donor_id'] in D and x['common_eligible']=='True'}
  assert len(gr[s])==4
 if pr.startswith('P'):gr['remaining']={x['donor']:float(x[pr]) for x in t('S8b')if x['scope']=='nonarterial'}
 for omit in ['none']+D:
  keep=[s for s in D if s!=omit]
  a=[gr['arterial'][s] for s in keep];c=[gr['capillary'][s] for s in keep];v=[gr['venous'][s]for s in keep]
  event=dict(program=pr,omit=omit,n=len(a),arterial_median=med(a),negative=sum(q<0 for q in a),capillary_median=med(c),venous_median=med(v),remaining_median=med(gr['remaining'][s]for s in keep) if 'remaining'in gr else '',arterial_minus_remaining=med(gr['arterial'][s]-gr['remaining'][s]for s in keep)if 'remaining'in gr else '')
  out.append(event)
save('S9b',out)
details=[]
s3=t('S3c');risk=[]
for pr in ('P1','P3','P5','inflammatory_adhesion','hypoxia_glycolysis'):
 for mode in ['top100','all_weights']:
  score={x['sample']:float(x['score'])for x in s3 if x['definition']==mode and x['representation']==pr and x['adjustment']=='union1535_centered' and x['dataset']=='GSE206927'}
  for cond in ['NT','OxLDL']:
   A=[x for k,x in score.items() if k.startswith(cond+'-NC')];B=[x for k,x in score.items() if k.startswith(cond+'-PPARG KD')]
   assert len(A)==len(B)==3
   contrasts=[]
   for i in range(3):
    for j in range(3):
     val=np.mean([x for k,x in enumerate(B) if k!=j])-np.mean([x for k,x in enumerate(A) if k!=i])
     contrasts.append(val)
     details.append(dict(program=pr,exposure=cond,scheme=mode,control_omitted=[k for k in score if k.startswith(cond+'-NC')][i],KD_omitted=[k for k in score if k.startswith(cond+'-PPARG KD')][j],KD_minus_control=val))
   delta=np.mean(B)-np.mean(A)
   risk.append(dict(program=pr,exposure=cond,scheme=mode,KD_minus_control=delta,delete_one_per_group_min=min(contrasts),delete_one_per_group_max=max(contrasts),same_sign=sum(np.sign(x)==np.sign(delta) for x in contrasts),total=len(contrasts)))
save('S9c',risk)
rks=t('S2d')
qv=t('S8e')
outrows=[]
for key in ['P'+str(i)for i in range(1,7)]+sorted({r['program']for r in qv if not r['program'].startswith('P')}):
 cond=[x for x in rks if x['scope']=='arterial' and x['target']=='PPARG' and x['state'].replace('baseline_','')==key and x['common_eligible']=='True']
 vals=[float(x['adjusted_spearman_v8']) for x in cond]
 signs=str(sum(q>0 for q in vals))+'/'+str(sum(q<0 for q in vals))
 Z=dict(representation=key,evaluable=len(vals),median_rho=med(vals),signs=signs,passes_descriptive_filter=int(len(vals)>=4 and abs(med(vals))>=.15 and max(sum(q>0 for q in vals),sum(q<0 for q in vals))/len(vals)>=.75))
 for tail,short in [('control','bone'),('NT','KD_baseline'),('oxLDL','KD_oxLDL')]:
  b=next(x for x in qv if x['program']==key and x['weight']=='top100'and x['contrast'].endswith(tail))
  Z[short]=float(b['centered']);Z[short+'_q']=float(b['q_BH_42'])
 outrows.append(Z)
assert len(outrows)==14 and len(details)==180
save('S9d',outrows)
save('S9e',details)
