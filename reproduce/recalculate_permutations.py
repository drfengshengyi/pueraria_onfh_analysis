"""Recompute S3a, S3i and S6a at 200,000 permutations. Python 3 and NumPy.
Use --background 1500 or 1535 for one family. --save-null also exports raw draws.
Use --check-seed to reproduce the secondary check for the 1,535-gene analysis.
"""
from pathlib import Path
import argparse,csv,gzip,math
import numpy as np
from time import perf_counter
here=Path(__file__).resolve().parent
inn=here/'inputs'
out=here/'recalculated'
out.mkdir(exist_ok=True)
def rows(p):
 with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8-sig',newline='') as fp:
  return list(csv.DictReader(fp,delimiter='\t'))
index={x['id']:here.parent/x['file'] for x in rows(here.parent/'results/table_index.tsv')}
def save(key,records):
 with (out/(key+'.tsv')).open('w',encoding='utf8',newline='') as fp:
  w=csv.DictWriter(fp,delimiter='\t',fieldnames=list(records[0]),lineterminator='\n')
  w.writeheader();w.writerows(records)
def adjust(group,bhname,byname=None):
 p=np.array([float(x['p_conditional_weight_reference'])for x in group])
 m=len(p);order=np.argsort(p)
 raw=p[order]*m/np.arange(1,m+1)
 adj=np.minimum.accumulate(raw[::-1])[::-1][np.argsort(order)]
 for r,q in zip(group,adj):
  r[bhname]=min(1.,float(q))
  if byname:r[byname]=min(1.,float(q)*sum(1/i for i in range(1,m+1)))
def stats(x,y):
 less=int(np.sum(y<x-1e-12));greater=int(np.sum(y>x+1e-12))
 n=len(y);ties=n-less-greater
 return dict(permutations=n,empirical_percentile=100*(less+0.5*ties)/n,
  p_conditional_weight_reference=min(1.,2*(1+min(less,greater)+ties)/(n+1)),
  null_mean=float(y.mean()),null_median=float(np.median(y)),null_sd=float(y.std(ddof=1)),
  null_q025=float(np.quantile(y,.025)),null_q975=float(np.quantile(y,.975)),
  null_less=less,null_equal=ties,null_greater=greater)
def run(bg,check=False,export=False):
 t0=perf_counter()
 key='S3a' if bg==1535 else 'S6a'
 idcol='representation'if bg==1535 else 'program'
 seed=20261214 if check else (20261201 if bg==1535 else 20261028)
 seeds=np.random.SeedSequence(seed).spawn(2)
 records=rows(inn/(key+'_initial2000.tsv'))
 s5d=rows(index['S5d']);s5a=rows(index['S5a']);s5e=rows(index['S5e'])
 universe={r['gene'] for r in s5a}
 panels={r[idcol]for r in records if not r[idcol].startswith('P')}
 universe.update(r['gene']for r in s5e if r['panel']in panels and r['used_in_frozen_score']=='True')
 assert len(universe)==bg and 'PPARG' not in universe
 N=200000
 for a,gse in enumerate(['GSE60332','GSE206927']):
  strata=rows(inn/f'{bg}_{gse}_matching_strata.tsv')
  ge=[r['gene'] for r in strata]
  layer=np.array([int(r['stratum'])for r in strata])
  blocks=[np.flatnonzero(layer==k)for k in sorted(set(layer))]
  raw=rows(next(inn.glob(gse+'_gene*.tsv.gz')))
  col=[i for i in raw[0] if i!='gene']
  data={r['gene']:[float(r[i])for i in col]for r in raw}
  assert ge==sorted(universe&set(data))
  X=np.array([data[g]for g in ge])
  if a==0:eff=X.mean(axis=1,keepdims=True)
  else:
   Q=np.log2(1+X)
   eff=np.column_stack([Q[:,i+3:i+6].mean(1)-Q[:,i:i+3].mean(1) for i in [0,6]])
  rr=[r for r in records if r['dataset']==gse]
  specs=list(dict.fromkeys((r[idcol],r['definition']) for r in rr))
  cond=list(dict.fromkeys(r['contrast']for r in rr))
  if a==1:assert cond[0].endswith('_NT') and cond[1].endswith('oxLDL')
  mat=[]
  for prog,scheme in specs:
   if prog.startswith('P'):
    wt={r['gene']:float(r['weight'])for r in (s5d if scheme=='top100'else s5a)if r['program']==prog}
   else:wt={r['gene']:1. for r in s5e if r['panel']==prog and r['used_in_frozen_score']=='True'}
   mat.append([wt.get(x,0) for x in ge])
  W=np.array(mat);W/=W.sum(1,keepdims=True);obs=W@eff
  rng=np.random.default_rng(seeds[a]);pos=np.arange(len(ge))
  H=np.empty((N,len(specs),1+a))
  def locate(r):
   j=specs.index((r[idcol],r['definition']));k=cond.index(r['contrast'])
   delta=0 if r['adjustment']=='raw'else float(eff[:,k].mean())
   assert abs(obs[j,k]-delta-float(r['observed_response']))<1e-10
   return j,k,delta
  if check:
   # Applying the inverse permutation to effects is equivalent in law to permuting weights.
   for i in range(0,N,500):
    ids=np.empty((500,len(ge)),dtype=np.int32)
    for b in blocks:ids[:,b]=rng.permuted(np.broadcast_to(b,(500,len(b))),axis=1)
    for u in range(eff.shape[1]):H[i:i+500,:,u]=np.einsum('bg,rg->br',eff[:,u][ids],W,optimize=False)
  else:
   for i in range(N):
    for b in blocks:pos[b]=rng.permutation(b)
    H[i]=W[:,pos]@eff
    if i==1999:
     for r in rr:
      j,k,delta=locate(r)
      old=stats(obs[j,k]-delta,H[:2000,j,k]-delta)
      for name,value in old.items():assert abs(float(r[name])-value)<1e-10,(gse,name,r[name],value)
     print(bg,gse,'Initial 2,000 draws verified',flush=True)
  print(bg,gse,N,round(perf_counter()-t0,2),'seconds',flush=True)
  if export:np.savez(out/f'{bg}_{gse}.npz',H=H,specs=specs,contrasts=cond,genes=ge,obs=obs)
  for r in rr:
   j,k,delta=locate(r)
   r.update(stats(obs[j,k]-delta,H[:,j,k]-delta))
 for mode in ['top100','all_weights']:
  for adj in set(r['adjustment']for r in records):
   fam=[r for r in records if r['definition']==mode and r['adjustment']==adj]
   assert len(fam)==(42 if bg==1535 else 18)
   if bg==1535:adjust(fam,'q_BH_42','q_BY_42')
   else:
    adjust(fam,'p_BH_18_program_contrasts','p_BY_18_program_contrasts')
    for c in set(r['contrast']for r in fam):adjust([r for r in fam if r['contrast']==c],'p_BH_six_programs')
 if check:
  save('S3a_check_seed',records)
 else:
  save(key,records)
  if bg==1535:
   fields='dataset contrast definition representation kind adjustment observed_response weight_coverage empirical_percentile q_BH_42 q_BY_42'.split()
   save('S3i',[{k:r[k] for k in fields}for r in records])
if __name__=='__main__':
 cli=argparse.ArgumentParser()
 cli.add_argument('--background',type=int,choices=[1500,1535])
 cli.add_argument('--check-seed',action='store_true')
 cli.add_argument('--save-null',action='store_true')
 a=cli.parse_args()
 if a.check_seed:run(1535,True)
 else:
  for bg in ([a.background] if a.background else [1500,1535]):run(bg,export=a.save_null)
