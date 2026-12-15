# Recalculate supplementary Tables S8a-S8f from extracted public data. Python 3 / NumPy.
from pathlib import Path
import numpy as np, csv, gzip, statistics,itertools
here=Path(__file__).resolve().parent
o=here/'recalculated'
o.mkdir(exist_ok=True)
frozen=here/'inputs'
def tsv(f):
 with (gzip.open if f.suffix=='.gz' else open)(f,'rt',encoding='utf-8-sig')as fh:return list(csv.DictReader(fh,delimiter='\t'))
def read(k):return tsv(here.parent/next(x['file']for x in tsv(here.parent/'results/table_index.tsv')if x['id']==k))
def save(k,arr):
 with (o/(k+'.tsv')).open('w',encoding='utf-8',newline='')as f:
  wr=csv.DictWriter(f,list(arr[0]),delimiter='\t',lineterminator='\n');wr.writeheader();wr.writerows(arr)
med=statistics.median
ec=tsv(frozen/'derived_cell_values.tsv.gz')
donor=np.array([x['donor']for x in ec])
a=np.array([x['arterial']=='1'for x in ec])
core=np.array([x['core2']=='1' for x in ec])
X={k:np.array([float(x[k])for x in ec])for k in list(ec[0])[3:]}
adj=['log1p_umi','log1p_genes','percent_mt','subtype_arterial','subtype_capillary','subtype_venous','subtype_lymphatic','function_cell_cycle','function_immediate_early_stress']
def rank(b):
 _,inv,c=np.unique(b,return_inverse=True,return_counts=True)
 return (np.cumsum(c)-(c-1)*0.5)[inv]
def partial(scope,keys,covs):
 q=np.stack([rank(X[k][scope])for k in covs+keys],axis=1)
 q-=q.mean(axis=0)
 u=q[:,:len(covs)];v=q[:,len(covs):]
 r=v-u@np.linalg.lstsq(u,v,rcond=1e-8)[0]
 return np.corrcoef(r.T)
existing={(r['donor_id'],r['state'],r['scope']):float(r['adjusted_spearman_v8'])for r in read('S2d')if r['target']=='PPARG'and r['common_eligible']=='True'}
out=[];errors=[]
for label,group,plus in [('all',np.ones_like(a),[]),('arterial',a,[]),('nonarterial',~a,[]),('core2',core,[]),('arterial_plus_R',a,['R']),('arterial_plus_panels',a,['function_inflammatory_adhesion','function_hypoxia_glycolysis','function_barrier_junction'])]:
 for d in ('onfh1','onfh3','onfh5','onfh6'):
  scope=(donor==d)&group
  if scope.sum()<20:continue
  keys=['PPARG','P1','P3','P5']
  if not plus:keys+=['function_inflammatory_adhesion','function_hypoxia_glycolysis','function_barrier_junction']
  mat=partial(scope,keys,adj+plus)
  assert (X['PPARG'][scope]>0).mean()>=.1 and (X['PPARG'][scope]>0).sum()>=5
  rec=dict(scope=label,donor=d,n=int(scope.sum()),PPARG_cells=int((X['PPARG'][scope]>0).sum()))
  for i,k in enumerate(keys[1:],1):
   rec[k]=float(mat[0,i])
   if label in ('all','arterial'):
    errors.append(abs(rec[k]-existing[d,k.replace('function_','baseline_'),label]))
  if not plus:rec.update(P3_vs_inflammation=mat[2,4],P3_vs_hypoxia=mat[2,5],P5_vs_barrier=mat[3,6])
  out.append(rec)

assert len(errors)==48 and max(errors)<1e-10
print('Matched patient correlations',len(errors),max(errors))
save('S8b',out)
paired=[]
for t in ['P1','P3','P5']:
 for first,second in [('arterial','all'),('arterial','nonarterial'),('core2','arterial'),('arterial_plus_R','arterial'),('arterial_plus_panels','arterial')]:
  f,s=[{x['donor']:x[t] for x in out if x['scope']==group}for group in (first,second)]
  overlap=sorted(set(f)&set(s))
  diff=[f[j]-s[j]for j in overlap]
  paired.append(dict(program=t,first=first,second=second,n=len(overlap),donors='|'.join(overlap),median_first=med(f[j]for j in overlap),median_second=med(s[j]for j in overlap),median_paired_difference=med(diff),first_higher=sum(x>0 for x in diff),first_lower=sum(x<0 for x in diff)))
save('S8c',paired)
import numpy as np,gzip,itertools
weights=read('S5a')
univ={x['gene']for x in weights}
panels={x['representation']for x in read('S3d') if x['kind']=='fixed_panel'}
panel={j:{x['gene']:1. for x in read('S5e') if x['panel']==j and x['used_in_frozen_score']=='True'} for j in panels}
tgt={x['gene']for x in read('S1c')}
uni=univ.union(*panel.values())
assert len(uni)==1535 and not tgt.intersection(uni)
def ws(prog,mode):
 if prog in panels:return panel[prog]
 return {x['gene']:float(x['weight']) for x in weights if x['program']==prog and (mode=='all_weights' or int(x['rank'])<=100) and float(x['weight'])>0}
def parse(acc):
 with gzip.open(next(frozen.rglob(acc+'*.tsv.gz')),'rt',encoding='utf-8-sig')as f:
  rd=csv.reader(f,delimiter='\t');labs=next(rd)[1:];data={}
  for s in rd:
   if s[0] not in uni and s[0]!='PPARG':continue
   data[s[0]]=np.array([float(x) if x not in ['NA',''] else np.nan for x in s[1:]])
 return labs,{k:(np.log2(1+v) if acc=='GSE206927' else v)for k,v in data.items()}
def score(d,w):
 g=sorted(w.keys()&d.keys())
 a=np.array([w[i]for i in g]);m=np.stack([d[i] for i in g])
 return np.nansum(m*a[:,None],axis=0)/(np.isfinite(m).T@a)
def ave(d,g):return score(d,dict.fromkeys(g,1.))
def adjust(p,by=False):
 ids=np.argsort(p);q=np.zeros(len(p));coef=sum(1/i for i in range(1,len(p)+1)) if by else 1
 z=1.
 for k in range(len(ids),0,-1):
  j=ids[k-1];z=min(z,p[j]*len(p)*coef/k);q[j]=z
 return q
errors=[]; tests=[];results=[];raw=[]
for acc in ['GSE60332','GSE206927']:
 lab,d=parse(acc);bg=ave(d,uni);bone=acc=='GSE60332'
 print(acc,len(uni&d.keys()))
 if not bone:print('PPARG log values',d['PPARG'])
 def compare(s):return [np.mean(s)] if bone else [np.mean(s[3:6])-np.mean(s[0:3]),np.mean(s[9:12])-np.mean(s[6:9])]
 if not bone:print('PPARG change',compare(d['PPARG']))
 for mode in ['top100','all_weights']:
  for pr in sorted(panel)+['P'+str(i)for i in range(1,7)]:
   w=ws(pr,mode);a=score(d,w)
   for cent in ['raw','union1535_centered']:
    s=a if cent=='raw' else a-bg
    expected={x['sample']:float(x['score'])for x in read('S3c')if (x['dataset'],x['definition'],x['representation'],x['adjustment'])==(acc,mode,pr,cent)}
    errors.extend(abs(s[i]-expected[l])for i,l in enumerate(lab))
    if bone:
     p=sum(abs(s@np.array(signs))>=abs(s.sum())-1e-11 for signs in itertools.product([1,-1],repeat=8))/256
     check=next(x for x in read('S3b') if(x['definition'],x['representation'],x['adjustment'])==(mode,pr,cent))
     tests.append(abs(p-float(check['p_exact_sign_flip'])))
   if pr not in ('P3','P5','inflammatory_adhesion','hypoxia_glycolysis','P1'):continue
   src=[("reference",w)]
   if mode=='top100' and pr=='P3':
    src.append(('exclude_overlap4',{k:v for k,v in w.items()if k not in panel['inflammatory_adhesion']}))
   if pr=='P3' and mode=='top100':src.append(('equal_top100',dict.fromkeys(w,1.)))
   for change,ww in src:
    st=score(d,ww)-bg
    for label,mean in zip(['bone'] if bone else ['KD_NT','KD_oxLDL'],compare(st)):
     rr=dict(contrast=label,program=pr,weights=mode,review_test=change,measured_genes=len(ww.keys()&d.keys()),centered_response=float(mean))
     results.append(rr)
     if pr=='P3' or (mode=='top100' and pr in ('P1','inflammatory_adhesion','P5')): print(label,pr,mode,change,round(mean,4))
    if pr=='P3' and mode=='top100' and change=='reference':print('scores',st.round(4))
    if pr in ('P3','P5') and change=='reference':
     raw.extend(dict(dataset=acc,program=pr,mode=mode,sample=l,raw=float(score(d,ww)[i]),centered=float(st[i]))for i,l in enumerate(lab))
print('S3c',len(errors),max(errors),'S3b',len(tests),max(tests))
qerrors=[]
for mode in ('top100','all_weights'):
 ss=[r for r in read('S3a') if r['definition']==mode and r['adjustment']=='raw'];assert len(ss)==42
 vals=[float(x['p_conditional_weight_reference']) for x in ss]
 for k in ['BH','BY']:
  qerrors.extend(abs(adjust(vals,k=='BY')[i]-float(x['q_'+k+'_42']))for i,x in enumerate(ss))
print('adjustment',len(qerrors),max(qerrors))
lab,d=parse('GSE226627')
dif=[]
for x in read('S6e'):
 j=lab.index(x['compound']);val=score(d,ws(x['program'],x['definition']))[j]
 dif.extend([abs(val-float(x['raw_weighted_log2_response'])),abs(val-ave(d,univ)[j]-float(x['background_centered_response']))])
print('MCF7',len(dif),max(dif))

assert max(errors+tests+dif+qerrors)<1e-10
save('S8d',results)
joint=[]
for r in read('S3a'):
 if r['adjustment']!='union1535_centered':continue
 b=r['dataset']=='GSE60332'
 a=next((x for x in read('S3b')if x['representation']==r['representation'] and x['adjustment']==r['adjustment'] and x['definition']==r['definition']),{})if b else {}
 joint.append(dict(contrast=r['contrast'],program=r['representation'],weight=r['definition'],centered=r['observed_response'],q_BH_42=r['q_BH_42'],q_BY_42=r['q_BY_42'],positive_donors=a.get('positive_donors',''),negative_donors=a.get('negative_donors',''),q_BH_28=a.get('q_BH_28','')))
assert len(joint)==84
save('S8e',joint)
r=read('S2a')
dr=read('S2d')
g={}
for x in dr:
 if x['common_eligible']=='True':g.setdefault((x['scope'],x['target'],x['state']),[]).append(float(x['adjusted_spearman_v8']))
flags=[];out=[];counts={}
for x in r:
 key=(x['scope'],x['target'],x['state']);v=g.get(key,[]);n=len(v)
 assert n==int(x['v8_donors_evaluable'])
 if n:assert abs(med(v)-float(x['v8_median_adjusted_spearman']))<1e-10
 signs=max(sum(z>0 for z in v),sum(z<0 for z in v))/n if n else 0
 flag=(n>=4 and abs(med(v))>=.15 and signs>=.75)
 assert flag==(x['v8_coherent_association_flag']=='True')
 if flag:flags.append(key)
 out.append(dict(scope=key[0],target=key[1],state=key[2],n=n,median=med(v) if n else '',direction_fraction=signs if n else '',flag=int(flag)))

counts=[]
for group in ['all','arterial','capillary','venous','lymphatic','pooled_scopes']:
 for typ in ('P','baseline'):
  a=[x for x in out if (group=='pooled_scopes' or x['scope']==group) and x['state'].startswith(typ)]
  b=[x for x in a if x['n']>=4]
  ts=sorted({x['target']for x in b})
  counts.append(dict(scope=group,kind=typ,pairs=len(a),evaluable=len(b),target_count=len(ts),evaluable_targets='|'.join(ts),
    **{k:sum(x['direction_fraction']>=.75 and abs(x['median'])>=t for x in b)for k,t in [('flags_010',.1),('flags_015',.15),('flags_020',.2),('flags_025',.25)]}))
save('S8a',counts)
pairs=[]
for r in read('S1f'):
 gene=r['gene']
 ev=[x for x in out if x['target']==gene and x['scope']=='arterial' and x['n']>=4]
 def desc(k):
  a=[x for x in ev if x['state'].startswith(k) and x['flag']]
  return '|'.join(x['state']+'='+format(x['median'],'+.4f') for x in a) or ('below_threshold' if ev else 'insufficient_donors')
 pairs.append(dict(compound=r['compound'],gene=gene,pharmacology=r['layer1_pair_evidence_status'],human_endpoint_records=r['layer1_human_endpoint_records'],arterial_max_donors=max(x['n'] for x in out if x['target']==gene and x['scope']=='arterial' and x['state'].startswith('P')),fixed_arterial=desc('baseline'),NMF_arterial=desc('P'),target_perturbation=r['layer4_target_perturbation_matrix'],compound_perturbation=r['layer4_direct_compound_matrix'],pharmacology_evidence_ids=r['layer1_direction_evidence_ids']))
assert len(pairs)==96
save('S8f',pairs)
print('Checked 2240 associations. The files S8a-S8f are in',o)
