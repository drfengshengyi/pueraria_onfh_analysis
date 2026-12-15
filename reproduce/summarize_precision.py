"""Generate S9f from S3a and the second random sequence. Run recalculate_permutations.py --check-seed first."""
from recalculate_permutations import rows,save,index,inn,out
def key(r):return r['definition'],r['contrast'],r['representation']
def centered(table):return {key(r):r for r in table if r['adjustment']=='union1535_centered'}
initial=centered(rows(inn/'S3a_initial2000.tsv'))
primary=centered(rows(index['S3a']))
check=centered(rows(out/'S3a_check_seed.tsv'))
assert len(primary)==84 and primary.keys()==initial.keys()==check.keys()
summary=[]
for k,m in primary.items():
 r=dict(weight=k[0],contrast=k[1],indicator=k[2],centered=m['observed_response'])
 for label,lookup in [('initial_2000',initial),('primary_200000',primary),('check_200000',check)]:
  v=lookup[k]
  assert abs(float(v['observed_response'])-float(r['centered']))<1e-11
  for dest,src in [('p','p_conditional_weight_reference'),('q_BH','q_BH_42'),('q_BY','q_BY_42')]:
   r[label+'_'+dest]=v[src]
 summary.append(r)
save('S9f',summary)
