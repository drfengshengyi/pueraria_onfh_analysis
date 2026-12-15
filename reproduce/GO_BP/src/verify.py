"""Recount from ranked features and cross-check exact probabilities with SciPy."""
import csv,sys
from pathlib import Path
import numpy as np
import scipy
from scipy.stats import hypergeom,false_discovery_control,fisher_exact
from functools import lru_cache
R=Path(__file__).resolve().parent.parent
def read(folder,fn):
    with next((R/('recalculated' if folder=='results' else folder)).glob(fn+'*')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
a=read('../../results/tables','S5a')
genes={r['gene'] for r in a}
terms={r['GO_ID']:set(r['genes'].split('|')) for r in read('inputs','term2genes')}
U=set().union(*terms.values())
assert len(U)==1373
ranks={p:{r['gene']:int(r['rank']) for r in a if r['program']==p} for p in {r['program'] for r in a}}
log=['Independent statistics check using Python '+sys.version.split()[0]+', SciPy '+scipy.__version__+' and NumPy '+np.__version__]
def validate(tag,rows,pvals):
    qvals=false_discovery_control(pvals,method='bh')
    rp=np.array([float(r['p']) for r in rows]);rq=np.array([float(r['q_BH']) for r in rows])
    assert np.allclose(pvals,rp,rtol=2e-11,atol=1e-15) and np.allclose(qvals,rq,rtol=2e-11,atol=1e-15)
    assert ((qvals<.05)==(rq<.05)).all()
    log.append('%s: %d tests. Max |dp|=%.3g, max |dq|=%.3g. BH q<0.05: %d. PASS'%(tag,len(rows),np.max(abs(rp-pvals)),np.max(abs(rq-qvals)),sum(qvals<.05)))
for tag,kmax in zip('bcdef',[100,100,100,50,150]):
    rows=read('results','S10'+tag+'_')
    bg=genes if tag=='d' else U
    if tag=='c':bg=bg-{'ICAM1','SELE','CXCL8','TNFAIP3'}
    sets={p:{g for g in bg if rg[g]<=kmax} for p,rg in ranks.items()}
    eligible={t for t,m in terms.items() if 10<=len(m&bg)<=500}
    assert len(rows)==len(eligible)*6==len({(r['GO_ID'],r['program']) for r in rows})
    for r in rows:
        G=terms[r['GO_ID']]&bg;Q=sets[r['program']];hit=G&Q
        assert r['GO_ID'] in eligible
        assert (len(hit),len(Q),len(G),len(bg))==tuple(int(r[c]) for c in ['k','n','M','N'])
        assert hit==set(filter(None,r['genes'].split('|')))
        assert abs(float(r['fold'])-(len(hit)/len(Q))/(len(G)/len(bg)))<1.e-12
    v=lambda col:np.array([int(r[col]) for r in rows])
    validate('S10'+tag,rows,hypergeom.sf(v('k')-1,v('N'),v('M'),v('n')))
@lru_cache(None)
def p_f(a,b,c,d):return fisher_exact([[a,b],[c,d]],alternative='two-sided').pvalue
sets={p:{g for g in U if rg[g]<=100} for p,rg in ranks.items()}
A,B=sets['P3']-sets['P5'],sets['P5']-sets['P3']
rows=read('results','S10j_');pvals=[]
for r in rows:
    G=terms[r['GO_ID']]
    pvals.append(p_f(len(A&G),len(A-G),len(B&G),len(B-G)))
    assert (len(A&G),len(B&G))==(int(r['P3_only_hit']),int(r['P5_only_hit']))
validate('S10j',rows,np.array(pvals))
print('\n'.join(log));(R/'QA_statistics.txt').write_text('\n'.join(log)+'\n',encoding='utf-8')
