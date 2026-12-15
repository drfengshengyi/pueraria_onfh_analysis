"""Offline exact over-representation analysis. Needs only Python >=3.10."""
from pathlib import Path
from functools import lru_cache
from math import comb,isclose
import csv
ROOT=Path(__file__).resolve().parent.parent
I=ROOT/'inputs';O=ROOT/'recalculated';O.mkdir(exist_ok=True)
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f,delimiter='\t'))
def dump(p,rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
@lru_cache(None)
def tail(N,M,n,k):
    # Sum in exact integer arithmetic before floating point division.
    if k<=max(0,n+M-N):return 1.
    return sum(comb(M,j)*comb(N-M,n-j) for j in range(k,min(n,M)+1))/comb(N,n)
def adjust(rows):
    last=1.
    for j,r in reversed(list(enumerate(sorted(rows,key=lambda r:r['p']),1))):
        last=min(last,r['p']*len(rows)/j)
        r['q_BH']=last
        r['q_lt_0.05']=int(last<.05)
def run():
    a,d,e,c=(read(next((ROOT.parents[1]/'results'/'tables').glob(s+'*'))) for s in ('S5a','S5d','S5e','S1c'))
    programs=['P'+str(i) for i in range(1,7)]
    U={r['gene'] for r in a}; panel={r['gene'] for r in e if r['panel']=='inflammatory_adhesion' and r['used_in_frozen_score']=='True'}
    candidates={r['gene'] for r in c}
    assert len(candidates)==32 and not U&candidates and len(U)==1500 and len(a)==9000 and len(d)==600
    ranked={}
    for prog in programs:
        ref=sorted([r for r in a if r['program']==prog],key=lambda r:int(r['rank']))
        top=sorted([r for r in d if r['program']==prog],key=lambda r:int(r['rank']))
        assert [int(r['rank']) for r in ref]==list(range(1,1501))
        assert {r['gene'] for r in ref}==U and len(top)==100
        assert all(r['gene']==s['gene'] and r['rank']==s['rank'] and isclose(float(r['weight']),float(s['weight']),rel_tol=1e-10) for r,s in zip(ref,top))
        assert all(float(ref[j-1]['weight'])>float(ref[j]['weight']) for j in [50,100,150])
        ranked[prog]=[r['gene'] for r in ref]
    drop=panel & set(ranked['P3'][:100]);assert drop=={'ICAM1','SELE','TNFAIP3','CXCL8'}
    print('S5a/d ranks match. S1c targets absent. Shared genes',sorted(drop))
    mapping=read(I/'mapping.tsv');mapped={r['gene'] for r in mapping if int(r['all_BP'])>0}
    assert {r['gene'] for r in mapping}==U
    terms={r['GO_ID']:(r['term'],set(r['genes'].split('|'))) for r in read(I/'term2genes.tsv')}
    assert set().union(*(g for t,g in terms.values()))==mapped and drop<=mapped
    for r in mapping:
        for prog in programs:r[prog+'_rank']=ranked[prog].index(r['gene'])+1
        r['omit4']=int(r['gene'] in drop)
    dump(O/'S10g_mapping.tsv',mapping)
    summary=[];allruns={}
    # Match the statistical family across all comparisons, including the four-gene omission.
    for tag,filename,top,universe,excl in [
      ('main','S10b_main',100,mapped,set()),('omit4','S10c_omit4',100,mapped,drop),
      ('all1500','S10d_all1500',100,U,set()),('top50','S10e_top50',50,mapped,set()),
      ('top150','S10f_top150',150,mapped,set())]:
        bg=universe-excl;N=len(bg); rows=[]
        for prog in programs:
            raw=set(ranked[prog][:top])-excl
            Q=raw&bg;n=len(Q)
            for t,(name,genes) in terms.items():
                members=genes&bg;M=len(members)
                if not 10<=M<=500: continue
                hits=members&Q;k=len(hits)
                rows.append(dict(analysis=tag,program=prog,GO_ID=t,term=name,k=k,n=n,M=M,N=N,fold=k*N/(n*M),
                   p=tail(N,M,n,k),q_BH=None,**{'q_lt_0.05':None},genes='|'.join(g for g in ranked[prog][:top] if g in hits)))
        adjust(rows)
        rows.sort(key=lambda r:(r['program'],r['p'],r['GO_ID']))
        dump(O/(filename+'.tsv'),rows);allruns[tag]=rows
        for prog in programs:
            group=[r for r in rows if r['program']==prog];r=group[0]
            raw=set(ranked[prog][:top])-excl
            summary.append(dict(analysis=tag,program=prog,selected=len(raw),annotated=len(raw&mapped),n=r['n'],N=N,
                terms=len(group),family_tests=len(rows),significant=sum(x['q_BH']<.05 for x in group),
                smallest_p_term=r['term'],GO_ID=r['GO_ID'],k=r['k'],M=r['M'],fold=r['fold'],p=r['p'],q_BH=r['q_BH']))
            print(tag,prog,r['n'],summary[-1]['significant'],r['term'],round(r['fold'],2),'%.5g'%r['q_BH'])
    dump(O/'S10a_summary.tsv',summary)
    focus=['GO:0030334','GO:0006950','GO:0007155','GO:0006979','GO:0006954','GO:0001666','GO:0001525','GO:0030198','GO:0006629','GO:0045601','GO:0072359','GO:0030155','GO:0050900']
    dump(O/'S10h_P3_P5.tsv',[r for tag,rows in allruns.items() for r in rows if r['program'] in ('P3','P5') and r['GO_ID'] in focus])
    dump(O/'S10i_significant.tsv',[r for r in allruns['main'] if r['q_BH']<.05] or [dict.fromkeys(allruns['main'][0],'')])
if __name__=='__main__':run()
