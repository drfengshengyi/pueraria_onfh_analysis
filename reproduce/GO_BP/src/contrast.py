"""Descriptive and exploratory gene-level comparison, conditional on genes unique to P3 or P5."""
from analyze import I,O,read,dump,adjust,comb,lru_cache
@lru_cache(None)
def two_sided(N,M,n,k):
    counts=[comb(M,j)*comb(N-M,n-j) for j in range(max(0,n+M-N),min(n,M)+1)]
    obs=counts[k-max(0,n+M-N)]
    return sum(x for x in counts if x<=obs)/comb(N,n)
def run():
    mapping=read(O/'S10g_mapping.tsv')
    raw={p:{r['gene'] for r in mapping if int(r[p+'_rank'])<=100} for p in ['P3','P5']}
    U={r['gene'] for r in mapping if int(r['all_BP'])>0}
    p3,p5=raw['P3']&U,raw['P5']&U
    A,B=p3-p5,p5-p3
    print('Intersection raw',len(raw['P3']&raw['P5']),'annotated',len(p3&p5),'unique',len(A),len(B))
    GO=read(I/'term2genes.tsv')
    sets={r['GO_ID']:set(r['genes'].split('|')) for r in GO}
    rows=[]
    for r in GO:
        t=r['GO_ID'];genes=sets[t]
        if not 10<=len(genes)<=500:continue
        a,b=A&genes,B&genes
        rows.append(dict(GO_ID=t,term=r['term'],P3_k=len(genes&p3),P3_n=len(p3),P5_k=len(genes&p5),P5_n=len(p5),
            shared_hits=len(genes&p3&p5),shared_total=len(p3&p5),P3_only_hit=len(a),P3_only_total=len(A),P5_only_hit=len(b),P5_only_total=len(B),
            diff_percentage_points=100*(len(a)/len(A)-len(b)/len(B)),p=two_sided(len(A)+len(B),len(a)+len(b),len(A),len(a)),
            q_BH=None,**{'q_lt_0.05':None},P3_only_genes='|'.join(sorted(a)),P5_only_genes='|'.join(sorted(b)),shared_genes='|'.join(sorted(genes&p3&p5))))
    adjust(rows);rows.sort(key=lambda r:(r['p'],r['GO_ID']));dump(O/'S10j_P3_vs_P5.tsv',rows)
    print('Significant contrasts:',sum(r['q_BH']<.05 for r in rows))
    for r in rows:
        if r in rows[:3] or r['GO_ID'] in ('GO:0030334','GO:0007155','GO:0045601','GO:0006950'):
            print(r['term'],r['P3_only_hit'],r['P5_only_hit'],round(r['p'],6),round(r['q_BH'],6))
    keys={'GO:0030334':'migration_regulation','GO:0007155':'adhesion','GO:0006950':'stress','GO:0045601':'EC_differentiation_regulation','GO:0072359':'circulatory_development','GO:0001525':'angiogenesis'}
    sel=[]
    for r in sorted(mapping,key=lambda x:int(x['P3_rank'])):
        g=r['gene']
        if g not in raw['P3']|raw['P5']:continue
        sel.append(dict(gene=g,approved_symbol=r['approved_symbol'],P3_rank=r['P3_rank'],P5_rank=r['P5_rank'],in_P3_top100=int(g in raw['P3']),in_P5_top100=int(g in raw['P5']),
         annotated=int(g in U),omit4=r['omit4'],**{label:(int(g in sets[t]) if g in U else '') for t,label in keys.items()}))
    dump(O/'S10k_gene_detail.tsv',sel)
    main=read(O/'S10b_main.tsv')
    for r in main:
        if r['program']=='P3' and r['GO_ID'] in ['GO:0040012','GO:2000145']:assert set(r['genes'].split('|'))==p3&sets['GO:0030334']
    print('P3 migration and adhesion',sorted(p3&sets['GO:0030334']&sets['GO:0007155']))
if __name__=='__main__':run()
