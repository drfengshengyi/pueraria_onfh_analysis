"""Prepare the GO BP snapshot, from the specified archival OBO, GAF and HGNC files."""
from pathlib import Path
from collections import defaultdict,Counter
from functools import lru_cache
import csv, gzip, json,hashlib
ROOT=Path(__file__).resolve().parent.parent
I=ROOT/'inputs'
RAW=ROOT/'raw'
sources={
'go_0519.obo':('https://release.geneontology.org/2026-05-19/ontology/go-basic.obo','923645000afcb1df0e72e252b64950b1c2bcc98c9393fec8c1dd1a0f7c9d4d77'),
'goa_0519.gaf.gz':('https://release.geneontology.org/2026-05-19/annotations/goa_human.gaf.gz','db472faff1785878521693af62646546cea6af4a386609dd01c72c0554a46a30'),
'hgnc_complete_set.txt':('https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt','806c55f9a3527fe220c9d99846677181534529f1231c76e97c015eaa51b96eed')}
def table(p):
    with p.open(encoding='utf-8-sig',newline='') as f: yield from csv.DictReader(f,delimiter='\t')
def save(p, fields, rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(fields.split());w.writerows(rows)
def main():
    for file,(_,sha) in sources.items():
        assert hashlib.sha256((RAW/file).read_bytes()).hexdigest()==sha,file
    universe=sorted({r['gene'] for r in table(next((ROOT.parents[1]/"results"/"tables").glob("S5a*")))})
    assert len(universe)==1500
    hgnc={r['symbol']:r for r in table(RAW/'hgnc_complete_set.txt') if r['status']=='Approved'}
    prev=defaultdict(set)
    for g,r in hgnc.items():
        for s in r['prev_symbol'].split('|'):
            if s:prev[s].add(g)
    def approved(sym):
        if sym in hgnc:return sym
        if len(prev[sym])==1:return next(iter(prev[sym]))
        return ''
    target={approved(g):g for g in universe if approved(g)}
    assert len(target)==sum(bool(approved(g)) for g in universe)
    names={};parents=defaultdict(set);alt={}
    obo=(RAW/'go_0519.obo').read_text(encoding='utf8')
    assert 'data-version: releases/2026-05-19' in obo[:120]
    for b in obo.split('\n[Term]\n')[1:]:
        attrs=defaultdict(list)
        for line in b.split('\n\n')[0].splitlines():
            if ': ' in line:
                k,v=line.split(': ',1);attrs[k].append(v)
        if attrs['is_obsolete']==['true'] or attrs['namespace']!=['biological_process']:continue
        t=attrs['id'][0]; names[t]=attrs['name'][0]
        for s in attrs['alt_id']:alt[s]=t
        for s in attrs['is_a']:parents[t].add(s.split()[0])
        for s in attrs['relationship']:
            if s.startswith('part_of '):parents[t].add(s.split()[1])
    root="GO:0008150"
    @lru_cache(maxsize=None)
    def closure(t):
        return {t}.union(*(closure(p) for p in parents[t] if p in names))
    direct=defaultdict(set);gaf_symbols=defaultdict(set);codes=Counter();unmatched=Counter();evidence=set()
    with gzip.open(RAW/'goa_0519.gaf.gz','rt',encoding='utf8') as f:
        for line in f:
            if line.startswith('!'):continue
            r=line.rstrip('\n').split('\t')
            db,obj,sym,relation,t,_,code,_,aspect=r[:9]
            if db not in ('RNAcentral','UniProtKB') or r[12].split('|')[0]!='taxon:9606' or aspect!='P' or 'NOT' in relation.split('|') or code=='ND':continue
            g=target.get(approved(sym))
            if not g:continue
            t=alt.get(t,t)
            if t==root:continue
            if t not in names:unmatched[t]+=1;continue
            direct[g].add(t);gaf_symbols[g].add(sym);codes[code]+=1
            evidence.add((g,sym,db,obj,relation,t,code,r[5]))
    terms=defaultdict(set);allterms={}
    for g in universe:
        allterms[g]=set().union(*(closure(t) for t in direct[g]))-{root}
        for t in allterms[g]:terms[t].add(g)
    def row(g):
        s=approved(g);kind=('exact' if s==g else 'unique_previous') if s else 'unresolved'
        return [g,s,hgnc[s]['hgnc_id'] if s else '',kind,'|'.join(sorted(gaf_symbols[g])),len(direct[g]),len(allterms[g]),'|'.join(sorted(direct[g]))]
    save(I/'mapping.tsv','gene approved_symbol HGNC_ID name_match GAF_symbol direct_BP all_BP direct_terms',map(row,universe))
    save(I/'term2genes.tsv','GO_ID term genes_in_background genes',[(t,names[t],len(terms[t]),'|'.join(sorted(terms[t]))) for t in sorted(terms)])
    save(I/'evidence.tsv','gene GAF_symbol database object_id relation GO_ID evidence reference',sorted(evidence))
    desc=dict(release="2026-05-19",gaf_header="2026-05-21T08:10",sources=sources,
      hgnc_max_modified=max(x['date_modified'] for x in hgnc.values()),matched_HGNC=len(target),
      with_BP=sum(bool(allterms[g]) for g in universe),BP_terms=len(terms),BP_terms_testable=sum(10<=len(s)<=500 for s in terms.values()),
      unknown_term_rows=dict(unmatched),evidence_counts=dict(sorted(codes.items())))
    (I/'provenance.json').write_text(json.dumps(desc,indent=2)+'\n',encoding='utf8')
    print(desc)
if __name__=='__main__':main()
