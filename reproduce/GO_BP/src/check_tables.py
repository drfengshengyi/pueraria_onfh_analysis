from analyze import O, ROOT
import hashlib
def check():
    tables=ROOT.parents[1]/'results'/'tables'
    ref=sorted(tables.glob('S10*.tsv'))
    if len(ref)!=12:raise RuntimeError('Expected the 12 S10 tables.')
    for f in ref:
        if f.read_bytes()!=(O/f.name).read_bytes():raise RuntimeError(f.name+' differs')
        print('OK',f.name,hashlib.sha256(f.read_bytes()).hexdigest())
if __name__=='__main__':check()
