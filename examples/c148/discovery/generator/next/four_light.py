"""Recenter on the three-field results. Keep all four external
dimensions and every allowed coupling free in the joint solve."""
from higher_k import *
from newrows import getrow,row
def file4(c):
    return 'starts/r4'+Path(fname(c)).stem+'.json'
args4=(4,32,104,768,65.,1)
def make4(c,part=0,procs=1):
    name=fname(c)
    if not (work/file4(c)).exists():
        q=center(c)
        save_start(Path(file4(c)).stem,q)
    s=baseline(file4(c))
    print(c,file4(c),np.round(s['v'][:6],11),flush=True)
    produce(file4(c),*args4,part,procs,2.e-7)
def B4(c,degree=1):
    return Balanced(file4(c),*args4[:-1],degree)
def init4(c,cut=None,steps=82,ks=(20,28,32),n=10):
    if cut is None:cut=10.63 if c=='orb' else 12.62 if n==10 else smallcut(n)
    nm=fname(c);out='init'+Path(file4(c)).stem+'_'+str(n)
    q=trim(baseline(file4(c)),n)
    z=lift(q,4)
    B=B4(c,0)
    row(nm,4,n,ks,steps=steps,out=out,modes=('two','full'),bank=B,seed=z,cut=cut)
    return readrows(fits/(out+'.jsonl'))[-1]
def lookup4(c,n):
    out='init'+Path(file4(c)).stem+'_'+str(n)
    path=fits/(out+'.jsonl')
    if not path.exists():return init4(c,n=n)
    return readrows(path)[-1]
def solve4(c,n=10,K=32,reg=1.e-11,cut=None,out='C4'):
    q=lookup4(c,n)
    cut=q['cut'] if cut is None else cut
    mode='orb' if c=='orb' else 'rev'
    b=B4(c)
    p=preparation(c,n,K,4,cut,reg,mode,source=(b,q))
    r=p.fit;r.update(base=q['base'],regularization=reg,cut=cut,mode=mode,nlow=n)
    m,x=Natural.load(r)
    print(c,n,K,reg,'score',p.score,'C444',x[m.keys[(4,4,4)]],'shift',np.round(r['extshift'],12),flush=True)
    saverec(out,r)
    return r
if __name__=='__main__':
    a=sys.argv
    for s in a[1].split(','):
        c=s if s=='orb' else float(s)
        if a[2]=='table':make4(c,*map(int,a[3:]))
        if a[2]=='seed':init4(c,n=int(a[3]))
        if a[2]=='fit':
            for n in map(int,a[3].split(',')):
                for K in map(int,a[4].split(',')):
                    for ep in map(float,a[5].split(',')):solve4(c,n,K,ep,out=a[6])

