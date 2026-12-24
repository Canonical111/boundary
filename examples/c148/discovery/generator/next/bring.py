"""Lift an estimate to more probes without introducing new spectral positions."""
from scan import *
from replay_gap import fits as seeds
def lift(q,e,exact=False,upto=4,seed=421851):
    a,v=Natural.load(q)
    if exact:
        assert q['base']=='G1A0'
        v[:upto]=[1.2,3.,3.2,4.,5.,7.2,8.,9.2,10.,10.2][:upto]
    m=Natural(a.c,e,e,a.n,a.K,a.N,True,True,H=a.H)
    x=m.from_model(a,v)
    rng=np.random.default_rng(seed)
    y=m.pack(x)
    for k,i in m.keys.items():
        if k not in a.keys:y[i]=rng.normal()*.23
    x=m.unpack(y)
    eliminate(m,x,q['sign'],q['anti'])
    return dict(**m.export(x),sign=q['sign'],anti=q['anti'],parent=q['base'],exact=exact,upto=upto)
def save_start(label,q):
    f=work/'starts'/f'{label}.json';f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(q));return str(f.relative_to(work))
def get(name,e,up=None):
    if up is None:up=e
    n=10 if name.startswith('G1') else 12
    s=seeds(n=n)[name]
    q=lift(s,e,name=='G1A0',up)
    loc=save_start('bank'+('' if e==4 else str(e))+Path(name).stem,q)
    return loc
if __name__=='__main__':
    e=int(sys.argv[2])
    for name in sys.argv[1].split(','):
        key0=get(name,e)
        print(name,key0,baseline(key0)['v'][:e],flush=True)
        produce(key0,e,*[t(s) for t,s in zip([int,int,int,float,int,int,int,float],sys.argv[3:])])

