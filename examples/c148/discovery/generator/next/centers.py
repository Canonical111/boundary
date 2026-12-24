"""Finer grid. External supports are predicted from a smooth interpolation
of the previous fits, solely as local starting guesses. Check the recovered
data after re-evaluating the derivative tables at a new charge."""
from polish import *
def vector(q):
    m,u=Natural.load(q)
    return m.pack(u)
def from_interpolation(c,span=9):
    dct=seeds(pattern='fuse*',n=16)
    qs=[v for u,v in dct.items() if u.startswith('starts/w')]
    qs.sort(key=lambda q:abs(q['c']-c))
    qs=qs[:span]
    ref=qs[0];a,v=Natural.load(ref)
    X=a.array(a.pack(v))[:,:,1:]
    ys=[]
    for q in qs:
        m,u=Natural.load(q)
        y=m.pack(u);Y=m.array(y)[:,:,1:]
        phase=np.where(np.real(np.sum(X*Y.conj(),axis=(0,1)))<0,-1.,1.)
        assert np.all(phase[:3]==1)
        y[m.n:]*=np.prod(phase[m.indices],axis=1)
        ys.append(y)
    d=np.array([q['c']-c for q in qs])
    def p(k):
        return np.polynomial.polynomial.polyfit(d/max(abs(d)),np.array(ys),min(k,len(qs)-1))[0]
    z=p(7);f=p(5)
    last=np.r_[np.arange(m.n),m.indices.max(axis=1)]
    z[last>=8]=f[last>=8]
    z[last>=12]=p(4)[last>=12]
    m=Natural(c,3,3,a.n,a.K,a.N,True,True,H=a.H)
    out=dict(**m.export(m.unpack(z)),anti=ref['anti'],sign=ref['sign'],fromcharges=[q['c'] for q in qs],
             hdiff=(p(7)-p(5))[:6].tolist())
    return out
def key_c(c):return 'starts/w%d.json'%round(c*1.e8)
def create(c,e=3,part=0,procs=1):
    label=key_c(c)
    file='starts/a'+Path(label).name
    if not (work/file).exists():
        q=from_interpolation(c);q['base']=label
        save_start('a'+Path(label).stem,q)
    q=baseline(file)
    print(c,e,label,np.round(q['v'][:6],9),q.get('hdiff',[])[:3],flush=True)
    opt={3:(40,115,768,72.,1),4:(30,93,672,61.,0),5:(26,88,800,59.,0),6:(26,88,864,59.,0),7:(26,88,928,59.,0)}
    produce(file,e,*opt[e],part,procs,5.e-7)
def bank_c(name,e):
    if e==3:return anchor_bank(name)
    args={4:(4,30,93,672,61.,0),5:(5,26,88,800,59.,0),6:(6,26,88,864,59.,0),7:(7,26,88,928,59.,0)}
    return Bank('starts/a'+Path(name).stem+'.json',*args[e])
if __name__=='__main__':
    for c in map(float,sys.argv[1].split(',')):create(c,*map(int,sys.argv[2:]))

