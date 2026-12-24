"""Frozen extrapolation of three generators to another external field.
No fourth-field equations enter the realization used as the input here.
New positions are not inserted in the primary test.
"""
from profile3 import *
from gauss import gauss
from scipy.linalg import lstsq
RESERVE=('1434','1234','1243','1324')
NEWWORDS=tuple(key(w) for w in words(3,4) if 4 in w)
def promote4(q,K=13,N=58,field=None,sign=None,anti=None,only=NEWWORDS):
    a,u=Natural.load(q)
    assert a.k==a.e==3
    if field is None:
        norm=np.linalg.norm(a.array(a.pack(u))[:,:,1:],axis=(0,1))
        field=next(int(i+1) for i in np.argsort(u[:a.n]) if i>=3 and norm[i]>.7 and u[i]>max(u[:3])+.1)
    perm=[1,2,3,field]+[i for i in range(4,a.n+1) if i!=field]
    if sign is None and q.get('sign') is not None:sign=q['sign']
    if anti is None and q.get('anti') is not None:anti=q['anti']
    sig=np.array(sign if sign is not None else [1]*a.n,dtype=int)[np.array(perm)-1]
    rev=None if anti is None else np.array(anti,dtype=int)[np.array(perm)-1]
    m=Natural(a.c,3,4,a.n,K,N,imag=True,dd=True,H=a.H,only=only)
    x=m.from_model(a,u,perm)
    rows=[(t,i) for t,i in m.keys.items() if t[1]==4]
    active=[]
    for t,i in rows:
        j=np.array(t[:3])-1
        if np.prod(sig[j])<0:continue
        if rev is not None and np.prod(rev[j])!=(1 if len(t)==3 else -1):continue
        active.append(i)
    sett=dict(perm=perm,field=field,sign=sig.tolist(),anti=None if rev is None else rev.tolist())
    return m,x,np.array(active,dtype=int),sett
def fourthstats(m,x,F,sc,K,floor=1e-8):
    A,B=m.amps(m.array(x))
    S=A[:,:,None]*F[m.fs]/sc[:,None,:]
    T=B[:,:,None]*F[m.ft]/sc[:,None,:]*m.sg
    err=abs(S.sum(axis=1)-T.sum(axis=1))
    scale=np.sum(abs(S)+abs(T),axis=1)
    assert np.max(abs(abs(m.ev(x))-err))<max(2.e-8,np.max(scale)*1.e-13)
    stats={}
    for i,w in enumerate(m.words):
        def info(t):
            r=err[i,t];d=scale[i,t]
            return dict(rms=np.mean(r*r)**.5,rel=np.linalg.norm(r)/max(floor,np.linalg.norm(d)),
                abs_peak=r.max(),amp=d.max(),power=np.linalg.norm(d),peak=np.max(r/np.maximum(d,floor)))
        stats[key(w)]=dict(fit=info(slice(0,2*K)),next=info(slice(2*K,None)),all=info(slice(None)),
                    abs=err[i].tolist(),scale=scale[i].tolist())
    return stats
def teststat(stats,held,mode='all',measure='rel'):
    return {k:v[mode][measure] for k,v in stats.items() if k in held}
class Row4:
    def __init__(self,q,K=10,N=58,bits=320,field=None,cache=True,ds=3,precise=True,**kw):
        self.parent=q
        m,x,new,sett=promote4(q,K+ds,N,field=field,**kw)
        self.m=m;self.x=x;self.new=new;self.sett=sett;self.K=K;self.ds=ds;self.bits=bits
        self.names=np.array([key(w) for w in m.words])
        self.F,self.sc=fixedblocks(m,x,mp=precise,bits=bits)
        self.c0=m.kinematics(x[:m.n])[0][new-m.n]
        self.base,self.D=m.ev(x,True,[])
        self.D=np.ascontiguousarray(self.D[:,new]*self.c0)
        self.select=self.names[m.mask//(2*m.L)]
        self.order=m.mask//2%m.L
        self.linear=np.array([w.count('4')==1 for w in self.select])
    def fit(self,omit=RESERVE,slope=.078,ridge=1e-6,reg=1e-7,cap=8.5,pen=.001,steps=280,start=None,tag='P',K=None,noise=0.,seed=801033):
        t0=perf_counter()
        if K is None:K=self.K
        m,x,new=self.m,self.x,self.new
        use=(self.order<2*K)&~np.isin(self.select,omit)
        first=use&self.linear
        w=np.exp(-slope*self.order)
        A=self.D[first]*w[first,None]
        rhs=-self.base[first]*w[first]
        I=np.eye(len(new))
        if start is None:y=lstsq(np.vstack([A,ridge*I]),np.r_[rhs,np.zeros(len(new))],lapack_driver='gelsy')[0]
        else:y=m.pack(np.array(start['v']))[new]
        y0=y.copy()
        p=np.clip(y,-cap,cap)
        if noise:p+=np.random.default_rng(seed).standard_normal(p.shape)*noise
        u=x.copy()
        def assign(z):
            u[new]=z*self.c0
        def penalty(z):
            r=np.maximum(0.,abs(z)-cap)
            return .5*pen*(r/cap)**2,pen*np.sign(z)*r/cap**2
        def fun(z):
            assign(z)
            r=realimag(m.ev(u))[m.mask]
            return np.r_[r[use]*w[use],reg*z,penalty(z)[0]]
        def jac(z):
            assign(z)
            r,J=m.ev(u,True,[])
            return np.vstack([J[use][:,new]*(self.c0*w[use,None]),reg*I,np.diag(penalty(z)[1])])
        if steps>0:
            sol=gauss(fun,p,jac,max_nfev=steps,base=2e-6,shift=1e-6)
            y=sol.x
        else:y=y0
        assign(y)
        frozen=np.setdiff1d(np.arange(m.nx),new)
        assert np.array_equal(u[frozen],x[frozen])
        stats=fourthstats(m,u,self.F,self.sc,K)
        scale=self.sc
        return dict(id=self.parent['id']+'four'+tag,parent=self.parent['id'],**m.export(u),**self.sett,
              Kfit=K,bits=self.bits,slope=slope,ridge=ridge,reg=reg,cap=cap,pen=pen,steps=steps,noise=noise,seed=seed,
              new=new.tolist(),active=len(new),omit=list(omit),source=np.linalg.norm(rhs),
              linear_res=np.linalg.norm(A@y0-rhs),linear_max=max(abs(y0)),maxX=max(abs(y)),
              train=(np.mean((realimag(m.ev(u))[m.mask][use])**2))**.5,loss=np.linalg.norm(fun(y)),stats=stats,
              nfev=int(sol.nfev) if steps else 0,elapsed=perf_counter()-t0)
def report(q):
    stats=q['stats'];om=q['omit']
    rel=teststat(stats,RESERVE)
    print(q['id'],'n',q['n'],'k',q['Kfit'],'X%.3g lin%.3g fit%.3g'%(q['maxX'],q['linear_res'],q['train']),
               ' '.join('%s%s %.4g/%.3g'%(k,'*' if k in om else '',v,stats[k]['all']['amp']) for k,v in rel.items()),flush=True)
def output(idx=0,tag='A'):
    return root/'search'/'fourth'/f'fixed{idx}{tag}.jsonl'
def batch(idx=0,tag='A',K=10,N=58,steps=280,field=None):
    idx,K,N,steps=map(int,[idx,K,N,steps])
    q=readgrid(idx,'A')[0]
    t0=perf_counter()
    if field is not None:field=int(field)
    f=output(idx,tag)
    done={q['id'] for q in map(json.loads,open(f))} if f.exists() else set()
    print('start',q['id'],q['n'],flush=True)
    s=Row4(q,K=K,N=N,field=field)
    print('%.1fs'%(perf_counter()-t0),'field',s.sett['field'],'h',s.x[:4],'new',len(s.new),flush=True)
    opts=[{},dict(omit=('1434',)),dict(omit=tuple(w for w in NEWWORDS if w.count('4')==2),steps=0),
          dict(ridge=1e-5,reg=1e-5),dict(ridge=1e-8,reg=1e-9),dict(K=K-2),dict(K=K+2),dict(omit=()),dict(noise=.042)]
    for j,item in enumerate(opts):
        name=tag+str(j)
        if q['id']+'four'+name in done:continue
        z=s.fit(tag=name,**dict(dict(steps=steps),**item))
        record(f,z);report(z)
if __name__=='__main__':batch(*sys.argv[1:])
