"""A signed residue test on a single *higher* exchange. Only a
nonnegative residue can be used as a physical factorized solution.
A zero means decoupling from the chosen external products.
"""
from levelset import *
from levelbank import Balanced
import scipy.optimize as so
def level_bank(c):
    return Balanced('starts/a'+Path(key_c(c)).name,3,40,115,768,72.,1)
def fitdata(c,pattern='long*',K=40,n=24,ep=1.e-12):
    return fromlong(c,n,pattern,K,ep)
def from_smooth(c,n=24,target=20,par=None,points=(1.1485,1.149,1.1495,1.15,1.1505),degree=3):
    qs=[fitdata(t) for t in points]
    qs=[align(q,qs[0]) for q in qs]
    M=[];pivot=None
    for q in qs:
        m,v=Natural.load(q)
        y=m.pack(v)
        ii=np.array([i for k,i in m.keys.items() if k[2]==target and len(k)==3])
        if pivot is None:pivot=ii[abs(y[ii]).argmax()]
        scale=y[pivot]
        y[ii]/=scale
        y[pivot]=scale**2
        M.append(y)
    d=np.array(points)-c
    coef=np.polynomial.polynomial.polyfit(d/max(abs(d)),np.array(M),min(degree,len(d)-1))
    u=coef[0];mass=u[pivot]
    u[pivot]=1.;u[ii]*=np.sqrt(max(1.e-5,abs(mass)))
    # use a seed computed at this c when present for the first 16.
    a=Natural(c,3,3,n,m.K,m.N,True,True,H=m.H)
    q=baseline('starts/a'+Path(key_c(c)).name)
    qa=align(q,trim(qs[0],16))
    t=vector(qa)
    ma=Natural.load(qa)[0]
    u[:16]=t[:16]
    for k,i in ma.keys.items():u[a.keys[k]]=t[i]
    return dict(**a.export(a.unpack(u)),anti=qs[0]['anti'],sign=qs[0]['sign'],base=key_c(c),pred=mass,pivot=int(pivot))
class OneMass:
    def __init__(self,B,q,n,K,level=20,omit=False,negative=False,mode='rev'):
        D=self.D=Low(B,q,n,K,mode=mode)
        m=D.m
        self.level=level
        self.h=level-1
        self.ix=np.array([j for j,i in enumerate(D.active) if i>=n and m.indices[i-n,2]==self.h])
        self.ix2=D.active[self.ix]
        assert self.level>m.e
        assert len(self.ix) in (m.e*(m.e-1)//2,m.e*(m.e+1)//2)
        self.piv=self.ix[np.argmax(abs(D.y[self.ix2]))]
        self.piv2=int(D.active[self.piv])
        self.negative=negative
        self.omit=omit
        if omit:
            self.use=np.setdiff1d(np.arange(len(D.active)),np.r_[self.ix,self.h])
            D.y[self.ix2]=0.
        else:self.use=np.arange(len(D.active))
        self.base=D.chart.tensors
        self.t=0. if omit else 1.
        def tensors(*a,**kw):
            ans=self.base(*a,**kw)
            self.copy=ans[0][:,level].copy()
            ans[0][:,level]*=self.t
            if len(ans)>2:
                ans[2][:,level]*=self.t
                if len(ans[3]):ans[3][:,:,level]*=self.t
            return ans
        D.chart.tensors=tensors
    def initial(self):
        D=self.D
        z=D.y[D.active]
        if not self.omit:
            r=z[self.piv]
            z[self.ix]/=r
            z[self.piv]=r*r*(-1. if self.negative else 1.)
        return z[self.use]
    def raw(self,z,jac=False):
        D=self.D
        y=D.y[D.active]
        y[self.use]=z
        if not self.omit:
            t=y[self.piv];y[self.piv]=1.
            if t!=self.t:D.curr=None
            self.t=t
        r,J=D.raw(y,jac)
        if jac:
            L=J[:,self.use]
            if not self.omit:
                m=D.m;v=m.unpack(D.y)
                A,T=m.amps(m.array(v))
                w=self.level
                V=self.copy
                r0=(A[:,w,None]*V[m.fs]-T[:,w,None]*V[m.ft]*m.sg)/D.chart.scale
                L[:,self.piv]=r0.real.ravel()[D.mask]
            return r,L
        return r,None
    def record(self,z):
        D=self.D
        self.raw(z)
        v=D.y.copy()
        v[self.ix2]*=abs(self.t)**.5
        a=D.m.array(v)[:,:,self.level]
        amp=np.real(np.sum(a*a.conj()))
        return dict(**D.m.export(D.m.unpack(v)),anti=D.anti.tolist(),sign=D.sign.tolist(),
            omitted=self.omit,signed_level=self.level,pivot=self.piv2,pivot_weight=self.t,
            residue=float(amp*np.sign(self.t)),X=a.real.ravel().tolist(),Xim=a.imag.ravel().tolist())
    def solve(self,W,seed,P,steps=110,hold=(),box=.29,free=True):
        D=self.D
        D.curr=None;D.T=P.T
        z=seed.copy()
        use=np.flatnonzero(~np.isin(D.active[self.use],hold))
        hs=np.flatnonzero(D.active[self.use][use]<D.m.n)
        lo=np.full(len(use),-30.);hi=-lo
        lo[hs]=z[use][hs]-box;hi[hs]=z[use][hs]+box
        def f(x,jac=False):
            z[use]=x
            r,L=self.raw(z,jac)
            if jac:return W@L[:,use]
            return W@r
        x=z[use].copy()
        initial=la.norm(f(x))
        opt=dict(method='lm') if free else dict(method='trf',bounds=(lo,hi))
        R=least_squares(f,x,jac=partial(f,jac=True),x_scale='jac',max_nfev=steps,ftol=1.e-11,xtol=5.e-15,gtol=5.e-14,**opt)
        z[use]=R.x
        y=self.record(z);cost=la.norm(R.fun)
        y.update(initial=initial,cost=cost,step=la.norm(x-R.x),steps=R.nfev,minsv=la.svdvals(R.jac)[-1],
            extshift=(D.y[:D.m.e]-D.B.ext).tolist())
        return z,y
def shoot(c,out='mass',Ks=(28,36,40),eps=(1.e-8,1.e-10,1.e-11,1.e-12),both=True,steps=112,cut=19.68,seed=None,
          levels=(20,),B=None,free=True,hold=(),neg=None):
    if B is None:B=level_bank(c)
    if seed is None:seed=from_smooth(c)
    for K in Ks:
        b=B.restrict(Natural(B.c,3,3,4,K,B.full.N,True,True,H=B.full.H))
        P=Tail(b,cut);sv=P.spectral()
        for level in levels:
            for omit in ([False,True] if both else [False]):
                d=OneMass(b,seed,seed['n'],K,level,omit,negative=seed.get('pred',1.)<0 if neg is None else neg)
                z=d.initial()
                for ep in eps:
                    W=P.projector(K,ep,s0=sv)
                    try:
                        z,r=d.solve(W,z,P,steps,hold,free=free)
                    except (ValueError,np.linalg.LinAlgError) as err:
                        print('retry',err,flush=True)
                        z,r=d.solve(W,z,P,steps,hold,free=False)
                    r.update(base=key_c(c),cut=cut,regularization=ep)
                    saverec(out,r)
                    print('test %.8f k%d eps%.0e omit%d cost%.7g steps%d level%d h%.8f res%+.8g move%.4g ext%.3g'%(c,K,ep,omit,r['cost'],r['steps'],level,r['v'][level-1],r['residue'],r['step'],max(abs(np.asarray(r['extshift'])))),flush=True)
    return r
if __name__=='__main__':
    a=sys.argv
    for c in map(float,a[1].split(',')):
        shoot(c,a[2],list(map(int,a[3].split(','))),steps=int(a[4]) if len(a)>4 else 122)

