"""Stable rational interpolation of high-order block derivatives.

Remove a smooth heavy asymptotic in h separately for each ordered pair
of OPEs. This rescales samples before interpolation, independent of the
couplings of a trial state. At a sampled point it cancels identically.
The polynomial order budget is shared among Taylor orders. The explicit
Kac poles concentrate points near the physical axis when c approaches one.
"""
from safechart import *
class Global(Rational):
    def __init__(self,c,N,L,lo,hi,free=None,dist=1.18):
        if free is None:free=int(43+1.6*L+.8*hi)
        super().__init__(c,N,1,lo,hi,r=1.,p=1,free=free,dist=dist)
    def matrix(self,h,grad=False):
        ans=super().matrix(h,grad)
        F=self.base[None,:]/self.factor(h)[:,None]
        if not grad:return ans*F
        B,T=ans
        return B*F,(T-np.log(Q16)*B)*F
class Smooth(SafeChart):
    def __init__(self,m,v,rad,variables=(),degree=2,rule=.18,high=.12,mpN=59,bits=352,free=None,dist=1.18,
                 hi=None,lo=None,crad=0.,size=None,alpha=1.,offset=1.,decay=np.log(16.),keep=False):
        if lo is None:lo=max(m.d+.0001,.79*min(v[:m.n]))
        if hi is None:hi=m.H
        if size is None:size=max(m.N,mpN)
        basis=Global(m.c,size,m.L,lo,hi,free=free,dist=dist)
        super().__init__(m,v,rad,variables=variables,degree=degree,rule=rule,high=high,mpN=mpN,bits=bits,hi=hi,
             lo=lo,crad=crad,size=size,basis=basis)
        self.powers=self.ext[i32(m.recs)-1].sum(axis=1)-.25*(m.c+1.)
        self._data=self.ft
        self.setdamping(alpha,offset,decay)
        if not keep:self._data=None
    def setdamping(self,alpha=1.,offset=1.,decay=np.log(16.)):
        self.A=alpha*self.powers
        self.offset=offset;self.decay=decay
        w=self.logweight(self.grid)
        self.ft=(self._data.reshape(-1,*self.fs)*np.exp(w)[None,:,:,None]).reshape(self._data.shape)
    def logweight(self,h):
        return np.log1p(h[:,None]/self.offset)*self.A-self.decay*h[:,None]
    def tensors(self,ext,h,c,grad=False):
        table=super().tensors(ext,h,c,grad)
        Y=np.exp(-self.logweight(h)).T[:,:,None]
        F,ref=table[:2]
        F[:,1:]*=Y
        if not grad:return F,ref
        D,V,E=table[2:]
        deriv=self.A[:,None,None]/(self.offset+h[None,:,None])-self.decay
        D[:,1:]*=Y
        D[:,1:]-=deriv*F[:,1:]
        V[:,:,1:]*=Y
        return F,ref,D,V,E
def sample(idx=0,K=16,N=48,mpN=58,H=52.,free=0,dist=1.18,threshold=.14):
    from profile3 import readgrid
    idx,K,N,mpN,free=map(int,[idx,K,N,mpN,free])
    H,dist,threshold=map(float,[H,dist,threshold])
    q=readgrid(idx,'A')[0]
    m,u=Natural.load(q,K=K,N=N,H=H)
    m.ker=Precise(m.c,mpN+7,m.L,i32(m.recs)-1,bits=416)
    m.ref=Precise(m.c,mpN+7,m.L,m.ref.assign,416)
    t0=perf_counter();r=m.ev(u)
    print(q['id'],K,N,mpN,np.max(abs(r)),len(m.recs),m.nx,len(m.mask),'%.1fs'%(perf_counter()-t0),flush=True)
    B=Smooth(m,u,.0015,variables=[],high=threshold,mpN=mpN,degree=2,bits=352,free=free or None,dist=dist,keep=True)
    print('high %.2f sec%.1f'%(threshold,B.sec),len(B.grid),B.need.sum(),'bounds',B.basis.lo,B.basis.hi,flush=True)
    for a,o,b in [(1.,1.,np.log(16.)),(.85,1.,2.8),(1.,.15,2.77),(.91,2.,2.82),(.5,2.,2.31),(1.,1.,2.56),(1.2,1.5,2.9),(1.,2.,3.02)]:
        B.setdamping(a,o,b)
        err=abs(B.ev(u)-r)
        j=err.max(axis=1).argmax()
        print('damp',a,o,round(b,3),'err %.3g %.3g %.3g'%(err[:,:18].max(),err[:,:29].max(),err.max()),'worst',m.words[j],err[j].argmax(),flush=True)
if __name__=='__main__':sample(*sys.argv[1:])
