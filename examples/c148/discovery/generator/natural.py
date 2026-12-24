"""Conditioning the generator entries with a symmetric Barnes normalization.

Use only real principal momenta. C = X sqrt(C0). This is an invertible
change of coordinates. When a prior on X is used, state it explicitly.
A smooth 1-d frequency table gives fast derivatives of log C0.
"""
from model import *
import cardy
from scipy.interpolate import make_interp_spline
from numpy import pi

@lru_cache(maxsize=24)
def freq(c,step=.30):
    _,Q=cardy.params(c)
    u,w,e,base,D,du=cardy._fourier(c,step)
    u=2*u
    k=np.linspace(0,30,1+int(np.ceil(30*14/Q)))
    a=-2*np.sin(k[:,None]*u*.5)**2
    # Regularize an equal quadratic term in both transform functions.
    # sum (P ± R ± S)^2 = sum (2P)^2, so the counterterms cancel.
    g=.5*(u**2)@w
    F0=a@w+g*k*k+cardy._lookup(D,du,k,0)
    F1=a@(w*(e+1))+g*k*k+cardy._lookup(D,du,k,1)
    def spl(y):return make_interp_spline(np.r_[-k[-1:0:-1],k],np.r_[y[-1:0:-1],y],k=11)
    S,T=spl(F0),spl(F1)
    return base/2,S,T,S.derivative(),T.derivative()
A=np.array([[1.,1.,1.],[1,1,-1],[1,-1,1],[1,-1,-1]])
def weight(c,P,der=False):
    """Input shape n by 3. Return log sqrt(C0) and optionally its gradient wrt *momenta*."""
    base,S,T,DS,DT=freq(float(c))
    p=P@A.T
    z=base+S(p).sum(axis=1)-T(2*P).sum(axis=1)
    if der:return z,DS(p)@A-2*DT(2*P)
    return z
def scale01(c,p,q,s):
    x=np.broadcast_arrays(p,q,s)
    X=np.stack(x,axis=-1).reshape(-1,3)
    return np.exp(weight(c,X)).reshape(x[0].shape)
class Natural(Model):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self._tag=None
        self.loc=np.zeros((3*len(self.indices),self.n))
        self.loc[np.arange(len(self.loc)),self.indices.ravel()]=1.
    def kinematics(self,h):
        if self._tag is not None and np.array_equal(self._tag,h):return self._kin
        P=np.sqrt(h-self.d)
        if np.any(~np.isfinite(P)) or P.max()*3>=30:raise ValueError('invalid label for normalized parametrization')
        w,g=weight(self.c,P[self.indices],True)
        d=(g.ravel()[:,None]*self.loc).reshape(len(w),3,self.n).sum(axis=1)/np.maximum(2*P[None,:],1e-14)
        self._tag=h.copy();self._kin=np.exp(w),d
        return self._kin
    def unpack(self,y):
        v=y.copy()
        v[self.n:]*=self.kinematics(y[:self.n])[0]
        return v
    def pack(self,v):
        y=v.copy()
        y[self.n:]/=self.kinematics(y[:self.n])[0]
        return y
    def applyjac(self,y,J):
        w,d=self.kinematics(y[:self.n])
        J[:,self.n:]*=w
        J[:,:self.n]+=J[:,self.n:]@(y[self.n:,None]*d)
        return J
def priors(guard=None,cap=7,level=.01,coeffweight=0):
    def loss(m,v):
        n=m.n
        t=m.pack(v)[n:]
        z,d=m.kinematics(v[:n])
        r=np.maximum(0.,abs(t)-cap)
        ids=np.arange(len(t))
        D=np.sign(t)*level*r/cap**2
        e=level*.5*(r/cap)**2
        # tiny optional l2, independent of hard ceiling
        if coeffweight:
            D+=coeffweight;e+=coeffweight*t
        J=np.hstack([-D[:,None]*t[:,None]*d,np.diag(D/z)])
        if guard is not None:
            v1,d1=guard(m,v);J=np.vstack([J,d1]);e=np.r_[e,v1]
        return e,J
    return loss
def check():
    rng=np.random.default_rng(42)
    for c in [8/7,1.08,1.018,1.004]:
        P=rng.random((400,3))*6.5
        a,g=weight(c,P,True)
        v=cardy.log_c0_fast(c,*P.T)*.5
        print(c,'coord error',np.max(abs(a-v)),np.std(a-v))
        h=1e-6
        X=rng.normal(size=P.shape)
        num=(weight(c,P+h*X)-weight(c,P-h*X))/(2*h)
        print('gradient err',max(abs((g*X).sum(axis=1)-num)))
        m=Natural(c,2,3,14,7,23,dd=True)
        y=rng.normal(size=m.nx);y[:m.n]=np.r_[.51,1.4,1.92,np.sort(rng.uniform(2.1,14,m.n-3))]
        v=m.unpack(y);d=rng.normal(size=len(v));d/=np.linalg.norm(d)
        raw,J=m.ev(v,True,central=True)
        J=m.applyjac(y,J)
        eps=2e-6
        ga=(realimag(m.ev(m.unpack(y+eps*d)))-realimag(m.ev(m.unpack(y-eps*d))))[m.mask]/(2*eps)
        print('jac',np.linalg.norm(J@d-ga)/np.linalg.norm(ga),'pack',np.max(abs(m.pack(v)-y)))
if __name__=='__main__':check()
