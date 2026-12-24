"""Symmetry-adapted graph 2. Vacuum response in the 8 allowed even couplings."""
import sys,json
import numpy as np
import model,loop,impurity,projected
from series import opts
import g2response
projected.readout=g2response.readout
from vactune import pair_amplitude,factor
from scipy.optimize import minimize
C=np.array([0,2,1,4,3,5])
G=np.array([1]*4+[-1]*2,dtype=np.int8)
E=np.eye(6)
H=np.column_stack([E[0],E[5],(E[1]+E[2])/np.sqrt(2),(E[3]+E[4])/np.sqrt(2),
                    (E[1]-E[2])/np.sqrt(2),(E[3]-E[4])/np.sqrt(2)])
def split(W,strict=True):
    V=np.column_stack([h@model_split(h.T@W@h,strict) for h in (H[:,:4],H[:,4:])])
    np.testing.assert_allclose(V@V.T,W,atol=2e-13,rtol=0.)
    return V
model_split=model.split_weights
model.split_weights=impurity.split_weights=split
model.SIGN=loop.SIGN=impurity.SIGN=G
def seed(L=8):
    W=model.bonds(np.array(json.load(open(f'runs/tyz2_{L}.json'))['p']))
    print("C residual",np.max(abs(W-W[np.ix_(C,C)])),flush=True)
    return model.direct((W+W[np.ix_(C,C)])/2)
def dirs(p):
    B=np.zeros((20,8))
    for j,k in enumerate([(0,1),(2,3),(4,),(5,6),(7,8),(9,),(10,),(11,15)]):
        B[list(k),j]=1.
    assert np.all((B.sum(axis=1)>0)==(p!=0))
    from strip import strip
    S=strip(5)
    w,v=S.solve(model.bonds(p),18)
    F=-25/(2*np.pi)*S.overlaps(w,v)[1:]@B
    rows=np.flatnonzero(np.linalg.norm(F,axis=1)>1.e-6)[:8]
    print('source rows',rows,'cond',np.linalg.cond(F[rows]))
    return B@np.linalg.inv(F[rows])
def launch(L,k,tag,n=22,first=4,steps=3,sweeps=16,eps=100,relax=100):
    p=seed(L)
    opt=opts(k,n=n,sweeps=sweeps)
    opt['eps']*=eps/100
    D=dirs(p)
    gain=np.array([.97]*3+[.66]+[.45]*2+[.21]*2)*relax/100
    projected.shift=local
    return projected.run(p,opt,tag,first=first,gain=gain,cap=.015,D=D,lin=dict(steps=steps,reg=1e-5,init=True))
def local(r,dc,gain,cap):
    # Concave surrogate matching the measured gradient and cylinder curvature
    # at zero in the three most relevant directions. Retain the vacuum mixing
    # matrix instead of using a quadratic Taylor expansion for all directions.
    x=r['G']
    R=projected.frame(r['R'],x)
    pressure=np.linalg.solve(R.T,dc)
    q=pair_amplitude(np.clip(x,.025,1.90))
    u=np.clip(-gain*pressure/(2*q),-cap,cap)
    k=3
    y=np.r_[0.,x[:k]]
    A=(r['O0'][:k+1,:k+1]@np.linalg.inv(R))[:,:,:k]
    A=A*factor(np.subtract.outer(y,y))[:,:,None]
    A=.5*(A+A.transpose(1,0,2))
    A*=np.sqrt(-q[:k]*x[:k]/3.)
    def obj(z):
        W,V=np.linalg.eigh(np.diag(y)+A@z)
        v=V[:,0]
        return -(pressure[:k]@z+3*W[0]),-(pressure[:k]+3*np.einsum('ijk,i,j->k',A,v,v))
    res=minimize(obj,np.zeros(k),method='L-BFGS-B',jac=True,bounds=[(-cap,cap)]*k,options={'gtol':1.e-10,'ftol':1.e-14})
    u[:k]=gain[:k]*res.x
    return u,np.linalg.solve(R,u),R,pressure
if __name__=="__main__":
    np.set_printoptions(suppress=True,linewidth=160)
    launch(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],*map(int,sys.argv[4:]))
