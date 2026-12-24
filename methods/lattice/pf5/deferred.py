"""Measure a diagonal cylinder while deferring the last TNR truncation.

Factor P[xa,yb] = A[x,a,b,y] = S S^t. An exact coarse site is
tr(S_i S_j^t S_k S_l^t), with order fixed by ring(...,inside=True).
On two sites the horizontal contraction reconstructs two original A's.
For a seam through v, translation contributes g_l. Together they are g_x g_y.
This avoids building any tensor of shape (rank P)^4.
"""
import numpy as np
from scipy.sparse.linalg import eigsh,LinearOperator
from scipy.linalg import eigh
from loop import Tensor,basis,paired,pair_flat,flatten,ring
from environments import weighted_svd


class Cylinder:
    def __init__(self,T,k=None,wm=0.,s=None):
        self.T=T
        n=self.n=len(T.g)
        if s is None:
            if k is None: k=n*n
            s,q,err=weighted_svd(T.A,T.g,T.g,k,wm)
            self.err=err
        else:
            s,q=s
        self.S=s.reshape(n*n,-1)
        self.g=T.g
        self.q=q
        self.k=len(q)
        self.Q=flatten(T.A)

    def mv(self,X,twist=False):
        S,Q,n=self.S,self.Q,self.n
        U=(S@X@S.T).reshape(n,n,n,n).transpose(2,0,3,1)
        if twist: U=U*self.g[:,None,None,None]
        V=(Q.T@U.reshape(n*n,n*n)@Q.T).reshape(n,n,n,n)
        if twist: V=V*self.g[None,None,:,None]
        return S.T@V.transpose(2,0,3,1).reshape(n*n,n*n)@S

    def explicit(self,twist=False):
        # For small k only.
        T=Tensor(ring(self.S.reshape(self.n,self.n,self.k),True),self.q)
        M=T.row2(twist)
        if twist: M=M*self.q[None,None,:,None]
        return M.transpose(0,1,3,2).reshape(self.k**2,-1)

    def solve(self,charge=1,twist=False,count=8,neg=False,tol=5e-11):
        assert not twist or charge==1
        keep=np.flatnonzero(paired(self.q)==charge)
        Y=np.zeros((self.k,self.k))
        def matvec(v):
            Y.reshape(-1)[keep]=v
            return self.mv(Y,twist).reshape(-1)[keep]
        if len(keep)<max(30,count+2):
            ev=np.linalg.eigvalsh(np.stack([matvec(v) for v in np.eye(len(keep))]))
            return ev[:count] if neg else ev[::-1][:count]
        op=LinearOperator((len(keep),)*2,matvec,dtype=float)
        start=np.random.default_rng(42).standard_normal(len(keep))
        w=eigsh(op,k=count,which='SA' if neg else 'LA',tol=tol,v0=start,
                return_eigenvectors=False,ncv=max(14,2*count+4))
        return np.sort(w) if neg else np.sort(w)[::-1]

    def read(self,twist=False,count=8,neg=False):
        val=[self.solve(i,count=count+(i==1)) for i in [1,-1]]
        if neg: val.extend([-self.solve(i,count=count,neg=True) for i in (1,-1)])
        if twist:
            val.append(self.solve(twist=True,count=count))
            if neg: val.append(-self.solve(twist=True,count=count,neg=True))
        vac=val[0][0]
        val[0]=val[0][1:]
        return np.log(vac)/2,np.stack([np.log(vac/np.maximum(v,1e-40))/np.pi for v in val])


def checks():
    from model import W0,bonds
    from measure import compare
    from strip import spectrum
    from diagonal import dspec
    from tangent import extrap
    from time import perf_counter as clk
    np.set_printoptions(precision=7,linewidth=150)
    for W,isuv in [(W0,True),(bonds(extrap()),False)]:
        T=Tensor.initial(W)
        for i in range(4):
            t0=clk()
            c=Cylinder(T)
            for twist in ([False,True] if isuv else [False]):
                if c.k<=25:
                    X=np.random.default_rng(0).standard_normal((c.k,c.k))
                    if twist: X[paired(c.q).reshape(c.k,c.k)<0]=0
                    np.testing.assert_allclose(c.mv(X,twist).ravel(),c.explicit(twist)@X.ravel(),atol=2e-13)
            a,b=c.read(twist=isuv,count=5)
            if i>=1:
                f=spectrum if i%2 else dspec
                L=2**((i+1)//2+1)
                vals=f(W,L,even=5,odd=5,twisted=5 if isuv else 0)
                print(isuv,i,len(T.g),c.k,'time',clk()-t0,'f0',a+T.lognorm*2,vals[0],flush=True)
                print('delta',(b.flatten()-vals[1:]).reshape(b.shape),flush=True)
                np.testing.assert_allclose((a+T.lognorm*2)/2**(i+1),vals[0],atol=1.e-10)
            T,_=T.advance(25,inside=True)


if __name__=='__main__':
    checks()
