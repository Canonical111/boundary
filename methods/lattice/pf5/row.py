"""Parity-block width-two transfer, including its variations.

T[ik;jl] = (Z B Z B)[il;kj], B[il;uv] = A[i,u,l,v].
Z is the identity for no seam and Z[il]=g_l in the g-twisted frame.
Only the globally g-even part of the twisted matrix is symmetric.
"""
import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh
from loop import Tensor,paired,blocks
from blockfit import Swap,dot,views


def solve(X,count,negative=False,tol=4e-13):
    if count==0: return np.zeros(0),np.empty((len(X),0))
    if len(X)<max(105,3*count+4):
        w,v=eigh(X,check_finite=False,driver='evd')
    else:
        z=np.random.default_rng(42).standard_normal(len(X))
        w,v=eigsh(X,k=count,v0=z,which='SA' if negative else 'LA',
                  ncv=max(20,2*count+6),tol=tol)
    if negative: return -w[:count],v[:,:count]
    return w[::-1][:count],v[:,::-1][:,:count]


class Cylinder:
    def __init__(self,g):
        self.g=g
        self.n=n=len(g)
        self.plan=Swap(g,g,g,g)
        self.indices=blocks(paired(g))
        self.ix=[np.ix_(i,j) for i,j in zip(*self.plan.src)]
        self.zz=[g[z%n] for z in self.indices]
        # Compose permutations, directly forming the two transfer blocks.
        for M,z in zip(views(*self.plan.dst,self.plan.perm),self.indices):
            j,l=divmod(z,n)
            idx=np.searchsorted(z,l*n+j)
            M[:]=M[:,idx]
        self.plan.perm=self.plan.perm.astype(np.intp)

    def convert(self,A):
        n=self.n
        B=A.transpose(0,2,1,3).reshape(n*n,n*n)
        return [B[i] for i in self.ix]

    def xfer(self,H,twist,dA=None,project=True):
        dB=self.convert(dA) if dA is not None else H
        if twist: b=[x*g[None,:] for x,g in zip(dB,self.zz)]
        else: b=dB
        y=dot(b,H)
        for z,g in zip(views(*self.plan.src,y),self.zz):
            if dA is not None: z+=z.T
            if twist: z*=g[:,None]
        return self.plan.apply(y)[:1 if twist and project else 2]

    def spectrum(self,A,twist=False,even=6,odd=5,neg=False,ops=()):
        B=self.convert(A)
        X=self.xfer(B,twist)
        out=[]
        for i,T in enumerate(X):
            k=odd if i or twist else even+int(not neg)
            if not k: continue
            w,V=solve(T,k,negative=neg)
            if np.any(w<=0): raise ValueError('not enough transfer levels')
            out.append((w,V/np.sqrt(w),[]))
        for dA in ops:
            dT=self.xfer(B,twist,dA)
            for x,(_,v,values) in zip(dT,out):
                values.append((-1 if neg else 1)*(v.T@x@v))
        if len(ops)==0: return [(w,v*np.sqrt(w)) for w,v,x in out]
        return [(w,np.stack(x,axis=2)) for w,v,x in out]

    def levels(self,A,twist=False,count=12,return_vec=False):
        B=self.convert(A)
        X=self.xfer(B,twist)
        ans=[]
        for neg in [False,True]:
            for i,T in enumerate(X):
                k=count+int(not neg and i==0 and not twist)
                w,V=solve(T,k,negative=neg)
                ans.append((w,V) if return_vec else w)
        return ans


def verify():
    from model import W0
    from impurity import readout,product
    from time import perf_counter as clk
    import numpy as np
    T=Tensor.initial(W0)
    rng=np.random.default_rng(422)
    for i in range(4):
        r=Cylinder(T.g)
        B=r.convert(T.A)
        for tw in [False,True]:
            dA=T.A*rng.standard_normal(T.A.shape)
            dA=(dA+dA.transpose(3,2,1,0)+dA.transpose(2,3,0,1)+dA.transpose(1,0,3,2))/4
            for diff in (None,dA):
                if diff is None:
                    Y=product(T.A,T.A,T.g,tw)
                else:
                    Y=product(dA,T.A,T.g,tw)+product(T.A,dA,T.g,tw)
                for x,j in zip(r.xfer(B,tw,diff),r.indices):
                    np.testing.assert_allclose(x,Y[np.ix_(j,j)],atol=2e-13)
                    np.testing.assert_allclose(x,x.T,atol=2e-13)
            for (w,V),v in zip(r.spectrum(T.A,tw,even=5,odd=4),T.spectrum2(tw)):
                np.testing.assert_allclose(w,v[:len(w)],atol=2e-13)
        print('pass',i,len(T.g))
        if i<3: T=T.advance(32,inside=True)[0]


if __name__=='__main__':
    verify()
