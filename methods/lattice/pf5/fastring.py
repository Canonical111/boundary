"""Parity-block ring contraction and exact derivative at a fitted S.

Uses only the on-site spin reflection. The internal charges may be inferred
from S if no filter history is retained. The nonzero entries are determined
by conservation of g. No block is dropped on grounds of magnitude.
"""
import numpy as np
from blockfit import dot,views,indices
from permutation import Swap,DenseSwap,scatter,lib
from loop import Tensor,ring,blocks,paired
from impurity import diff_ring,normalize


def infer(s,g,q):
    r,n,k=s.shape
    x=np.abs(s.reshape(r,n*k)).argmax(axis=1)
    return g[x//k]*q[x%k]


class Ring:
    def __init__(self,s,g,q,h=None):
        self.s=s
        self.r,self.n,self.k=r,n,k=s.shape
        self.g,self.q=g,q
        h=self.h=infer(s,g,q) if h is None else h
        assert h.shape==(r,) and g.shape==(n,) and q.shape==(k,)
        self.idx=indices(h,q)
        self.ix=[np.ix_(i,j) for i,j in zip(self.idx,blocks(g))]
        self.plan=(Swap if lib else DenseSwap)(h,q,h,q)
        self.z=blocks(paired(q))
        self.zt=[(i%k)*k+i//k for i in self.z]
        self.X=self.split(s)
        a=self.plan.apply(dot(self.X,self.X,True))
        self.V=[v.T for v in a]
        self.A=[v@v.T for v in self.V]
        self.norm=np.sqrt(sum(v.ravel()@v.ravel() for v in self.A))

    def split(self,s):
        u=s.transpose(0,2,1).reshape(self.r*self.k,self.n)
        return [u[ix] for ix in self.ix]

    def assemble(self,vals):
        k=self.k
        D=np.zeros((k*k,k*k))
        for i,j,x in zip(self.z,self.zt,vals):
            scatter(D,x,i,j)
        return D.reshape(k,k,k,k)

    def tensor(self,n,lognorm=0.):
        return Tensor(self.assemble([a/self.norm for a in self.A]),self.q,n,lognorm)

    def vary(self,dS,divisor=None,ref=None):
        x=dot(self.split(dS),self.X,True)
        for t in views(*self.plan.src,x): t+=t.T
        v=self.plan.apply(x)
        vals=[]
        dz=0.
        c=self.norm if divisor is None else divisor
        for d,y,b in zip(v,self.V,self.A):
            a=d.T@y.T
            a+=a.T
            dz+=a.ravel()@b.ravel()
            vals.append(a)
        dz/=c*c
        if ref is None:
            out=self.assemble([(z-dz*a)/c for z,a in zip(vals,self.A)])
        else:
            out=self.assemble([z/c for z in vals])
            return normalize(out,ref)
        return out,dz


def apply_ring(s,ds,q,n,g,h=None):
    R=Ring(s,g,q,h)
    U=R.tensor(n)
    dAs,dz=zip(*(R.vary(d) for d in ds))
    return U,dAs,np.array(dz)


def check():
    from time import perf_counter as clk
    for tag,i in [('proj32',8),('proj40',16),('proj48',27)]:
        a=np.load(f'runs/{tag}/s{i:02}.npz')
        g=np.load(f'runs/{tag}/s{i-1:02}.npz')['q']
        s,q,ds=a['s'],a['q'],a['ds']
        forbidden=infer(s,g,q)[:,None,None]*g[None,:,None]*q[None,None,:]<0
        # A dense eigensolve fixing the gauge in older data can leak at
        # roundoff in nearly degenerate spaces. Compare the same variation.
        assert np.linalg.norm(ds[:,forbidden])<2e-10*np.linalg.norm(ds)
        ds[:,forbidden]=0.
        s[forbidden]=0.
        tic=clk()
        T,dAs,z=apply_ring(s,ds,q,i,g)
        t1=clk()
        A=ring(s,True)
        norm=np.linalg.norm(A)
        A/=norm
        np.testing.assert_allclose(T.A,A,atol=2e-14)
        err=0.
        for da,d,u in zip(dAs,ds,z):
            b,v=normalize(diff_ring(s,d)/norm,A)
            err=max(err,np.linalg.norm(da-b)/np.linalg.norm(b))
            np.testing.assert_allclose(v,u,atol=2.e-12)
        assert err<1.e-12
        print(tag,'err',err,'optimized',t1-tic,'ref incl check',clk()-t1,flush=True)


if __name__=='__main__': check()
