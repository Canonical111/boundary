"""Parity-block contraction kernels for the variational TNR step.

PF6 puts every state in one block. The cost and gradient
are identical to variational.Fit, including its normalization.
"""
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from loop import paired, blocks, flatten


def views(xs,ys,buf):
    m=len(xs[0])*len(ys[0])
    return buf[:m].reshape(len(xs[0]),len(ys[0])),buf[m:].reshape(len(xs[1]),len(ys[1]))


def indices(a,b):
    if b is None: return blocks(a)
    return blocks(paired(a,b))


def size(xs,ys):
    return sum(len(x)*len(y) for x,y in zip(xs,ys))


class Swap:
    """Reshuffle ik,jl <-> ij,kl in the presence of parity."""
    def __init__(self,a,b,c,d):
        self.src=(indices(a,b),indices(c,d))
        self.dst=(indices(a,c),indices(b,d))
        self.count=size(*self.src)
        dims=tuple(map(len,(a,b,c,d)))
        # Number each full ab and cd index inside its parity block.
        la,lb=self.src
        ac,bd=self.dst
        r,s,t,u=dims
        ia=np.empty(r*s,np.int32)
        ib=np.empty(t*u,np.int32)
        for k in (0,1):
            ia[la[k]]=np.arange(len(la[k]))
            ib[lb[k]]=np.arange(len(lb[k]))
        ia=ia.reshape(r,s)
        ib=ib.reshape(t,u)
        va=(a<0).astype(np.int32)
        vb=(b<0).astype(np.int32)
        off1=len(la[0])*len(lb[0])
        self.perm=np.empty(self.count,np.int32)
        for k,z in enumerate(views(ac,bd,self.perm)):
            i=ac[k]//t
            j=ac[k]%t
            h=bd[k]//u
            l=bd[k]%u
            for sa in (0,1):
                for sb in (0,1):
                    aa=np.flatnonzero(va[i]==sa)
                    bb=np.flatnonzero(vb[h]==sb)
                    parity=sa^sb
                    right=ib[j[aa,None],l[bb]]
                    left=ia[i[aa,None],h[bb]]
                    z[aa[:,None],bb]=left*len(lb[parity])+right+off1*parity
        self.back=None

    def apply(self,inp):
        return views(*self.dst,inp.take(self.perm))

    def undo(self,inp):
        if self.back is None:
            self.back=np.empty_like(self.perm)
            self.back[self.perm]=np.arange(self.count)
        return views(*self.src,inp.take(self.back))


def dot(A,B,T=False):
    sizes=[(a.shape[0],b.shape[0 if T else 1]) for a,b in zip(A,B)]
    m=sizes[0][0]*sizes[0][1]
    out=np.empty(m+sizes[1][0]*sizes[1][1])
    for c,a,b,sh in zip((out[:m],out[m:]),A,B,sizes):
        np.matmul(a,b.T if T else b,out=c.reshape(sh))
    return out


class BlockFit:
    def __init__(self,A,h,q,g,orig=None):
        # orig labels the uncompressed inner links in the target.
        f=g if orig is None else orig
        self.reg_idx=blocks(paired(h,q))
        self.ext=blocks(g)
        self.n=len(g)
        self.y=Swap(h,g,h,g)
        self.a=Swap(h,h,f,f)
        self.b=Swap(h,h,h,h)
        self.c=Swap(h,q,h,q)
        aa=Swap(f,f,f,f)
        x=flatten(A)
        self.flat=[x[np.ix_(i,j)] for i,j in zip(indices(f,f),indices(g,g))]
        cov=aa.apply(dot(self.flat,self.flat,True))
        self.norm=sum(np.sum(np.square(i@i)) for i in cov)
        self.iu=[np.ix_(i,j) for i,j in zip(indices(h,g),blocks(q))]
        self.isig=[np.ix_(i,j) for i,j in zip(self.reg_idx,self.ext)]

    def cube(self,E,grad):
        C=[e@e for e in E]
        val=sum((e.ravel()@e.ravel()) for e in C)
        return val,dot(C,E) if grad else None

    def fun(self,s,grad=False):
        r,n,k=s.shape
        u=s.reshape(r*n,k)
        U=[u[i] for i in self.iu]
        X=self.y.apply(dot(U,U,T=True))
        ab,H=self.cube(self.a.apply(dot(X,self.flat,T=True)),grad)
        bb,J=self.cube(self.b.apply(dot(X,X,T=True)),grad)
        val=(self.norm-2*ab+bb)/self.norm
        if not grad:
            return val,ab,bb
        K=self.a.undo(H)
        F=self.y.undo(dot(K,self.flat))
        res=np.zeros_like(u)
        for i,b,v in zip(self.iu,F,U):
            res[i]=b@v
        G=-res.reshape(r,n,k).transpose(0,2,1).reshape(r*k,n)
        W=s.transpose(0,2,1).reshape(r*k,n)
        t=[W[i] for i in self.isig]
        T=self.c.apply(dot(t,t,T=True))
        N=self.c.undo(dot(views(*self.b.dst,J),T))
        for i,m,x in zip(self.isig,N,t):
            G[i]+=m@x
        return val,ab,bb,G,N

    def inv(self,N,g,reg):
        v=np.zeros_like(g)
        e=max(A.diagonal().max(initial=0) for A in N)*reg
        for ix,A in zip(self.isig,N):
            if len(A):
                A.ravel()[::len(A)+1]+=e
                L=cho_factor(A.T,check_finite=False,overwrite_a=True)
                v[ix]=cho_solve(L,g[ix],check_finite=False)
        return v


def check():
    from time import perf_counter as clk
    from variational import Fit
    from loop import Tensor
    from model import FZ_PAIRS,bonds
    t=Tensor.initial(bonds(FZ_PAIRS))
    for j in range(3): t=t.advance(14,inside=True)[0]
    for k in (12,14):
        _,info=t.advance(k,eps=7e-5,record=True)
        s=info['s']
        h=info['h']
        q=_.g
        print('k',k,len(h),flush=True)
        for xf in [0,1]:
            a=Fit(t.A,h,q) if xf==0 else BlockFit(t.A,h,q,t.g)
            start=clk()
            for j in range(8):
                out=a.fun(s,True)
                z=a.inv(out[-1],out[-2],.01)
            print(xf,(clk()-start)/8,out[:3],flush=True)
            if xf==0:
                ref=list(out[:4])+[z]
            else:
                for x,y in zip(ref,list(out[:4])+[z]):
                    np.testing.assert_allclose(x,y,atol=2e-13,rtol=1e-10)


if __name__=='__main__':
    check()
