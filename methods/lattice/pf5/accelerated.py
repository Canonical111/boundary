"""Alternative implementation for the high-rank tilted endpoint.

The bra and ket reversals can be absorbed in the precomputed factors.
This keeps two indexed transposes free of additional leg permutations.
Optionally bound the rank in the other channel as well. If kq=None, the
other channel gets the full Q exactly. Pair ranks affect only the final
observable, never a coarse-graining step.
"""
import numpy as np
from scipy.sparse.linalg import eigsh,LinearOperator
from blockfit import dot,views,size
from loop import Tensor,basis,blocks,paired,pair_flat,flatten
from environments import metric,outer,inner
from permutation import Swap,DenseSwap,lib
from cross import CrissCross,coarse,two_sided


def prepare(T,k=144,kq=None,m=.32):
    n=len(T.g)
    M,Mi=metric(T.A,T.g,m)
    A=inner(outer(T.A,M),M)
    def channel(fn,chi):
        U,h,e=basis(fn(A),paired(T.g),n*n if chi is None else chi)
        U=(Mi@U.reshape(n,-1)).reshape(n,n,len(h))
        U=(U.transpose(0,2,1)@Mi).transpose(0,2,1)
        return U,h,e
    s,q,e=channel(pair_flat,k)
    b=channel(flatten,kq) if kq is not None else None
    return (s,q,e),b


class Accelerated(CrissCross):
    def __init__(self,T,s,q,charge=1,twist=False,B=None):
        assert not twist or charge==1
        self.n=n=len(T.g)
        self.twist=twist
        self.charge=charge
        g=T.g
        self.k=len(q)
        self.q=q
        self.idx=blocks(q)
        self.fl=0 if charge>0 else 1
        self.ix=(self.idx,self.idx[::charge])
        self.count=size(*self.ix)
        self.plan=(Swap if lib else DenseSwap)(g,g,g,charge*g)
        ss=s.reshape(n*n,len(q))
        ids=self.plan.src[0]
        self.S=[ss[np.ix_(i,j)] for i,j in zip(ids,self.idx)]
        z=[(i%n)*n+i//n for i in ids]
        self.S2=[ss[np.ix_(i,j)] for i,j in zip(z,self.idx)]
        if B is None:
            Q=flatten(T.A)
            self.L=[Q[np.ix_(i,j)] for i,j in zip(ids,z)]
            self.L2=self.L[::charge]
            if twist:
                # The seam lies on opposite ends of Q on ket and bra.
                self.L2=[a*g[i//n][:,None] for a,i in zip(self.L,ids)]
                for a,i in zip(self.L,z): a*=g[i//n][None,:]
            self.R=None
        else:
            b,p,e=B
            bs=b.reshape(n*n,len(p))
            self.L=[bs[np.ix_(i,j)] for i,j in zip(ids,blocks(p))]
            self.R=[bs[np.ix_(i,j)] for i,j in zip(z,blocks(p))]
            self.L2=self.L[::charge]
            self.R2=self.R[::charge]
            if twist:
                self.L2=[a*g[i//n][:,None] for a,i in zip(self.L,ids)]
                self.R=[a*g[i//n][:,None] for a,i in zip(self.R,z)]
        self.calls=0

    def mv(self,x):
        self.calls+=1
        c=self.charge
        X=views(*self.ix,x)
        v=dot([m@b for m,b in zip(self.S,X)],self.S[::c],T=True)
        a=self.plan.apply(v)
        if self.R is None:
            z=dot([m@b for m,b in zip(self.L,a)],self.L2,T=True)
        else:
            y=[(m.T@b)@r for m,b,r in zip(self.R,a,self.R2)]
            z=dot([m@b for m,b in zip(self.L,y)],self.L2,T=True)
        a=self.plan.apply(z)
        return dot([m.T@b for m,b in zip(self.S2,a)],self.S2[::c])

    def both(self,count,neg,tol=4e-11,extra=4,vectors=False):
        if not neg: return self.solve(count,tol=tol,vectors=vectors)
        op=LinearOperator((self.count,)*2,dtype=float,matvec=self.mv)
        k=count+neg+extra
        v0=np.random.default_rng(42).standard_normal(self.count)
        if self.count<max(2*k,30):
            w,v=np.linalg.eigh(np.stack([self.mv(w) for w in np.eye(self.count)]))
        else:
            w,v=eigsh(op,k=k,which='LM',v0=v0,tol=tol,ncv=min(self.count,max(28,2*k+4)))
        if np.count_nonzero(w>0)<count or np.count_nonzero(w<0)<neg:
            return self.both(count,neg,tol,extra=extra+6,vectors=vectors)
        g=w[::-1][:count]
        u=-w[:neg]
        return ((g,v[:,::-1][:,:count]),(u,v[:,:neg])) if vectors else (g,u)


def read(T,count=7,odd=5,spin=6,k=160,kq=None,m=.32,twist=False,tol=4.e-11,extra=4):
    (s,q,err),B=prepare(T,k,kq,m)
    arr={}
    ns=[]
    for p,t,c,name in [(1,False,count+1,'E'),(-1,False,odd,'O'),(1,True,odd,'T')]:
        if (t and not twist) or not c: continue
        H=Accelerated(T,s,q,p,t,B)
        if spin: w,u=H.both(c,spin,tol,extra)
        else: w=H.solve(c,tol=tol)
        if name=='E':
            vac=w[0]
            w=w[1:]
        arr[name]=np.log(vac/w)/np.pi
        if spin: arr['s'+name]=np.log(vac/u)/np.pi
        ns.append(H.calls)
    return dict(fX=.5*np.log(vac),k=len(q),err=err,m=m,calls=np.array(ns),
                kq=kq or len(T.g)**2,errq=0. if B is None else B[2],**arr)


def verify():
    from model import W0
    T=Tensor.initial(W0)
    rng=np.random.default_rng(43)
    for i in range(4):
        (s,q,er),B=prepare(T,72,kq=625)
        for p,t in [(1,False),(-1,False),(1,True)]:
            R=CrissCross(T,s,q,p,t)
            H=Accelerated(T,s,q,p,t)
            V=Accelerated(T,s,q,p,t,B)
            x=rng.standard_normal(R.count)
            a=R.mv(x)
            for ref in [H,V]:
                b=ref.mv(x)
                np.testing.assert_allclose(a,b,atol=5.e-13)
        print('pass',i,flush=True)
        if i<3: T=T.advance(25,inside=True)[0]


def benchmark(tag='proj32',i=19):
    from time import perf_counter as clk
    np.set_printoptions(precision=7,suppress=True,linewidth=150)
    T=coarse(tag,i)
    for kq in [None,104,144,192]:
        t0=clk()
        a=read(T,count=9,odd=5,spin=6,k=160,kq=kq)
        v=np.r_[a['fX']*16,a['E'],a['O'],a['sE'],a['sO']]
        if kq is None:
            ref=v
            print('ref',ref)
        print('kq',kq,'time',round(clk()-t0,3),'calls',a['calls'],'err',a['errq'],
              'shifts ppm',np.round((v-ref)*1.e6,1),flush=True)


if __name__=='__main__':
    verify()
    benchmark()
