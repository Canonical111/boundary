"""Parity-reduced deferred contraction of a two-site tilted cylinder."""
import numpy as np
from scipy.sparse.linalg import eigsh,LinearOperator
from loop import Tensor,basis,paired,pair_flat,flatten,blocks
from blockfit import Swap,dot,views,size
from environments import metric,outer,inner
from deferred import Cylinder as Reference


def two_sided(T,k=None,m=.32):
    n=len(T.g)
    if k is None: k=n*n
    M,Mi=metric(T.A,T.g,m)
    A=inner(outer(T.A,M),M)
    s,q,err=basis(pair_flat(A),paired(T.g),k)
    s=(Mi@s.reshape(n,-1)).reshape(n,n,len(q))
    s=(s.transpose(0,2,1)@Mi).transpose(0,2,1)
    return s,q,err


class CrissCross:
    def __init__(self,T,s,q,charge=1,twist=False):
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
        self.plan=Swap(g,g,g,charge*g)
        Q=flatten(T.A)
        ss=s.reshape(n*n,len(q))
        self.S=[ss[np.ix_(i,j)] for i,j in zip(self.plan.src[0],self.idx)]
        self.Q=[Q[np.ix_(i,i)] for i in self.plan.src[0]]
        self.zz=[g[z//n] for z in self.plan.src[0]]
        self.Qg=[x*z[None,:] for x,z in zip(self.Q,self.zz)] if twist else self.Q
        for mat,ab,cd in zip(views(*self.plan.dst,self.plan.perm),*self.plan.dst):
            i,j=divmod(ab,n)
            k,l=divmod(cd,n)
            mat[:]=mat[np.ix_(np.searchsorted(ab,j*n+i),np.searchsorted(cd,l*n+k))]
        self.plan.perm=self.plan.perm.astype(np.intp)
        self.calls=0

    def mv(self,x):
        self.calls+=1
        X=views(*self.ix,x)
        v=dot([m@b for m,b in zip(self.S,X)],self.S[::self.charge],T=True)
        a=self.plan.apply(v)
        z=dot([m@b for m,b in zip(self.Qg,a)],self.Qg[::self.charge])
        a=self.plan.apply(z)
        return dot([m.T@b for m,b in zip(self.S,a)],self.S[::self.charge])

    def solve(self,count=8,neg=False,tol=4e-11,vectors=False):
        op=LinearOperator((self.count,)*2,dtype=float,matvec=self.mv)
        if self.count<max(count+3,24):
            w,v=np.linalg.eigh(np.stack([self.mv(v) for v in np.eye(self.count)]))
        else:
            v0=np.random.default_rng(42).standard_normal(self.count)
            w,v=eigsh(op,k=count,which='SA' if neg else 'LA',tol=tol,v0=v0,
                    ncv=max(20,2*count+4),return_eigenvectors=True)
        if neg: w,v=-w[:count],v[:,:count]
        else: w,v=w[::-1][:count],v[:,::-1][:,:count]
        return (w,v) if vectors else w


def read(T,count=10,k=128,m=.32,twist=False,negative=False,tol=1e-10):
    s,q,err=two_sided(T,k,m)
    args=[(1,False),(-1,False)]
    if twist: args.append((1,True))
    levels=[]
    for p,t in args:
        op=CrissCross(T,s,q,p,t)
        levels.append(op.solve(count+int(p==1 and not t),tol=tol))
        if negative: levels.append(op.solve(count,neg=True,tol=tol))
    vv=levels[0][0]
    levels[0]=levels[0][1:]
    return np.log(vv)/2,np.log(vv/np.maximum(np.stack(levels),1e-40))/np.pi,err


def verify():
    from model import W0
    T=Tensor.initial(W0)
    rng=np.random.default_rng(237)
    for i in range(4):
        s,q,err=two_sided(T,k=69)
        for p,t in [(1,False),(-1,False),(1,True)]:
            H=CrissCross(T,s,q,p,t)
            Y=Reference(T,s=(s,q))
            v=rng.standard_normal(H.count)
            x=np.zeros((len(q),len(q)))
            for mat,a,b in zip(views(*H.ix,v),*H.ix):
                x[np.ix_(a,b)]=mat
            z=Y.mv(x,t)
            for mat,a,b in zip(views(*H.ix,H.mv(v)),*H.ix):
                np.testing.assert_allclose(z[np.ix_(a,b)],mat,atol=2e-13)
        print(i,T.A.shape,'verified')
        if i<3: T=T.advance(25,inside=True)[0]


def coarse(tag,i):
    a=np.load(f'runs/{tag}/s{i:02}.npz')
    from loop import ring
    B=ring(a['s'],True)
    return Tensor(B/np.linalg.norm(B),a['q'],i)


def demo(tag='proj32',i=12):
    from time import perf_counter as clk
    np.set_printoptions(precision=7,linewidth=150)
    from measure import compare
    T=coarse(tag,i)
    t0=clk()
    for k in [60,108,168]:
        f,G,err=read(T,count=11,k=k)
        print(k,'cost',round(clk()-t0,2),err,'f',f,'G',G,flush=True)
    U=coarse(tag,i+1)
    f,g=compare(U)
    print('normal',np.array([x[:11] for x in g[:2]]))


if __name__=='__main__':
    verify()
    demo()
