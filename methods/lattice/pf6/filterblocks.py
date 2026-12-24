"""Parity and exchange blocks of the single-plaquette environment."""
import numpy as np
from scipy.linalg import eigvalsh
from loop import eig,flatten,blocks,paired
from blockfit import dot,Swap


def reduced(B,h,g):
    r=len(h)
    plan=Swap(h,h,h,h)
    idx=blocks(paired(h))
    f=flatten(B)
    A=[f[np.ix_(i,j)] for i,j in zip(idx,blocks(paired(g)))]
    E=plan.apply(dot(A,A,True))
    E2=[x@x for x in E]
    D=plan.apply(dot(E2,E2))[0]
    D=(D+D.T)*.5
    i,j=divmod(idx[0],r)
    pp=np.flatnonzero(i>=j)
    pm=np.flatnonzero(i>j)
    d=np.where(i[pp]==j[pp],1.,np.sqrt(2.))
    sw=np.searchsorted(idx[0],j*r+i)
    ds=(D[np.ix_(pp,pp)]+D[np.ix_(pp,sw[pp])])*(.5*d[:,None]*d)
    da=D[np.ix_(pm,pm)]-D[np.ix_(pm,sw[pm])]
    return ds,da,i[pp],j[pp],d


def filter_step(B,h,g,eps):
    r=len(h)
    ds,da,i,j,d=reduced(B,h,g)
    s,v=eig(ds)
    a=eigvalsh(da,driver='evd',check_finite=False) if len(da) else np.empty(0)
    s=np.maximum(0,s)
    scale=np.sqrt(s).sum()+np.sqrt(np.maximum(0,a)).sum()
    t=s/(s+(eps*scale)**2)
    x=(v@(t*(v.T@(i==j).astype(float))))/d
    R=np.zeros((r,r))
    R[i,j]=x
    R[j,i]=x
    return R


def verify():
    from time import perf_counter as clk
    from loop import gilt
    from loop import Tensor
    from model import FZ_PAIRS,bonds
    t=Tensor.initial(bonds(FZ_PAIRS))
    for j in range(3): t=t.advance(14,inside=True)[0]
    v=vars(t)
    t0=clk()
    B,h,_=gilt(v['A'],v['g'],6e-5,3,fast=False)
    t1=clk()
    C,k,_=gilt(v['A'],v['g'],6e-5,3,fast=True)
    t2=clk()
    def gram(A):
        x=flatten(A)
        return x.T@x
    print(B.shape,C.shape,'old',t1-t0,'new',t2-t1,'err',np.linalg.norm(gram(B)-gram(C)))
    np.testing.assert_allclose(gram(B),gram(C),atol=2e-10)


if __name__=='__main__':
    verify()
