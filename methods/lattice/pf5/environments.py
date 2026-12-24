"""Positive bond metrics and initial weighted factorization for the square."""
import numpy as np
from loop import eig, blocks, basis, pair_flat, paired


def matrix_function(X,g,exponent,floor=1e-8):
    Y=np.zeros_like(X)
    for ix in blocks(g):
        if len(ix):
            w,v=eig(X[np.ix_(ix,ix)])
            Y[np.ix_(ix,ix)]=(v*np.maximum(w,floor)**exponent)@v.T
    return Y


def outer(A,F):
    """Contract both external legs a,b of A[x,a,b,y] with F[old,new]."""
    r,n=A.shape[:2]
    m=F.shape[1]
    y = A.transpose(0,2,3,1).reshape(r*r*n,n)@F
    z = y.reshape(r,n,r,m).transpose(0,3,2,1).reshape(-1,n)@F
    return z.reshape(r,m,r,m).transpose(0,1,3,2)


def inner(A,F):
    r,n=A.shape[:2]
    m=F.shape[1]
    t = F.T@A.reshape(r,-1)
    return (t.reshape(-1,r)@F).reshape(m,n,n,m)


def corner_metric(A,runs=6):
    """Infinite open-chain norm environment in the internal loop direction."""
    r,n=A.shape[:2]
    z=A.reshape(r,-1)
    w=np.eye(r)
    for _ in range(runs):
        U=(w@z).reshape(r,n,n,r)
        w=z@U.transpose(3,2,1,0).reshape(r,-1).T
        w/=np.linalg.norm(w)
    return (w+w.T)*.5


def weighted_svd(B,h,g,chi,initial=.5):
    r,n=B.shape[:2]
    if initial:
        M=corner_metric(B)
        D=matrix_function(M,h,initial,1e-7)
        inv=matrix_function(M,h,-initial,1e-7)
        W=inner(B,D)
    else:
        W=B
    U,q,err=basis(pair_flat(W),paired(h,g),chi)
    if initial:
        U=inv@U.reshape(r,-1)
    return U.reshape(r,n,len(q)),q,err


def metric(A,g,weight=.25,floor=1e-6):
    n=len(g)
    x=A.transpose(1,0,2,3).reshape(n,-1)
    R = x@x.T
    R /= np.linalg.norm(R)
    return matrix_function(R,g,weight,floor),matrix_function(R,g,-weight,floor)
