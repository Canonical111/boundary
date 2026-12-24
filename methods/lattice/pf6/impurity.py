"""Differential coarse graining with the TNR filters held fixed.

For a fitted pair S S^t and dual P (P^t S = 1), the differential factor
dS = dC P - S(P^t dC P)/2 reproduces all perturbations in the tangent space.
This is an impurity estimator. It does not differentiate the minimization
and the filter choices. Compare against finite changes in the bare couplings.
"""
from time import perf_counter as clk
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from model import bonds, split_weights, SIGN
from loop import Tensor,paired,blocks,ring,to_corner,pair_flat
from environments import metric,outer,inner,corner_metric,matrix_function

from series import opts


def normalize(dA,A):
    # Project out the normalization mode after every step.
    dz=(dA.ravel()@A.ravel())
    return dA-dz*A,dz


def source(p,D):
    """dA/dt, log p -> log p + t*D, in a fixed local gauge."""
    W=bonds(p)
    V=split_weights(W)
    dW=bonds(p*np.pad(D,(0,20-len(D))))
    dW[0,0]=0
    dV=.5*dW@np.linalg.inv(V).T
    Y=np.einsum('pi,pj,pk,pl->ijkl',dV,V,V,V,optimize=True)
    X=Y+Y.transpose(1,0,2,3)+Y.transpose(1,2,0,3)+Y.transpose(1,2,3,0)
    T=Tensor.initial(W)
    return normalize(X/np.exp(T.lognorm),T.A)


def dual(T,meta,weight=.4,power=1.,fitted=True):
    """Positive inner product for projection onto the fitted pair."""
    s=meta['s']
    F=meta['filt']
    r,n,k=s.shape
    M,Mi=metric(T.A,T.g,weight)
    B=to_corner(s) if fitted else inner(T.A,F)
    x=corner_metric(outer(B,M))
    H=matrix_function(x,meta['h'],power)
    Q=(H@s.reshape(r,n*k)).reshape(r,n,k).transpose(0,2,1)@(M@M)
    Q=Q.transpose(0,2,1).reshape(r*n,k)
    C=s.reshape(r*n,k).T@Q
    return (Q@np.linalg.inv(C)).reshape(r,n,k)


def diff_ring(s,ds):
    """Derivative of ring for the inside schedule."""
    r,n,k=s.shape
    a=s.transpose(1,0,2).reshape(n,r*k)
    d=ds.transpose(1,0,2).reshape(n,r*k)
    def cvt(x):
        return x.reshape(r,k,r,k).transpose(1,3,0,2).reshape(k*k,r*r)
    v=cvt(a.T@a)
    w=d.T@a
    dv=cvt(w+w.T)
    z=dv@v.T
    z=(z+z.T).reshape(k,k,k,k).transpose(0,1,3,2)
    return np.ascontiguousarray((z+z.transpose(1,0,3,2))*.5)


class Tangent:
    def __init__(self,T,U,meta,weight=.4,power=1.,fitted=True):
        self.T,self.U=T,U
        self.s,self.F=s,F=meta['s'],meta['filt']
        r,n,k=s.shape
        self.P=dual(T,meta,weight,power,fitted)
        self.Q=(F@self.P.reshape(r,n*k)).reshape(n*n,k)
        self.norm=np.exp(meta['local'])

    def apply(self,dA):
        s=self.s
        r,n,k=s.shape
        V=pair_flat(dA)@self.Q
        V=(self.F.T@V.reshape(n,n*k)).reshape(r*n,k)
        C=self.P.reshape(r*n,k).T@V
        dS=V-.25*s.reshape(r*n,k)@(C+C.T)
        dU=diff_ring(s,dS.reshape(s.shape))/self.norm
        return normalize(dU,self.U.A)


def product(A,B,g,twist=False):
    n=len(g)
    x=A.transpose(0,2,1,3).reshape(n*n,n*n)
    y=B.transpose(1,3,0,2)
    if twist: y=y*g
    w=(x@y.reshape(n*n,n*n).T).reshape(n,n,n,n)
    if twist: w=w*g[None,:,None,None]
    return w.transpose(0,2,3,1).reshape(n*n,n*n)


def operators(T,dAs,twist=False,even=13,odd=0,keep=0):
    """Transfer energy derivatives. Off-diagonal values depend on slicing."""
    g,n=T.g,len(T.g)
    X=product(T.A,T.A,g,twist)
    out={}
    for i,ix in enumerate(blocks(paired(g))[:1 if twist else 2]):
        count=(odd if i or twist else 1+even)
        if not count: continue
        w,V=eigh(X[np.ix_(ix,ix)],check_finite=False,driver='evd')
        w=w[::-1][:count]
        if np.any(w<=0): raise ValueError('not enough positive levels')
        v=V[:,::-1][:,:count]/np.sqrt(w)
        out[i]=dict(w=w,v=v,ix=ix,op=[])
    for dA in dAs:
        Y=product(T.A,dA,g,twist)+product(dA,T.A,g,twist)
        for i,z in out.items():
            ix,v=z['ix'],z['v']
            z['op'].append(v.T@Y[np.ix_(ix,ix)]@v)
    return [(z['w'],np.stack(z['op'],axis=2)) for z in out.values()]


def readout(T,dAs,fast=False):
    from row import Cylinder
    J=len(dAs)
    ev,dlog=Cylinder(T.g).spectrum(T.A,even=min(J+10,len(T.g)**2-2),odd=0,ops=dAs)[0]
    # Some positive transfer levels are reflection-odd, or are aliases of spin 2.
    # Select a spanning set of responses, weighting low gaps preferentially.
    X=dlog[1:,0,:].copy()*np.sqrt(ev[1:,None]/ev[0])
    keep=[0]
    for _ in range(J):
        j=np.linalg.norm(X,axis=1).argmax()
        v=X[j]/np.linalg.norm(X[j])
        X-=np.outer(X@v,v)
        keep.append(1+j)
    ix=np.sort(keep)
    rows=[(ev[ix],dlog[ix][:,ix,:])]
    ev,dlog=rows[0]
    v0,d0=ev[0],dlog[0,0]
    R=-dlog[1:,0]/np.pi
    w=np.concatenate([g for g,v in rows])[1:]
    dw=np.vstack([np.einsum('iik->ik',a) for g,a in rows])[1:]
    G=np.log(v0/w)/np.pi
    J=(d0-dw)/np.pi
    ret=dict(f=np.log(v0)/2,df=.5*d0,G=G,J=J,R=R)
    for i,(g,V) in enumerate(rows):
        O=-V/np.pi
        O[np.diag_indices(len(g))]+=d0/np.pi
        ret[f'O{i}']=O
    return ret
