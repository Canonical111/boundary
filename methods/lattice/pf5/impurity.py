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
from tangent import extrap,chart
from series import opts


def normalize(dA,A):
    # Project out the normalization mode after every step.
    dz=(dA.ravel()@A.ravel())
    return dA-dz*A,dz


def source(p,D):
    """dA/dt, log p -> log p + t*D, in a fixed local gauge."""
    W=bonds(p)
    V=split_weights(W)
    dW=bonds(p*np.pad(D,(0,8-len(D))))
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


def operators(T,dAs,twist=False,even=6,odd=5,keep=0):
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


def readout(T,dAs,twist=False,odd=5,fast=False):
    if fast:
        from row import Cylinder
        cylinder=Cylinder(T.g)
        rows=cylinder.spectrum(T.A,even=6,odd=odd,ops=dAs)
        if twist: rows+=cylinder.spectrum(T.A,True,odd=odd,ops=dAs)
    else:
        rows=operators(T,dAs,odd=odd)
        if twist: rows+=operators(T,dAs,True,odd=odd)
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


def run(p,opt,D=None,weight=None,power=1.,fitted=True,out=None,verbose=True,
        twist=False,odd=5,measure=True,save_tensors=None,linear=None):
    if D is None: D=np.eye(6)
    if weight is None: weight=opt['weight']
    t0=clk()
    T=Tensor.initial(bonds(p))
    dAs=[source(p,v)[0] for v in D.T]
    n=opt['n']
    args={k:v for k,v in opt.items() if k!='n'}
    assert args['inside']
    rows=[]
    for i in range(n+1):
        if save_tensors:
            np.savez(Path('runs')/f'{save_tensors}_{i:02}.npz',A=T.A,g=T.g)
        if i>=1 and measure:
            r=readout(T,dAs,twist=twist,odd=odd)
            c,dc=np.nan,np.full(D.shape[1],np.nan)
            if i>=3:
                c=32/np.pi*(rows[-2]['f']-(r['f']+rows[-1]['z']+2*rows[-2]['z'])/4)
                dc=32/np.pi*(rows[-2]['df']-(r['df']+rows[-1]['dz']+2*rows[-2]['dz'])/4)
            r.update(n=i,L=2**(1+i/2),c=c,dc=dc,norms=[np.linalg.norm(x) for x in dAs])
        if i<n:
            U,meta=T.advance(record=True,**args)
            if linear and i>=args['exact']:
                from linearized import Variations
                P=Variations(T,U,meta,weight,power,fitted,**linear)
            else:
                P=Tangent(T,U,meta,weight,power,fitted)
            dAs,dz=zip(*(P.apply(dA) for dA in dAs))
            if i>=1 and measure:
                r.update(z=meta['local'],dz=np.array(dz),loss=meta.get('loss',0.))
            T=U
        elif measure:
            r.update(z=np.nan,dz=np.full(D.shape[1],np.nan),loss=np.nan)
        if i>=1 and measure:
            rows.append(r)
            if verbose:
                print(i,'time',round(clk()-t0,2),'c',round(c,7),'dc',dc.round(6),
                      'J',np.linalg.norm(r['J'],axis=0).round(5),flush=True)
            data={k:np.stack([b[k] for b in rows]) for k in rows[0]}
            if out is not None: np.savez(out,p=p,D=D,**data)
    return data


def verify():
    from strip import spectrum
    from diagonal import dspec
    from model import CHINV
    from response import read
    p,D,L,M,G,c=read('resp2')
    opt=opts(32,n=12,sweeps=24)
    tic=clk()
    np.set_printoptions(precision=7,suppress=True,linewidth=150)
    a=run(p,opt,D=D,out='runs/imp1.npz')
    indices=np.r_[1:7,8:12]
    for i,(fun,l) in enumerate([(dspec,2),(spectrum,4),(dspec,4),(spectrum,8),(dspec,8)]):
        if i==0: continue
        z,j=fun(bonds(p),l,grads=True)
        err=a['J'][i,:10]-(j[indices]@CHINV[:,:6])@D
        print(i+1,'exact J max',abs(err).max(),'low',abs(err[[0,1,6,7]]).max())
        if i<=2: np.testing.assert_allclose(err[:4],0,atol=2e-10)
    fmt=lambda x:np.round(x,4)
    for i in range(2,12):
        rel=np.linalg.norm(a['J'][i,:10]-M[i+1],axis=0)/np.linalg.norm(M[i+1],axis=0)
        print(i+1,'rel to FD',fmt(rel),'dc',fmt(a['dc'][i]),'fd',fmt(.5*(c[1::2,i+1]-c[2::2,i+1])))
    print('J',fmt(a['J'][-1,:10]/.014))
    print('R',fmt(a['R'][-1]/.014))
    print('time',clk()-tic)


if __name__=='__main__':
    verify()
