"""Tangent estimates from finite periodic strips. No continuum inputs.

Measurements include all six periodic even and first four periodic odd
levels. The fifth periodic odd level and projected twists are held out.
"""
import numpy as np
from scipy.linalg import eigh
from model import bonds, CHINV
from strip import strip,spectrum

IND = np.r_[0:6,7:11]


def chart(p,L=8):
    """S maps shifts in six log weights to vacuum form factors at width L."""
    w=bonds(p)
    T=strip(L)
    eig,V=T.solve(w,7)
    R=-L**2/(2*np.pi)*(T.overlaps(eig,V)[1:]@CHINV)[:,:6]
    gaps,J=spectrum(w,L,odd=4,grads=True)
    M=((J[1:,:]@CHINV)[IND,:6])@np.linalg.inv(R)
    sign=np.sign(M[np.argmax(abs(M),axis=0),np.arange(6)])
    return R*sign[:,None],M*sign,2-gaps[1:7]


def add(p,x):
    return np.r_[p[:6]*np.exp(x),p[6:]]


def extrap(vac='runs/vac.npz',diag='runs/diag.npz',k=3):
    """Stationary maxima of vacuum differences. Assume a common limit with
    separate orientation corrections, fitted only on actual finite strips.
    Smooth log weights suppress the overall normalization nuisance.
    """
    with np.load(vac) as v,np.load(diag) as d:
        P=v['p'][-1]
        Q=np.r_[v['p'][-k:,:6],d['p'][-k:,:6]]
        h=np.r_[v['h'][-k:],d['h'][-k:]]
        L=np.sqrt(h*(h-1))*np.repeat([1,np.sqrt(2)],k)
        logs=np.log(Q/P[:6])
        # Projection axes from paired local Hessians.
        ev,A=eigh(d['H'][-1],v['H'][-1])
        y=np.log(ev[::-1])/np.log(2)
        A=A[:,::-1]
    out=[]
    for a in [1.,1.5,2.]:
        s=[]
        for j,r in enumerate((np.linalg.inv(A)@logs.T)):
            X=[np.ones(2*k)]
            for q in (0,1):
                mask=np.repeat([1-q,q],k)
                X.extend([mask*L**(-a-y[j]),mask*L**(-2.5-y[j])])
            s.append(np.linalg.lstsq(np.stack(X).T,r,rcond=None)[0][0])
        out.append(A@np.asarray(s))
    return add(P,np.median(out,axis=0))


def gaps(data):
    a=data['gaps']
    return np.hstack([a[:,0,:6],a[:,1,:4]])


def predict(p,reference,Nmin=5,Nmax=None,powers=(.75,),tilt=True,weights=None,
            shift=None,yref=None):
    """Least squares with 10 free plateaux, unknown correction amplitudes and
    6 shared growing modes. Exponents are seeded from periodic strips.
    This is a shooting heuristic, not the final extrapolation.
    """
    R,M,y=chart(p)
    if yref is not None: y=yref
    sel=slice(Nmin,Nmax)
    g=gaps(reference)[sel]
    L=reference['L'][sel]
    n=reference['n'][sel]
    design=[np.ones(len(n))]+[(L[0]/L)**a for a in powers]
    if tilt: design.append((-1.)**n*(L[0]/L)**2)
    d=np.stack(design).T
    # Eliminate nuisance plateaux and decreasing terms first.
    orth=np.linalg.qr(d,mode='complete')[0][:,d.shape[1]:].T
    V=(L[:,None]/L[-1])**y
    D=np.einsum('na,ia->nia',orth@V,M)
    rhs=orth@g
    if weights is not None:
        D*=weights[None,:,None]
        rhs*=weights
    a=np.linalg.lstsq(D.reshape(-1,6),rhs.ravel(),rcond=None)[0]
    correction=-np.linalg.solve(R,a*(8/L[-1])**y)
    Gcorr=g-(V*a)@M.T
    z=np.linalg.lstsq(d,Gcorr,rcond=None)[0]
    return dict(p=add(p,correction),inc=correction,amp=a,ir=z[0],coeff=z[1:],
                rms=np.sqrt(np.mean((d@z-Gcorr)**2)),y=y)


if __name__=='__main__':
    np.set_printoptions(precision=9,suppress=True,linewidth=150)
    p=extrap()
    r,m,y=chart(p)
    print('seed',p)
    print('Y',y)
    print('unit responses',m)
    print('vacuum to state matrix',r)
    for k in (3,4,5):
        print(k,extrap(k=k),r@np.log(extrap(k=k)[:6]/p[:6]))
    print('relative axis',r@np.log(np.load('runs/vac.npz')['p'][-1,:6]/p[:6]))
    print('relative diagonal',r@np.log(np.load('runs/diag.npz')['p'][-1,:6]/p[:6]))
