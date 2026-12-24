"""Smoothed Cardy primary counts and mean OPE tails on the principal series.

All momenta are real, in dP on P >= 0. Unit-state normalization gives
mean |C_ijP|^2 ~ C0(P_i,P_j,P)/g^2 and dN ~ g^2 rho0(P) dP.
See Numasawa & Tsiares, arXiv:2202.01633, eqs. (2.22), (3.14),
(3.17), (4.11), (5.10). No vacuum or discrete residues are included.
"""
from functools import lru_cache
import numpy as np
from numpy import pi
from packets import params, rule
from scipy.fft import fft, next_fast_len
from math import comb

def rho0(c,P):
    """Vacuum density in dP. Positive for P>0 and 1<c<25."""
    b,Q=params(c)
    P=np.asarray(P,dtype=float)
    return 4*np.sqrt(2.)*(np.sinh(pi*Q*P)**2+np.sin(2*pi*b.imag*P)**2)

def count(c,g,lo,hi):
    """Smoothed expected number of primaries, including copies, in [lo,hi] in P."""
    b,Q=params(c)
    lo,hi=np.asarray(lo,dtype=float),np.asarray(hi,dtype=float)
    if np.any(lo<0) or np.any(hi<lo) or np.any(np.asarray(g)<=0):
        raise ValueError('require 0 <= lo <= hi and g > 0')
    mid=(hi+lo)/2
    wid=hi-lo
    a=2*pi*Q
    k=4*pi*b.imag
    # Differences of the primitives via angle addition.
    return 4*np.sqrt(2.)*np.square(g)*(np.cosh(a*mid)*np.sinh(a*wid/2)/a
                                      -np.cos(k*mid)*np.sin(k*wid/2)/k)

@lru_cache(maxsize=24)
def _gauss(order):
    return np.polynomial.legendre.leggauss(order)

def nodes(lo,hi,panels,order=12):
    """Composite Gauss rule in P with positive weights."""
    if not (0 <= lo < hi and panels>0 and order>0):
        raise ValueError('invalid integration range or settings')
    x,w=_gauss(order)
    half=(hi-lo)/(2*panels)
    P=lo+half*(1+x+2*np.arange(panels)[:,None])
    return P.ravel(),np.tile(w*half,panels)

@lru_cache(maxsize=8)
def _table(c,step):
    _,Q=params(c)
    if step<=0:
        raise ValueError('positive Barnes step required')
    # The first resonance of the denominator has width pi*Q. Subdivide
    # to resolve it, and put resonance centers on panel boundaries.
    period=2*pi*params(c)[0].imag
    step=period/np.ceil(period/min(step,6*Q))
    t,w,den,_=rule(c,step)
    e=np.expm1(-Q*t/2)
    # e here means exp(-Qt/2)-1. Scale exp^3 - 9 exp + 8
    # with a first-order Taylor subtraction in the same integrand.
    base=np.dot(w,den*(e*e*(3+e)-6*e)-3*Q/t) - 3*Q/((len(t)//16)*step)
    return t/2,w*den,e,base-np.log(2.)/2

def log_c0_direct(c,x,y,P,step=0.3):
    """Log C0(x,y,P), with scalar *momenta* x,y and scalar or array P.

    Combine all log double Gamma terms into a single real integral.
    Writing a=cos(xt)-1, b=cos(yt)-1, d=cos(Pt)-1, and e=exp(-Qt/2)-1,
    the numerator of the common Barnes integrand is
      e^2(3+e)-6e + 8(ab+ad+bd+abd-e(a+b+d)) -4(1+e)(a^2+b^2+d^2).
    The quadratic counterterm cancels, leaving -3Q/t in the dt/t measure.
    """
    if np.iscomplexobj(x) or np.iscomplexobj(y) or np.iscomplexobj(P):
        raise ValueError('principal real momenta required')
    P=np.asarray(P,dtype=float)
    u,w,e,base=_table(float(c),float(step))
    a=-2*np.sin(x*u)**2
    b=-2*np.sin(y*u)**2
    quad=-4*(1+e)*w
    offset=base+np.dot(w,8*(a*b-e*(a+b)))+np.dot(quad,a*a+b*b)
    linear=8*w*(a+b+a*b-e)
    # Bound temporary matrix size also near c=1 where the t integral is long.
    chunk=max(1,400000//len(u))
    p=P.ravel()
    result=np.empty_like(p)
    for i in range(0,len(p),chunk):
        d=p[i:i+chunk,None]*u
        np.sin(d,out=d)
        d*=d
        d*=-2
        result[i:i+chunk]=offset+d@linear+(d*d)@quad
    return result.reshape(P.shape)[()]

def tail_rule(c,x,y,lo,hi,panels,order=12,step=0.3):
    """Return P and quadrature weights for rho0(P) C0(x,y,P) dP.

    x and y are momenta. The weights include both density and OPE factors.
    Multiply by unscaled chiral blocks or quantum-group channels directly.
    For 1.002 <= c <= 1.2 and order 12 start with panel width <= Q/1.6.
    Always refine the mesh and increase hi independently of the tail onset.
    """
    P,w=nodes(lo,hi,panels,order)
    return P,np.exp(np.log(w)+np.log(rho0(c,P))+log_c0(c,x,y,P,step))

# For many repeated evaluations at fixed c, tabulate a frequency transform.
# The many Barnes panels are equally spaced at each fixed Gauss abscissa.
# A phase-corrected FFT thus evaluates the Gauss rule at all frequencies on
# a uniform mesh. It does NOT discretize spectral labels of the model.
_UMAX=32.
_HALF=12
_K=np.arange(1-_HALF,_HALF+1)
_BW=np.array([(-1.)**i*comb(len(_K)-1,i) for i in range(len(_K))])

@lru_cache(maxsize=12)
def _fourier(c,step):
    u,w,e,base=_table(c,step)
    t0=2*u[:16]
    dt=2*(u[16]-u[0])
    # The first panel(s) need small-argument cancellation, evaluated directly.
    skip=int(np.ceil(.3/dt))
    stop=16*skip
    n=next_fast_len(3*(len(u)//16))
    du=2*pi/(n*dt)
    k=np.arange(int(np.ceil(_UMAX/du))+_HALF+1)
    freq=k*du
    # One complex FFT stores two real quadrature sequences.
    D=np.zeros((len(k),2))
    seq=w.reshape(-1,16).T
    expo=(1+e).reshape(-1,16).T
    for j in range(16):
        z=seq[j]*(1+1j*expo[j])
        z[:skip]=0
        f=fft(z,n)
        ph=np.exp(-1j*freq*t0[j])
        minus=ph*f[k%n]
        plus=ph.conj()*f[(-k)%n]
        D[:,0]+=.5*(minus.real+plus.real)
        D[:,1]+=.5*(minus.imag+plus.imag)
    D-=D[0:1].copy()
    return u[:stop].copy(),w[:stop].copy(),e[:stop].copy(),base,D,du

def _lookup(D,du,frequency,col):
    # Local barycentric interpolation. Real cosine transforms are even.
    q=abs(frequency)/du
    j=q.astype(np.int64)
    frac=(q-j)[:,None]-_K
    weights=_BW/np.where(frac==0,1e-40,frac)
    return (weights*D[abs(j[:,None]+_K),col]).sum(axis=1)/weights.sum(axis=1)

def log_c0(c,x,y,P,step=0.3):
    """Fast version of log_c0_direct. The first call at each c builds a table."""
    if np.iscomplexobj(x) or np.iscomplexobj(y) or np.iscomplexobj(P):
        raise ValueError('principal real momenta required')
    P=np.asarray(P,dtype=float)
    p=P.ravel()
    if 2*max(abs(x),abs(y),np.max(abs(p),initial=0))>_UMAX or (
            abs(x)+abs(y)+np.max(abs(p),initial=0)>_UMAX):
        return log_c0_direct(c,x,y,P,step)
    u,w,e,base,D,du=_fourier(float(c),float(step))
    a=-2*np.sin(x*u)**2
    b=-2*np.sin(y*u)**2
    quad=-4*(1+e)*w
    offset=base+np.dot(w,8*(a*b-e*(a+b)))+np.dot(quad,a*a+b*b)
    linear=8*w*(a+b+a*b-e)
    d=-2*np.sin(p[:,None]*u)**2
    near=offset+d@linear+(d*d)@quad
    # 8 cos(xt) cos(yt) cos(Pt) = 2 sum_{±,±} cos((P ± x ± y)t).
    f0=np.array([p+x+y,p+x-y,p-x+y,p-x-y]).ravel()
    f1=2*np.r_[p,x,y]
    L=_lookup(D,du,f1,1)
    far=2*(_lookup(D,du,f0,0).reshape(4,len(p)).sum(axis=0)-L[:-2]-L[-2]-L[-1])
    return (near+far).reshape(P.shape)[()]

def log_c0_fast(c,x,y,P,step=0.3):
    """Broadcast all three real principal momenta with one scalar charge c.

    Uses log_c0 for the common scalar x,y case, otherwise uses batched
    interpolation. No contour residues or complementary labels included.
    """
    if np.ndim(x)==0 and np.ndim(y)==0:
        return log_c0(c,x,y,P,step)
    if np.iscomplexobj(x) or np.iscomplexobj(y) or np.iscomplexobj(P):
        raise ValueError('principal real momenta required')
    X,Y,H=np.broadcast_arrays(*[np.asarray(r,dtype=float) for r in (x,y,P)])
    u,w,e,base,D,du=_fourier(float(c),float(step))
    result=np.empty(X.size)
    ii=0
    for A,B,H0 in np.nditer([X,Y,H],flags=['external_loop','buffered','zerosize_ok'],
                              order='C',buffersize=1024):
        n=A.size
        valid=np.maximum(abs(A),np.maximum(abs(B),abs(H0)))<=_UMAX/2
        valid&=(abs(A)+abs(B)+abs(H0)<=_UMAX)
        out=result[ii:ii+n]
        for j in np.flatnonzero(~valid):
            out[j]=log_c0_direct(c,A[j],B[j],H0[j],step)
        ii+=n
        x,y,p=A[valid],B[valid],H0[valid]
        m=len(p)
        if not m:continue
        a,b,d=(-2*np.sin(t[:,None]*u)**2 for t in (x,y,p))
        near=base+((8*(a*b+d*(a+b+a*b)-e*(a+b+d)) -
                          4*(1+e)*(a*a+b*b+d*d))@w)
        f0=np.array([p+x+y,p+x-y,p-x+y,p-x-y]).ravel()
        f1=2*np.array([p,x,y]).ravel()
        far=2*(_lookup(D,du,f0,0).reshape(4,m).sum(axis=0) -
               _lookup(D,du,f1,1).reshape(3,m).sum(axis=0))
        out[valid]=near+far
    return result.reshape(X.shape)
