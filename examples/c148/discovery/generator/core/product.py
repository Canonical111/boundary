"""Section 7 Clebsch-Gordan integral on Gaussian inputs, original coordinate model.
The two inputs and output use principal real labels. The vacuum is separate.
"""
import numpy as np
from numpy import pi
from scipy.linalg import matmul_toeplitz
from packets import params,sb,normalization,trilinear

def product(r,s,t,x,z=(0.,0.),a=(1.,1.),c=8/7,dx=.009,radius=4.,
            shift=.175,step=.4,batch=64):
    """Samples of T^t_{r,s}(f,g)(x), f,g Gaussian packets as in packets.py.
    x is a 1D real grid. Choose radius for both tails including center shifts.
    """
    if any(complex(v).imag for v in (r,s,t)) or not 0<shift<.25:
        raise ValueError('requires real nu and 0<epsilon<Q/4')
    _,Q=params(c)
    eps=Q*shift
    n=int(np.ceil(radius/dx))
    y=np.arange(-n,n+1)*dx
    x=np.asarray(x,float)
    u=dx*np.arange(-2*n,2*n+1)-2j*eps
    S=lambda w:sb(w,c)
    K=S(u-(r+s+2*t)/2+.5j*Q)/S(u+(r+s)/2)
    pref=normalization((t,r,s),c,step)*S(r-s-t)/S(r-s+t)
    f=np.exp(-pi*a[0]*(y-1j*eps-z[0])**2)
    g=np.exp(-pi*a[1]*(y+1j*eps-z[1])**2)
    out=np.empty(len(x),complex)
    # All kernel factors depend on differences. For a common mesh use lookups.
    j=np.rint((x-x[0])/dx).astype(int)
    if np.max(abs(x-x[0]-dx*j))>2e-10 or max(abs(j))>250000:
        raise ValueError('x must be a regular mesh with spacing a multiple of dx')
    H=x[0]+np.arange(min(j)-n,max(j)+n+1)*dx
    d=H+1j*eps
    B=S(d-(r-2*s-t)/2)/S(d+(r-t)/2-.5j*Q)
    d=H-1j*eps
    C=S(d-(s-t)/2+.5j*Q)/S(d-(2*r-s+t)/2)
    for k in range(0,len(x),batch):
        sl=slice(k,k+batch)
        ind=j[sl][None,:]-min(j)+np.arange(2*n,-1,-1)[:,None]
        tmp=matmul_toeplitz((K[2*n:],K[2*n::-1]),C[ind]*g[:,None])
        out[sl]=pref*dx**2*np.sum(f[:,None]*B[ind]*tmp.reshape(ind.shape),axis=0)
    return out

def pair_output(t,x,y,z0=0.,a0=1.,c=8/7,pmax=10.):
    """Contraction D_{t,t}(f0,y) with a Gaussian on the first input."""
    _,Q=params(c)
    step=x[1]-x[0]
    p=np.fft.fftfreq(len(x),step)
    sel=np.abs(p)<pmax
    p=p[sel]
    minus=np.fft.ifft(y)[sel]*np.exp(2j*pi*p*x[0])
    return np.sum(np.exp(pi*Q*p-pi*p*p/a0-2j*pi*p*z0)*sb(p+t,c)/sb(p-t,c)*minus)/np.sqrt(a0)

if __name__=='__main__':
    for c in [8/7,1.1]:
        t,r,s=(.57,.96,1.78)
        z=(-.2,.25,.56)
        a=(1.,1.5,.9)
        v=trilinear((t,r,s),z,a,c)
        for dx,shift in [(.012,.175),(.006,.168)]:
            x=dx*6*np.arange(-round(36/(6*dx)),round(36/(6*dx))+1)
            y=product(r,s,t,x,z[1:],a[1:],c,dx=dx,shift=shift)
            w=pair_output(t,x,y,z[0],a[0],c)
            print('c',c,'dx',dx,'paired product',w,'relative difference to 3-point',abs(w/v-1),flush=True)
