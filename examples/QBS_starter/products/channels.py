"""One intermediate label, NO OPE coefficients. Smear four external labels with
unit-width Gaussians or supply widths a. All fields are principal except an
optional identity exchange m=None. Combine channels using one common C_ijk.
"""
import numpy as np
from numpy import pi
from packets import params,sb,bilinear
from product import product

def rotate(nu,z,a,c):
    """Move the last packet to the front, applying D^{-1} to it."""
    _,Q=params(c)
    return (np.roll(nu,1),np.roll(np.array(z,complex),1)-np.array([1j*Q,0,0,0]),np.roll(a,1))

def channel(nu,m,z,a=(1.,)*4,c=8/7,t_channel=False,dx=.009,
            stride=5,extent=28.,pmax=7.,**kw):
    """B_s = D(T^m_12,T^m_34). T-channel from one KMS rotation.
    For the identity assumes one species per label. In degenerate sectors
    the caller must multiply by the Kronecker deltas for the species indices.
    """
    if t_channel:
        nu,z,a=rotate(nu,z,a,c)
    if m is None:
        if nu[0]!=nu[1] or nu[2]!=nu[3]: return 0j
        return bilinear(nu[0],z[:2],a[:2],c)*bilinear(nu[2],z[2:],a[2:],c)
    d=dx*stride
    n=int(np.ceil(extent/d))
    x=d*np.arange(-n,n+1)
    p=np.fft.fftfreq(len(x),d)
    if pmax>=.5/d: raise ValueError('decrease stride or dx before increasing pmax')
    sel=abs(p)<pmax
    u,v=[product(nu[k],nu[k+1],m,x,z[k:k+2],a[k:k+2],c,dx=dx,**kw) for k in (0,2)]
    # Opposite phases from starting x cancel in uhat(p) vhat(-p).
    p=p[sel]
    _,Q=params(c)
    return d*np.sum(np.exp(pi*Q*p)*sb(p+m,c)/sb(p-m,c)*np.fft.fft(u)[sel]*np.fft.ifft(v)[sel])

if __name__=='__main__':
    nu=(.64,.87,1.52,1.18)
    z=(-.5,.1,.4,.7)
    a=(1.,.8,1.1,1.3)
    c=8/7
    labels=rotate(*rotate(nu,z,a,c),c)
    last=None
    for dx,stride in [(.012,4),(.008,6),(.006,8)]:
        def f(nu,z,a):
            return channel(nu,.93,z,a,c,dx=dx,stride=stride,extent=32.,pmax=7.)
        v=f(nu,z,a)
        w=f(*labels)
        print('dx',dx,'channel',v,'relative double-rotation error',abs(w/v-1),'relative change',None if last is None else abs(last/v-1),flush=True)
        last=v
