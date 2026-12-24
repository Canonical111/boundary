"""Section 7 of Mazac 2611.06907. Original position coordinates, not V_nu coordinates.
Example of a packet integral for real principal labels, 1<c<25 near 8/7.
f_i(x)=exp(-pi*a_i*(x-z_i)^2). No wave packet normalization is implicit.
Use the separate two-point form if one of the fields is the identity.
"""
from functools import lru_cache
import numpy as np
from numpy import pi
from scipy.signal import fftconvolve

def params(c):
    if not 1<c<25: raise ValueError('unit-circle regime required')
    d=(c-1)/24
    return np.sqrt(d)+1j*np.sqrt(1-d),2*np.sqrt(d)

def sb(z,c=8/7):
    """Double sine using a pair of converging products, within the open strip."""
    b,Q=params(c)
    z=np.asarray(z,complex)
    if np.max(abs(z.imag))>=Q/2: raise ValueError('outside open strip')
    neg=np.where(z.real>0,-z,z)
    q=np.exp(1j*pi*b*b)
    f=q*np.exp(2*pi*b*neg)
    g=q.conjugate()*np.exp(2*pi*b.conjugate()*neg)
    y=np.exp(-1j*pi*((Q*Q-2)/24+neg*neg/2))
    n=int(np.ceil(np.log(1.e-16*(1-abs(q)**2))/(2*np.log(abs(q)))))+1
    for _ in range(n):
        y *= (1+f)/(1+g)
        f *= q*q
        g *= (q*q).conjugate()
    return np.where(z.real>0,1/y,y)

@lru_cache(maxsize=12)
def rule(c,step):
    b,Q=params(c)
    nodes,wt=np.polynomial.legendre.leggauss(16)
    t=(np.arange(0,84/Q,step)[:,None]+(nodes+1)*step/2).ravel()
    weight=np.tile(wt*step/2,len(t)//len(wt))
    return t,weight/t,1/(4*abs(np.sinh(b*t/2))**2),np.exp(-t)

@lru_cache(maxsize=2048)
def loggamma(x,c=8/7,step=.4):
    """Barnes log Gamma_b(x), normalized at Q/2. Re x >= Q/2 in this application."""
    b,Q=params(c)
    if complex(x).real < .4999999*Q: raise ValueError('outside quadrature range')
    A=Q/2-x
    t,w,den,ex=rule(c,step)
    # Integrate the lone algebraic tail -A/t^2 from the last panel to infinity.
    return np.sum(w*(np.expm1(A*t)*den-A/t-.5*A*A*ex))-A/((len(t)//16)*step)

def normalization(nu,c=8/7,step=.4):
    _,Q=params(c)
    u=sum(nu)
    L=lambda x:loggamma(x,c,step)
    logn=(3*L(Q)-L(2*Q))/2+sum(L(Q+2j*v).real for v in nu)
    logn-=L(Q/2-1j*u)+sum(L(Q/2-1j*(u-2*v)) for v in nu)
    return np.exp(logn)

def trilinear(nu,z=(0.,0.,0.),a=(1.,1.,1.),c=8/7,dx=.006,radius=8.,
              shift=.35,normalized=True,step=.4):
    """Integrate the common translation exactly, then two differences by convolution.
    shift is eta/Q. Increase radius and decrease dx to check convergence.
    """
    if any(complex(v).imag for v in nu) or not .25<shift<.5:
        raise ValueError('requires real nu and Q/4<eta<Q/2')
    if min(a)<=0:raise ValueError('positive inverse widths required')
    _,Q=params(c)
    n=int(np.ceil(radius/dx))
    u=np.arange(-n,n+1)*dx-1j*Q*shift
    v=np.arange(-2*n,2*n+1)*dx-2j*Q*shift
    r,s,t=nu
    S=lambda x:sb(x,c)
    def gauss(i,j,w):
        return np.exp(-pi*a[i]*a[j]/sum(a)*(w-z[i]+z[j])**2)
    A=gauss(0,1,u)*S(u-(r+s)/2+t+.5j*Q)/S(u+(r+s)/2)
    B=gauss(1,2,u)*S(u-(s+t)/2+r+.5j*Q)/S(u+(s+t)/2)
    C=gauss(0,2,v)*S(v-(r+t)/2+1j*Q)/S(v+(r+t)/2-s+.5j*Q)
    val=dx**2*np.sum(fftconvolve(A,B)*C)/np.sqrt(sum(a))
    return val*normalization(nu,c,step) if normalized else val

def bilinear(nu,z=(0.,0.),a=(1.,1.),c=8/7,dp=.008,radius=10.):
    """D_{nu,nu}, on two Gaussian packets in original coordinates."""
    _,Q=params(c)
    n=int(np.ceil(radius/dp))
    p=dp*np.arange(-n,n+1)
    g=np.exp(pi*Q*p-2j*pi*p*(z[0]-z[1])-pi*p*p*(1/a[0]+1/a[1]))
    return dp*np.sum(g*sb(p+nu,c)/sb(p-nu,c))/np.sqrt(a[0]*a[1])

if __name__=='__main__':
    for c in (8/7,1.1):
        b,Q=params(c)
        r=(.57,.96,1.78)
        z=(-.2,.25,.56)
        a=(1.,1.5,.9)
        v=trilinear(r,z,a,c)
        w=trilinear(r,z,a,c,dx=.003,radius=10.,shift=.37,step=.2)
        kms=trilinear((r[2],*r[:2]),(z[2]-1j*Q,*z[:2]),(a[2],*a[:2]),c)
        y=.67
        sine_error=abs(sb(y,c)-np.exp(loggamma(Q/2+1j*y,c)-loggamma(Q/2-1j*y,c)))
        print('c',c,'value',v,'relative change',abs((w-v)/v),'relative KMS error',abs((kms-v)/v),'sine error',sine_error)
        err2=abs(bilinear(r[0],z[:2],a[:2],c)-bilinear(r[0],(z[1]-1j*Q,z[0]),(a[1],a[0]),c))
        print('two-point KMS',err2)
        assert max(sine_error,err2,abs((kms-v)/v),abs((w-v)/v))<2.e-8
