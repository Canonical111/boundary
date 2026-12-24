"""Principal series generator matrices on a finite momentum grid.

Original position convention of QBS_starter/products. Inputs and outputs are
Fourier wavefunctions times sqrt(dp), with a separate unit vacuum. No cyclic
padding of packet momenta. Positions used in Fourier coefficients are padded.
"""
from base import *
from packets import sb,params,normalization
from scipy.fft import fft, next_fast_len
from numpy import pi
from collections import OrderedDict
from functools import cached_property
class Momentum:
    def __init__(self,c,box=7.0,pmax=1.6,dxq=.085,shift=1/6,step=.30,pad=1):
        self.c=c
        self.b,self.Q=params(c)
        assert 0<shift<.25
        self.eps=self.Q*shift
        self.box=box; self.dxq=dxq;self.step=min(step,2.1*self.Q)
        self.L=box/self.Q
        self.dp=1/self.L
        self.m=m=round(pmax*self.L)
        self.n=n=2*m+1
        self.ip=np.arange(-m,m+1)
        self.p=self.ip*self.dp
        self.xp=np.arange(-2*m,2*m+1)*self.dp
        self.j=m+np.subtract.outer(self.ip,self.ip)
        self.div=self.p[:,None]-self.p
        self.pad=int(pad)
        self.N=N=next_fast_len(int(np.ceil(self.L/(dxq*self.Q))))
        self.dx=self.L/N
        self.x=np.fft.fftfreq(N*self.pad,1/(self.L*self.pad))
        self.ix=np.arange(-N//2,N-N//2)
        assert max(abs(self.xp))<.5/self.dx
        self.mult=np.exp(2*pi*self.eps*(self.p[:,None]-2*self.p))
    def gauss(self,z=0.,a=1.,p=None):
        p=self.p if p is None else p
        return np.sqrt(self.dp/a)*np.exp(-pi*p*p/a-2j*pi*p*z)
    @lru_cache(maxsize=128)
    def D(self,r):
        return sb(self.p+r,self.c)/sb(self.p-r,self.c)
    def J(self,r,v):
        return self.D(r).conj().reshape((-1,)+(1,)*(v.ndim-1))*v[::-1].conj()
    def S(self,r,v):
        return np.exp(-pi*self.Q*self.p)*self.J(r,v)
    def flip(self,r,s,v):
        # J_s V J_r for V from H_r to H_s
        return self.D(s).conj()[:,None]*v[::-1,::-1].conj()*self.D(r)
    def hats(self,r,s,t):
        """Fourier transforms of B,C,K of the supplied product.py."""
        x,e=self.x,self.eps
        S=lambda y:sb(y,self.c)
        tr=lambda y:self.dx*fft(y)[::self.pad]
        v=x-2j*e
        K=tr(S(v-(r+s+2*t)/2+.5j*self.Q)/S(v+(r+s)/2))
        d=x+1j*e
        B=tr(S(d-(r-2*s-t)/2)/S(d+(r-t)/2-.5j*self.Q))
        d=x-1j*e
        C=tr(S(d-(s-t)/2+.5j*self.Q)/S(d-(2*r-s+t)/2))
        return K,B,C
    def coeff(self,r,s,t):
        # x,y are output and input momenta. Substitute u=l-y in the Fourier convolution.
        # T(x-y,y)=pref exp(2pi eps(x-2y)) int Bhat(x+u) Khat(y+u) Chat(-u) du.
        K,B,C=self.hats(r,s,t)
        A=np.zeros((self.n,self.n),complex)
        for ia in range(0,self.N,1024):
            u=self.ix[ia:ia+1024]
            g=(self.ip[:,None]+u)%self.N
            A+=(B[g]*C[-u%self.N])@K[g].T
        pref=normalization((t,r,s),self.c,self.step)*sb(r-s-t,self.c)/sb(r-s+t,self.c)
        return pref*self.dp*self.mult*A
    def field(self,T,z=0.,a=1.,v=None):
        if v is None:f=self.gauss(z,a,self.xp)
        else:
            assert len(v)==self.n
            f=np.pad(v,self.m)
        return np.sqrt(self.dp)*T*f[self.j+self.m]
    def bilinear(self,r,u,v):
        return np.dot(u*np.exp(pi*self.Q*self.p)*self.D(r),v[::-1])
    def test(self,r,s,t,z,a):
        from packets import trilinear
        g=self.gauss
        tic=perf_counter()
        T=self.coeff(r,s,t)
        L=self.field(T,z[0],a[0])
        x=L@g(z[1],a[1])
        dur=perf_counter()-tic
        c=self.c
        v=self.bilinear(t,g(z[2],a[2]),x)
        w=trilinear((t,r,s),(z[2],z[0],z[1]),(a[2],a[0],a[1]),c,dx=min(.006,.045*self.Q),step=self.step)
        adj=self.field(self.coeff(r,t,s),v=self.S(r,g(z[0],a[0])))
        right=self.flip(s,t,self.field(T,v=self.J(r,g(z[0],a[0]))))
        y=self.field(self.coeff(s,r,t),z[1],a[1])@g(z[0],a[0])
        # Only compare the part of L where f has been retained
        msk=abs(self.div)<self.p[-1]-.01
        err=np.linalg.norm((adj.T.conj()-L)[msk])/np.linalg.norm(L[msk])
        err2=np.linalg.norm(right@g(z[1],a[1])-y)/np.linalg.norm(y)
        return dict(sec=dur,n=self.n,N=self.N,box=self.box,dp=self.dp,dx=self.dx,
                    v=v,w=w,tri_err=abs(v/w-1),adj=err,right=err2)
def tests():
    z=(-.2,.25,.56)
    a=(1.,1.5,.9)
    for r,s,t in [(.57,.96,1.78),(1.41,1.88,2.41)]:
        print(r,s,t)
        for box,dxq,pad in [(4,.13,1),(6,.095,1),(8,.08,1),(7,.08,2),(11,.07,2)]:
            p=Momentum(8/7,box=box,pmax=2.3,dxq=dxq,pad=pad)
            print(p.test(r,s,t,z,a),flush=True)
if __name__=='__main__':tests()
