"""Chiral Virasoro blocks in the frame (infinity,1,z,0).
Zamolodchikov h-recursion in powers of exp(-pi*t), scaled at t=1.
Energies and derivatives are continuous. No reference spectra imported.
"""
from functools import lru_cache
import numpy as np
from scipy.special import gammaln
PI=np.pi
q0=np.exp(-PI)
Q16=16*q0
@lru_cache(maxsize=32)
def table(c,N,even=False):
    d=(c-1)/24
    b=np.sqrt(d)+1j*np.sqrt(1-d)
    lam=lambda i,j:(i*b+j*b.conjugate())/2
    mn=[(n//k,k) for n in range(1,N+1) if not even or n%2==0 for k in range(1,int(np.sqrt(n))+1) if n%k==0]
    level=np.array([i*j for i,j in mn])
    mirror=np.array([i!=j for i,j in mn])
    poles=np.array([d-lam(m,n)**2 for m,n in mn])
    poles[level==1]=0.
    pref=[];ll=[];start=[]
    for m,n in mn:
        A=.5*Q16**(m*n);start.append(len(ll));L=[]
        for i in range(-m+1,m+1):
            for j in range(-n+1,n+1):
                if (i,j) not in [(0,0),(m,n)]:A/=2*lam(i,j)
                if (i+m)%2 and (j+n)%2 and (i>0 or i==0 and j>0): L.append(lam(i,j)**2)
        # Distribute the large powers evenly over factors to avoid overflow.
        if len(L)==0:ll.append(1j)
        else:ll.extend(L)
        pref.append(A)
    W=poles+level
    C=1/(W[:,None]-poles)
    D=mirror[None,:]/(W[:,None]-poles.conj())
    ids=np.arange(len(level))
    lens=np.searchsorted(level,np.arange(N+1),side='right')
    return d,level,mirror,poles,np.array(pref),np.array(ll),np.array(start),C,D,lens
def residues(a,b,e,f,T):
    d,k,mirror,poles,pref,L,start,C,D,lens=T
    def P(u,v):
        # L=i is an unused sentinel in the (1,1) row only.
        x=(u-v)**2+L*(L+2*(u+v-2*d))
        if k[0]==1:x[0]=1
        return np.multiply.reduceat(x,start)
    return pref*P(a,b)*P(e,f)*np.where(k%2,(b-a)*(e-f),1)
class Recursion:
    def __init__(self,c,ext,N):
        self.c=c;self.ext=ext;self.N=N
        a,b,e,f=ext
        even=(a==b or e==f)
        T=table(c,N,even)
        d,k,mirror,poles,pref,L,start,C,D,lens=T
        self.d=d;self.A=2*sum(ext)-6*d
        R=residues(*ext,T)
        B=np.zeros((N+1,len(k)),dtype=complex)
        B[k,np.arange(len(k))]=R
        for j in range(1+even,N,1+even):
            t=lens[N-j];r=lens[j]
            u=B[j,:r]
            B[j+k[:t],np.arange(t)] = R[:t]*(C[:t,:r]@u+D[:t,:r]@u.conj())
        self.B=B.T
        self.poles=poles;self.mult=1+mirror
    def coeff(self,h,grad=False):
        h=np.atleast_1d(h)
        x=h[:,None]-self.poles
        # The vacuum occurs only in a diagonal-diagonal channel. In the
        # other channels its entry is zeroed later by C_{ij0}.
        x[x==0]=np.inf
        M=self.mult/x
        B=(M@self.B).real
        B[:,0]=1.
        if grad:return B,(-(M/x)@self.B).real
        return B
    def values(self,h,s,scaled=False):
        """Strip the common z and theta factors. Opposite channel uses -s."""
        h=np.atleast_1d(h);s=np.atleast_1d(s)
        y=-2*PI*s/(1-s)
        H=self.coeff(h)@np.exp(np.arange(self.N+1)[:,None]*y)
        return (1-s)**(-self.A)*H*np.exp((h[:,None]-self.d)*y)*(1 if scaled else Q16**h[:,None])
    def jets(self,h,order,grad=False,scaled=True,unit=True):
        """Rows are h. Columns are Taylor orders 0,...,order.
        scaled removes Q16**h. unit uses Laguerre normalizations.
        """
        h=np.atleast_1d(h)
        A=self.A
        x=2*PI*(h[:,None]-self.d+np.arange(self.N+1))
        if grad:B,Bp=self.coeff(h,True)
        else:B=self.coeff(h)
        # Normalized Laguerre polynomials, with internal-label derivative.
        z=np.ones_like(x)
        p=np.zeros_like(x);zp=np.zeros_like(x);pp=np.zeros_like(x)
        y=[];dy=[]
        dot=lambda a,b: np.einsum('ij,ij->i',a,b)
        for j in range(order+1):
            sc=(1 if scaled else Q16**h)
            y.append(dot(B,z)*sc)
            if grad:dy.append((dot(Bp,z)+dot(B,zp))*sc+(0 if scaled else np.log(Q16)*y[-1]))
            if j==order:break
            r=np.sqrt((A+j)*(j+1)) if unit else j+1
            q=np.sqrt((A+j-1)*j) if unit else A+j-1
            if grad:pp,zp=zp,((A+2*j-x)*zp-q*pp-2*PI*z)/r
            p,z=z,((A+2*j-x)*z-q*p)/r
        if grad:return np.array(y).T,np.array(dy).T
        return np.array(y).T
