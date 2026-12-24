"""Multiprecision meromorphic coefficients for chiral blocks.
Use gmpy2 for the ill-conditioned elliptic recursion. Return floats only at the
final h-dependent combination, before the Laguerre or q-series evaluation.
"""
import gmpy2 as gm
import numpy as np
from blocks import Recursion
from functools import lru_cache
import time
R=gm.mpfr
I=gm.mpc(0,1)
def real(c):
    if isinstance(c,str) and '/' in c:
        a,b=c.split('/');return R(a)/R(b)
    return R(c)
@lru_cache(maxsize=12)
def basis(c,N,even,bits):
    d=(real(c)-1)/24; b=gm.mpc(gm.sqrt(d),gm.sqrt(1-d))
    lam=lambda i,j:(i*b+j*b.conjugate())/2
    mn=[(n//k,k) for n in range(1,N+1) if not even or n%2==0 for k in range(1,int(np.sqrt(n))+1) if n%k==0]
    level=[i*j for i,j in mn]
    mirror=[i!=j for i,j in mn]
    poles=[d-lam(m,n)**2 if m*n!=1 else gm.mpc(0) for m,n in mn]
    pref=[];ll=[]
    q=16*gm.exp(-gm.const_pi())
    for m,n in mn:
        A=gm.mpc(.5)*q**(m*n);L=[]
        for i in range(-m+1,m+1):
            for j in range(-n+1,n+1):
                if (i,j) not in [(0,0),(m,n)]:A/=2*lam(i,j)
                if (i+m)%2 and (j+n)%2 and (i>0 or i==0 and j>0): L.append(lam(i,j)**2)
        ll.append(L);pref.append(A)
    W=[p+k for p,k in zip(poles,level)]
    C=[[(1/(w-p),1/(w-p.conjugate()) if y else None) for p,y,l in zip(poles,mirror,level) if l+k<=N] for w,k in zip(W,level)]
    return d,level,mirror,poles,pref,ll,C
def setup(c,ext,N,bits):
    a,b,e,f=map(real,ext)
    even=(a==b or e==f)
    d,level,mirror,poles,pref,ll,C=basis(c,N,even,bits)
    def P(u,v,L):
        X=(u-v)**2;Y=2*(u+v-2*d)
        z=1
        for ell in L:z*=X+ell*(ell+Y)
        return z
    A=[p*P(a,b,L)*P(e,f,L)*((b-a)*(e-f) if k%2 else 1) for p,k,L in zip(pref,level,ll)]
    B=[[] for i in range(N+1)]
    for j in range(1+even,N+1,1+even):
        t=B[j]
        for k,r,w in zip(level,A,C):
            if k>j:break
            if k==j:t.append(r);continue
            val=0
            for (p,q),u in zip(w,B[j-k]):
                val+=p*u
                if q is not None:val+=q*u.conjugate()
            t.append(r*val)
    return B,poles,mirror
def coeff(B,poles,mirror,h,grad=False):
    x=real(h)
    m=[(1+y)/(x-p) if x!=p else gm.mpc(0) for p,y in zip(poles,mirror)]
    def dot(u,v):
        return sum((a.real*b.real-a.imag*b.imag for a,b in zip(u,v)),R(0))
    a=[R(1)]+[dot(m,b) for b in B[1:]]
    if not grad:return a
    mp=[-f/(x-p) if x!=p else gm.mpc(0) for f,p in zip(m,poles)]
    return a,[R(0)]+[dot(mp,b) for b in B[1:]]
class Accurate(Recursion):
    def __init__(self,c,ext,N=58,bits=240):
        self.c=c;self.ext=ext;self.N=N;self.bits=bits
        with gm.context(precision=bits):
            self.obj=setup(c,ext,N,bits)
            self.d=float((real(c)-1)/24)
            self.A=float(2*sum(map(real,ext))-6*self.d)
    def coeff(self,h,grad=False):
        with gm.context(precision=self.bits):
            a=np.array([coeff(*self.obj,v,grad) for v in np.atleast_1d(h)],float)
        return (a[:,0],a[:,1]) if grad else a
