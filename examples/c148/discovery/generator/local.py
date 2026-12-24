"""Conditional calibration restricted to meromorphic local currents.
All rational four-point functions of AABB invariant under the pair swaps
take the form z^(-2B) P(z^2/(1-z)), degree<=A+B. For self products use
the invariant subspace spanned by u^j(1+u)^(2A-3j). Infer primary content
by triangular q-series subtraction. This branch is separate from the
free-spectrum fit and supplies no labels to the small-c search.
"""
from base import *
import accurate
import gmpy2 as gm
from math import comb
from scipy.optimize import linprog
from functools import lru_cache
import sys
import json
R=gm.mpfr
def mul(x,y):
    return [sum((a*b for a,b in zip(x[:i+1],y[i::-1]) if a and b),R(0)) for i in range(len(x))]
def power(f,v):
    # f(0)=1, (f^v)' f = v f^v f'
    assert f[0]==1
    v=R(v);q=[R(1)]
    for i in range(1,len(f)):
        q.append(sum(((j*(1+v)-i)*f[j]*q[i-j] for j in range(1,i+1) if f[j]),R(0))/i)
    return q
@lru_cache(maxsize=24)
def qmaps(N,bits):
    # x=16q. z=x*theta2hat^4/theta3^4
    a=[R(0)]*(N+1);b=a.copy()
    for i in range(int(np.sqrt(N))+1):
        a[i*i]=R(1 if i==0 else 2)/16**(i*i)
        if i*(i+1)<=N:b[i*(i+1)]=R(1)/16**(i*(i+1))
    phi=mul(power(b,4),power(a,-4))
    return phi,[R(1)]+[-x for x in phi[:-1]],a
def triangular(c,e,N,bits,params,offset=0):
    phi,psi,th=qmaps(N,bits)
    d=(accurate.real(c)-1)/24
    # z^(C+D)*block_h = phi^d (1-z)^(d-B-C) theta^(12d-4sum) x^h H_h
    base=mul(mul(power(phi,-d),power(psi,e[1]+e[2]-d)),power(th,4*sum(e)-12*d))
    q0=16*gm.exp(-gm.const_pi())
    ev=accurate.setup(c,e,N,bits)
    H=[]
    for h in range(N+1):
        B=accurate.coeff(*ev,h+offset)
        H.append([x/(q0**i) for i,x in enumerate(B[:N+1-h])])
    u=[]
    for m,n in params:
        # z^m (1-z)^n
        resid=[R(0)]*min(m,N+1)+mul(base,mul(power(phi,m+offset),power(psi,n)))[:max(0,N+1-m)]
        for h in range(N):
            t=resid[h]
            for i,z in enumerate(H[h][1:],1):resid[h+i]-=t*z
        u.append(resid)
    return np.array(u,dtype=object).T
@lru_cache(maxsize=160)
def localmaps(c,A,B,N,bits=352):
    with gm.context(precision=bits):
        p=A+B
        S=triangular(c,(A,A,B,B),N,bits,[(2*i,-i) for i in range(p+1)])
        if A==B:
            U=np.array([[comb(2*A-3*j,i-j) if 0<=i-j<=2*A-3*j else 0 for j in range(2*A//3+1)] for i in range(p+1)],dtype=object)
            S=S@U
            return np.array(S,float)
        T=triangular(c,(A,B,B,A),N,bits,[(p-i,2*i-2*B) for i in range(p+1)])
        return np.array(S,float),np.array(T,float)
def normrows(r):
    r=np.asarray(r,float)
    if not r.size:return np.empty(0,bool),r
    norm=np.max(abs(r),axis=1)
    filt=norm>1e-42
    return filt,r[filt]/norm[filt,None]
def lp(obj,eql,pos,bounds=None):
    f=np.array(obj[1:])
    A=normrows(np.asarray(pos).reshape(-1,len(f)+1))[1]
    E=normrows(np.asarray(eql).reshape(-1,len(f)+1))[1]
    if not len(f):
        if (E.size and np.max(abs(E))>1e-12) or (A.size and np.min(A)<-1e-12):return None
        return np.array([1.])
    opt=linprog(f,-A[:,1:],A[:,0],E[:,1:],-E[:,0],bounds=(None,None) if bounds is None else bounds,method='highs',
                options=dict(dual_feasibility_tolerance=1e-10,primal_feasibility_tolerance=1e-10))
    if not opt.success:return None
    return np.r_[1.,opt.x]
def selfscan(c,A,N=42,bits=352,verbose=False):
    S=localmaps(c,A,A,N,bits)
    ss=S[::2]
    assert np.max(abs(S[1::2]))<1e-12,np.max(abs(S[1::2]))
    for g in range(A+1,0,-1):
        x=lp(ss[0],ss[1:g],ss[g:])
        if x is None:continue
        L=lp(ss[g],ss[1:g],ss[g:])
        H=lp(-ss[g],ss[1:g],ss[g:])
        if verbose:print('a',A,'sector',2*g,'p2',None if L is None else ss[g]@L,None if H is None else ss[g]@H,'coeffs',x,'w',np.round(ss[:11]@x,5),flush=True)
        return x,2*g,S
    return None
def scan(N,maxa):
    c='8/7'
    for A in range(1,maxa+1):
        t=perf_counter()
        o=selfscan(c,A,N,verbose=True)
        if o is None:print('infeasible',A)
        print('time',perf_counter()-t,flush=True)
if __name__=='__main__':scan(*map(int,sys.argv[1:]))
