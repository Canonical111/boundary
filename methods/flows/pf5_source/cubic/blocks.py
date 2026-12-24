"""Magnetic projections of normalized diagonal SU(2)_5 four-point functions.
External order is 0, z, 1, infinity. Twice-spin and twice-magnetic labels.
Each returned tuple is a scalar block |z|^a |1-z|^b |1+u|^e |sum f_n u^n|^2
in u=z/(2-z). This is an affine block including all Virasoro exchanges.
"""
import itertools as it
import sys
from pathlib import Path
from math import sqrt
from functools import lru_cache as cache
import numpy as np
from sympy.physics.wigner import clebsch_gordan
from sympy import S

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
import pf5bulk as pf

# Real ordering in pf5bulk. Charged ordering uses the same slot for the positive
# component, then the five negative charge slots instead of imaginary parts.
plus = [0,1,3,4,5]
ix = list(range(7)) + plus
D = pf.dims[ix]
charges = np.array([pf.reps[i][1] * (1 if j<7 else -1) for j,i in enumerate(ix)])
ells = np.array([pf.reps[i][0] for i in ix])
bar = np.arange(12)
U = np.eye(12,dtype=complex)
for k,i in enumerate(plus,7):
    bar[i],bar[k] = k,i
    U[np.ix_([i,k],[i,k])] = np.array([[1,1],[-1j,1j]])/sqrt(2)
assert np.allclose(U@U.conj().T, np.eye(12))
assert np.allclose(U@U.T, np.diag([1]*7+[-1]*5))
Ccharge = np.einsum('mi,nj,pk,mnp->ijk', U.conj(),U.conj(),U.conj(),pf.C,optimize=True)
assert np.max(abs(Ccharge.imag))<1e-14 and Ccharge.real.min()>-1e-14
Ccharge = Ccharge.real

def channels(spins):
    a,b,c,d=spins
    return range(max(abs(a-b),abs(c-d)), min(a+b,c+d,10-a-b,10-c-d)+1, 2)

def ordered():
    for q in it.product(range(12),repeat=4):
        if q>tuple(bar[list(q)]): continue
        if sum(charges[list(q)])%10: continue
        if channels(ells[list(q)]): yield q

@cache(None)
def lifts(i):
    l,m=pf.reps[ix[i]]
    s=1 if i<7 else -1
    choices=[]
    for a,b in ((l,m),(5-l,m-5),(5-l,m+5),(l,m-10)):
        if abs(b)<=a: choices.append((a,s*b,0))
        elif abs(b)==a+2 and a<5: choices.append((a,s*b,1 if b*s>0 else -1))
    return choices

def select(q):
    choices=[L for L in it.product(*(lifts(i) for i in q)) if sum(x[1] for x in L)==0]
    # Prefer primary lifts. With two currents choose commuting currents on vacua.
    return sorted(choices, key=lambda L:(sum(abs(x[2]) for x in L),sum(x[0] for x in L)))

@cache(None)
def cg(a,b,t):
    T=np.zeros((a+1,b+1))
    for j in range(a+1):
        for k in range(b+1):
            m,n=2*j-a,2*k-b
            if abs(m+n)<=t:
                T[j,k]=float(clebsch_gordan(*(S(i)/2 for i in (a,b,t,m,n,m+n))))
    return T

@cache(None)
def reduced(a,b,t):
    # Unit-normalized bulk WZW constant divided by the square of a CG coefficient.
    j,k=np.unravel_index(abs(cg(a,b,t)).argmax(),(a+1,b+1))
    m,n=2*j-a,2*k-b
    return pf.su2(((a,m),(b,n),(t,-m-n)))/cg(a,b,t)[j,k]**2

@cache(None)
def invariant(spins):
    a,b,c,d=spins
    ts=np.arange(max(abs(a-b),abs(c-d)),min(a+b,c+d)+1,2)
    ms=np.array([v for v in it.product(*(range(-i,i+1,2) for i in spins)) if sum(v)==0])
    idx={tuple(m):i for i,m in enumerate(ms)}
    i,j,k,l=((ms+spins)//2).T
    # Orthonormal invariant tensors from the two paired multiplets.
    W=np.array([cg(a,b,t)[i,j]*cg(c,d,t)[k,l]*(-1.)**((t-ms[:,0]-ms[:,1])//2)/sqrt(t+1)
                for t in ts])
    assert np.max(abs(W@W.T-np.eye(len(ts))))<1e-12
    # Apply 2 J_2.J_3 / 7 in the magnetic basis.
    V=W*(ms[:,1]*ms[:,2]/14.)
    for col,(m,n,p,r) in enumerate(ms):
        if n<b and p>-c:
            row=idx[(m,n+2,p-2,r)]
            g=sqrt((b-n)*(b+n+2)*(c+p)*(c-p+2))/28
            V[:,col]+=g*W[:,row]
            V[:,row]+=g*W[:,col]
    A=(ts*(ts+2)-a*(a+2)-b*(b+2))/28
    B=V@W.T
    assert np.max(abs(B@W-V))<1e-12
    return idx,W,A,B

@cache(None)
def kz(spins,N):
    idx,W,A,B=invariant(spins)
    a,b,c,d=spins
    num=len(channels(spins))
    # F = (2u)^r sum_n f_n u^n, u=z/(2-z). Only integrable fusions start
    # new solutions, but all horizontal channels enter their recurrence.
    r=A[:num]
    f=np.zeros((N+1,len(A),num))
    for i,t in enumerate(channels(spins)):
        f[0,i,i]=sqrt((t+1)*reduced(a,b,t)*reduced(c,d,t))
    M=np.diag(A)+2*B
    for n in range(1,N+1):
        v=-M@f[n-1]
        if n>1: v+=(n-2+r)*f[n-2]
        delta=n+r-A[:,None]
        assert np.min(abs(delta))>1.e-6
        f[n]=v/delta
    return r,f

# Ward factors for current at row a acting on primary at column b.
# Format: constant, powers of u, 1-u, 1+u. Infinity has coefficient z_b.
def factor(a,b):
    if a==3: return [None,(2.,1,0,-1),(1.,0,0,0)][b]
    if b==3: return None
    if a<b:
        w,*powers=factor(b,a)
        return (-w,*powers)
    if (a,b)==(1,0): return (.5,-1,0,1)
    if (a,b)==(2,1): return (1.,0,-1,1)
    return (1.,0,0,0)

def ward(L):
    spins,mag,exc=zip(*L)
    m=np.array(mag)-2*np.array(exc)
    currents=[i for i,w in enumerate(exc) if w]
    if len(currents)>1:
        assert len(currents)==2 and len({exc[i] for i in currents})==1
        assert all(spins[i]==0 for i in currents)
    terms=[(m,1.,np.zeros(3,int))]
    for a in currents:
        w=exc[a]
        new=[]
        for mu,coef,powers in terms:
            for b in range(4):
                if a==b or w*mu[b]>=spins[b]:continue
                fac=factor(a,b)
                if fac is None:continue
                r=mu.copy()
                r[b]+=2*w
                step=sqrt((spins[b]-w*mu[b])*(spins[b]+w*mu[b]+2)/(5-spins[a]))/2
                new.append((r,coef*step*fac[0],powers+fac[1:]))
        terms=new
    assert terms,L
    base=np.min([t[2] for t in terms],axis=0)
    idx,W,_,_=invariant(spins)
    arr=np.zeros((10,W.shape[0]))
    for mu,coef,powers in terms:
        a,b,c=powers-base
        pol=np.array([coef])
        for _ in range(b):pol=np.convolve(pol,[1.,-1.])
        for _ in range(c):pol=np.convolve(pol,[1.,1.])
        arr[a:a+len(pol)]+=np.outer(pol,W[:,idx[tuple(mu)]])
    return base,arr[:max(np.flatnonzero(abs(arr).max(axis=1)>1.e-15),default=0)+1]

def project(q,L,N=76):
    spins,m,exc=zip(*L)
    assert np.max(abs(np.array([a*(a+2)/14-b*b/10+2*abs(w) for a,b,w in L])-D[list(q)]))<1e-12
    r,f=kz(spins,N)
    (a,b,c),arr=ward(L)
    out=np.zeros((N+1,len(r)))
    for k,row in enumerate(arr):
        out[k:]+=np.einsum('i,nij->nj',row,f[:N+1-k])
    # Divide by the U(1) boson factor, absorb all initial zeros into |z|^power.
    result=[]
    for j,s in enumerate(r):
        significant=np.flatnonzero(abs(out[:,j])>1.e-11)
        if not len(significant):continue
        n=significant[0]
        h=n+a
        power=2*(s+h)-m[0]*m[1]/5
        b1=2*b-m[1]*m[2]/5
        e=2*(s+h+b+c)
        coeff=out[n:,j]*2.**(-h)
        dim=power+D[q[0]]+D[q[1]]
        assert n<=6 and dim>-1e-10,(q,L,s,n,dim)
        result.append((power,b1,e,coeff))
    return result

def correlator(blocks,z):
    z=np.asarray(z)
    u=z/(2-z)
    return sum(abs(z)**a*abs(1-z)**b*abs(1+u)**e*abs(np.polynomial.polynomial.polyval(u,f))**2
               for a,b,e,f in blocks)

def leading(q,blocks):
    """Compare every relevant exchange and the unit coefficient to the UV OPE."""
    i,j,k,l=q
    expected=Ccharge[i,j]*Ccharge[k,l,bar]
    err=[]
    for dim in [0.,*pf.dims]:
        predicted=0.
        for a,b,e,f in blocks:
            if abs(a+D[i]+D[j]-dim)<1e-9:predicted+=f[0]**2
        target=float(i==bar[j] and k==bar[l]) if not dim else expected[abs(D-dim)<1e-9].sum()
        err.append(abs(predicted-target))
    for a,b,e,f in blocks:
        d=a+D[i]+D[j]
        assert d>=2 or min(abs(np.r_[0.,D]-d))<1e-8,(q,d)
    return max(err)

def test(N=76):
    from collections import Counter
    z=np.array([.35+.24j,.45+.6j,.5+.13j,.5+.8660254037844386j])
    count=Counter()
    err=np.zeros(4)
    for q in ordered():
        i,j,k,l=q
        L=select(q)
        count[sum(abs(w) for a,b,w in L[0])]+=1
        blocks=project(q,L[0],N)
        e=leading(q,blocks)
        if e>1.e-10:raise ValueError(('OPE',q,L[0],e))
        g=correlator(blocks,z)
        def compare(p,w,wt=1,alt=None):
            h=correlator(project(p,select(p)[0] if alt is None else alt,N),w)*wt
            return np.max(abs(g-h)/np.maximum(1.,abs(g)))
        c1=compare((k,j,i,l),1-z)
        c2=compare((j,i,k,l),z/(z-1),abs(1-z)**(D[l]-D[i]-D[j]-D[k]))
        alt=next((v for v in L[1:] if sum(abs(w) for a,b,w in v)<=1),None)
        c3=compare(q,z,alt=alt) if alt else 0.
        if max(c1,c2,c3)>1e-8:raise ValueError(('crossing',q,L[0],c1,c2,c3,alt))
        err=np.maximum(err,[e,c1,c2,c3])
    print("ordered charge representatives by currents",count)
    print("max errors OPE, crossing, pair swap, alternate lift",err)

if __name__=='__main__':
    test()
