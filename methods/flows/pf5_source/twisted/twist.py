"""Two twists and one or two invariant insertions in the diagonal PF5/C theory.
Indices A,I,J,D refer to T_A(0), Phi_I(w), Phi_J(1), T_D(infinity).
All indices start at zero. Magnetic and spin labels are doubled.
"""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
import sys
from pathlib import Path
from functools import lru_cache as cache
from itertools import product
from math import sqrt
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'cubic'))
import blocks as W
pf=W.pf
fields=[(1,-1),(2,2),(2,0),(3,-1),(4,2),(5,-3),(4,0)]
twists=[(2,0),(4,0),(0,0),(2,1),(4,1)]
td=lambda a:(a*a-5*a+7)/14
T=np.array([td(a)+s for a,s in twists])
E=pf.dims
assert np.allclose([b*(b+2)/14-m*m/10 for b,m in fields],E)
assert np.allclose(T,np.array([1,3,7,15,17])/14)
def charged(m):return sqrt(2.) if m else 1.
def alpha(a):return sqrt((5-a)/5)
def beta(a):return sqrt(a/5)

@cache(None)
def rotation(b,m):
    """Original Cartan J^3 = K^x, in coordinates with C a pi rotation about K^3."""
    j=np.arange(1,b+1)
    mat=np.diag(np.sqrt(j*(b+1-j)),1)
    val,v=np.linalg.eigh(mat+mat.T)
    col=(b+m)//2
    assert abs(val[col]-m)<1e-12
    return v[:,col]

def three(A,I,D,flip=False,alt=None):
    a,S=twists[A];d,R=twists[D]
    b,m=fields[I] if alt is None else alt
    if flip:a=5-a
    if (a+b+d)%2:d=5-d
    if not abs(a-b)<=d<=min(a+b,10-a-b):return 0.
    proj=np.zeros((2,2))
    for s,r in product(range(S+1),range(R+1)):
        p=d-2*r-a+2*s
        if abs(p)<=b:
            proj[s,r]=rotation(b,m)[(b+p)//2]*W.cg(a,b,d)[a-s,(p+b)//2]
    U=m/sqrt(5);V=-U
    v=proj[S,R]
    if S:v-=beta(a)*V*proj[0,R]
    if R:v-=beta(d)*U*proj[S,0]
    if S and R:v+=beta(a)*beta(d)*(U*V-1)*proj[0,0]
    v/=alpha(a)**S*alpha(d)**R
    return charged(m)*4**(m*m/10)*W.reduced(a,b,d)*v*v

C=np.array([[[three(A,I,D) for I in range(7)] for A in range(5)] for D in range(5)])
assert np.max(abs(C-C.swapaxes(0,1)))<1.e-13
C[abs(C)<1e-14]=0

def mul(x,y):
    return np.convolve(x,y)[:len(x)]
def power(x,p):
    """Power of a unit series times a positive constant, using x y'=p y x'."""
    y=np.zeros_like(x);y[0]=x[0]**p
    idx=np.arange(len(x))
    for n in range(1,len(x)):
        y[n]=(((p+1)*idx[1:n+1]-n)*x[1:n+1])@y[n-1::-1]/(n*x[0])
    return y
def shift(x,j):
    assert j>=0
    return np.pad(x,(j,0))[:len(x)]

@cache(None)
def factor(cross,N,m,n,P,b,l):
    """Chiral prefactor for p=P. l counts an extra power of sqrt(w).
    cross=False: q=sqrt(u), w=z, s=sqrt(w). Extract w^(-b/4) first.
    cross=True: u, w=1-z. Extract z^(-mn/10) from the U(1) quotient.
    """
    one=np.zeros(N+1);one[0]=1.
    if not cross:
        t=one.copy();t[2]=1.
        s=shift(sqrt(2)*power(t,-.5),1)
        v=power(one+s,m*n/10)
        v=mul(v,power(one-s,-m*n/10))
        j=(b-P)//2+l
        f=shift(2**(j/2)*power(t,-j/2),j)
    else:
        t=one.copy();t[1:]=2*(-1.)**np.arange(1,N+1)
        s=power(t,.5)
        v=power(one+s,m*n/5)
        f=power(t,-P/4+m*m/20+l/2)
    return 4**((m*m+n*n)/20)*mul(f,v)

@cache(None)
def strip(a,S,d,R,m,n):
    """(ket,bra,extra s power,coefficient) after chiral boson subtraction.
    In the direct channel shift the ket excitation's s^(-1) into a common factor.
    """
    co=[(S,R,0,1.)]
    if S:
        co.extend([(0,R,-1,beta(a)*m/sqrt(5)),(0,R,0,beta(a)*n/sqrt(5))])
    if R:
        co.extend([(S,0,1,-beta(d)*m/sqrt(5)),(S,0,0,-beta(d)*n/sqrt(5))])
    if S and R:
        for i,v in [(-1,-m*n/5),(0,-(m*m+n*n)/5-1),(1,-m*n/5)]:
            co.append((0,0,i,beta(a)*beta(d)*v))
    return [(s,r,i,(-1.)**r*v/(alpha(a)**S*alpha(d)**R)) for s,r,i,v in co]

def channel(A,I,J,D,cross=False,N=60,flip=False,alts=None):
    """Expand as a sum of |z|^power |1+u|^e |f(u)|^2.
    cross=False uses (T_A,Phi_I,Phi_J,T_D) at (0,z,1,infty).
    cross=True uses (Phi_J,Phi_I,T_A,T_D) at (0,z,1,infty).
    """
    a,S=twists[A];d,R=twists[D]
    (b,m),(c,n)=alts or (fields[I],fields[J])
    if flip:a=5-a
    if (a+b+c+d)%2:d=5-d
    spins=(c,b,a,d) if cross else (a,b,c,d)
    ts=list(W.channels(spins))
    if not ts:return []
    idx,H,_,_=W.invariant(spins)
    r,F=W.kz(spins,N+6)
    maxorder=N+5 if cross else 2*N+6
    terms=[]
    # Simultaneous charge conjugation is redundant. Direct-channel even/odd
    # splitting already implements the sum over the two relative signs.
    signs=[1,-1] if cross and m*n else [1]
    weight=sqrt(charged(m)*charged(n)/len(signs))
    for sg in signs:
        mm=m*sg
        L=np.zeros((maxorder+1,len(H)))
        for p in range(-b,b+1,2):
            for s,o,l,coef in strip(a,S,d,R,mm,n):
                q=d-2*o-a+2*s-p
                if abs(q)>c:continue
                magnetic=(q,p,a-2*s,-d+2*o) if cross else (a-2*s,p,q,-d+2*o)
                coef*=rotation(b,mm)[(p+b)//2]*rotation(c,n)[(q+c)//2]
                if abs(coef)<1.e-15:continue
                poly=factor(cross,maxorder,mm,n,p,b,l if cross else l+S)
                L+=np.outer(poly,coef*H[:,idx[magnetic]])
        for it,t in enumerate(ts):
            out=np.zeros(maxorder+1)
            for k in range(len(H)):
                seq=F[:,k,it]
                if not cross:
                    seq2=np.zeros(2*len(seq));seq2[::2]=seq;seq=seq2
                out+=mul(L[:,k],seq)
            if cross:
                # The charge can wrap across the affine alcove. At grade L
                # take the ground conformal weight of (t,mm+n) modulo PF ID.
                h=mm+n
                candidates=[(v,w) for v in (t,5-t) for w in range(-v,v+1,2)
                            if (w-h-(0 if v==t else 5))%10==0]
                dim=min(v*(v+2)/14-w*w/10 for v,w in candidates)
                L0=round((dim-t*(t+2)/14+h*h/10)/2)
                assert 0<=L0<=5
                cut=[(L0,1,dim)]
            else:
                L0=(a+b-t)//2
                cut=[(L0+j,2,td(t)+j) for j in (0,1)]
            assert np.max(abs(out[:L0]),initial=0)<2.e-11,(A,I,J,D,cross,t,L0,out[:L0])
            for start,stride,dim in cut:
                sigma=start/stride
                f=out[start::stride][:N+1]*weight*2**(-sigma)
                assert len(f)==N+1
                power0=2*r[it]+2*sigma+(-mm*n/5 if cross else -b/2+mm*mm/10-S)
                assert abs(power0+E[I]+(E[J] if cross else T[A])-dim)<1e-11
                if np.max(abs(f))<2.e-13:continue
                terms.append((round(dim*70)/70,2*(r[it]+sigma),f))
    return terms

def value(A,I,J,D,z,cross=False,N=60,**kwargs):
    z=np.asarray(z,dtype=complex);u=z/(2-z)
    ans=np.zeros_like(z.real)
    for dim,e,f in channel(A,I,J,D,cross,N,**kwargs):
        ans+=abs(z)**(dim-E[I]-(E[J] if cross else T[A]))*abs(1+u)**e*abs(np.polynomial.polynomial.polyval(u,f))**2
    return ans

def check_ope(A,I,J,D,cross,terms):
    expected=pf.even[I,J,:]*C[D,A,:] if cross else C[A,:,I]*C[D,:,J]
    target={round(d*70):v for d,v in zip(E if cross else T,expected)}
    target[0]=float(cross and I==J and A==D)
    for d,e,f in terms:
        if d<2-1.e-10:
            key=round(d*70);target[key]=target.get(key,0.)-f[0]**2
    return max(abs(v) for v in target.values())

def test():
    z=np.array([.31+.23j,.43+.54j,.5+.8660254037844386j])
    err=np.zeros(5)
    for A,I,D in product(range(5),range(7),range(5)):
        for b,m,e in W.lifts(I):
            if not e:
                for flip in (False,True):
                    assert abs(three(A,I,D,flip,(b,m))-C[D,A,I])<1.e-12
    print('3pt twist1 x twist1',C[0,0],flush=True)
    for A,I,J,D in product(range(5),range(7),range(7),range(5)):
        q=(A,I,J,D)
        e1=check_ope(*q,False,channel(*q))
        e2=check_ope(*q,True,channel(*q,True))
        v=value(*q,z)
        def errnorm(x):return np.max(abs(v-x)/np.maximum(abs(v),1.))
        e3=errnorm(value(*q,1-z,True))
        e4=errnorm(value(*q,z,flip=True))
        e5=errnorm(value(D,J,I,A,z)*abs(z)**(T[D]+E[J]-T[A]-E[I]))
        loc=np.array([e1,e2,e3,e4,e5])
        if max(loc)>1.e-7: raise AssertionError((q,loc,v,value(*q,1-z,True)))
        err=np.maximum(err,loc)
    print('max errors direct and crossed OPE, crossing, alternate twist lift, inversion',err)
    factor.cache_clear()
if __name__=='__main__':test()
