"""Verify the discarded C148 spin-six exchange using interval arithmetic."""
import json
import math
import time
from fractions import Fraction as Q
from pathlib import Path

from interval_tools import D, I, S, exponential, isqrt, pi, powers, reciprocal


def logsmall(k):
    # log(k) = 2 atanh((k-1)/(k+1)), with a geometric bound on the positive tail
    u=Q(k-1,k+1)
    assert 0<u<1
    n=175
    q=2*sum(u**(2*j+1)/(2*j+1) for j in range(n))
    return I(q,q+2*u**(2*n+1)/((2*n+1)*(1-u*u)))
class Z:
    __slots__=('a','b')
    def __init__(self,a,b=0):
        self.a=a if isinstance(a,I) else I(a)
        self.b=b if isinstance(b,I) else I(b)
    def __add__(x,y):
        if isinstance(y,Z):return Z(x.a+y.a,x.b+y.b)
        return Z(x.a+y,x.b)
    __radd__=__add__
    def __neg__(x):return Z(-x.a,-x.b)
    def __sub__(x,y):return x+(-y)
    def __mul__(x,y):
        if isinstance(y,Z):return Z(x.a*y.a-x.b*y.b,x.a*y.b+x.b*y.a)
        return Z(x.a*y,x.b*y)
    __rmul__=__mul__
    def conj(x):return Z(x.a,-x.b)
    def inv(x):return x.conj()*reciprocal(x.a*x.a+x.b*x.b)
def poles(N,c,a,b):
    # Complex mirrors (m,n) and (n,m) are paired.
    d=(c-1)*Q(1,24)
    f=isqrt(d)*Q(1,2);g=isqrt(1-d)*Q(1,2)
    def lam(i,j):return Z(f*(i+j),g*(i-j))
    out=[]
    for k in range(1,N+1):
        for n in range(1,math.isqrt(k)+1):
            if k%n or ((k%2) and a.l==a.h==b.l==b.h):continue
            m=k//n
            z=lam(m,n);h=Z(d)-z*z if k>1 else Z(0)
            if n==m:h=Z(h.a)
            R=Z(16**k//2)
            for i in range(1-m,m+1):
                for j in range(1-n,n+1):
                    w=lam(i,j)
                    if (i,j) not in ((0,0),(m,n)):R=R*(w*2).inv()
                    if (i+m)%2 and (j+n)%2 and (i>0 or (i==0 and j>0)):
                        t=w*w
                        q=t*(t+(a+b-2*d)*2)+(a-b)*(a-b)
                        R=R*q*q
            if k%2:R=R*((b-a)*(b-a))
            if m==n:R=Z(R.a)
            out.append((k,m!=n,h,R))
    return out
class Blocks:
    def __init__(self,N,c,a,b):
        self.P=poles(N,c,a,b);P=self.P;self.N=N
        self.end=[sum(k<=j for k,m,h,r in P) for j in range(N+1)]
        E=self.end;R=[[Z(0)]*l for l in E]
        for i,(k,m,h,r) in enumerate(P):
            R[k][i]=r
        # Coefficients at the poles. The recursive differences never
        # divide by the physical exchange h=0.
        V=[ [((h+k-y).inv(),(h+k-y.conj()).inv() if g else None) for t,g,y,w in P[:E[N-k]]] for k,m,h,r in P]
        for j in range(1,N+1):
            for i in range(E[j-1]):
                k,m,h,r=P[i]
                z=Z(0)
                for q,v in enumerate(R[j-k]):
                    u,w=V[i][q]
                    z=z+u*v
                    if w:z=z+w*v.conj()
                t=r*z
                R[j][i]=t if m else Z(t.a)
        self.R=R
        s=[0]+[sum(j for j in range(1,k+1) if k%j==0) for k in range(1,N//2+1)]
        self.eta=[Q(1)]
        for k in range(1,len(s)):
            self.eta.append(sum(s[i]*self.eta[k-i] for i in range(1,k+1))/(2*k))
    def __call__(self,h):
        assert h.l>0
        den=[(Z(h)-x).inv()*(2 if m else 1) for k,m,x,r in self.P]
        T=[I(1)]
        for j in range(1,self.N+1):
            u=I(0)
            for z,q in zip(self.R[j],den):
                u+=z.a*q.a-z.b*q.b
            T.append(u)
        H=[]
        for j in range(self.N+1):
            H.append(sum((T[j-2*k]*self.eta[k] for k in range(j//2+1)),I(0)))
        return H
def scale(c,w,k):
    # t=1/k, power t^(-2 w + c/2)
    return exponential((c*Q(1,2)-w*2)*logsmall(k)-pi*c*Q(k*k-1,12*k))
def diagonal_bound(c,w,known,lambda0,k):
    # Uniform bound on exp(pi*Lambda*T) times the omitted diagonal at T>=1/k.
    a=scale(c,w*4,k)
    t=Q(1,k)
    ratio=a*exponential(pi*lambda0*(k-t))
    assert ratio.h<S,('self ratio',ratio)
    bracket=(a*known(I(k))-known(I(t)))*reciprocal(I(1)-ratio)
    assert bracket.h>=0,('negative diagonal',bracket)
    return bracket*exponential(-pi*lambda0*t)
def estimate(obj,verbose=True):
    if not __debug__:raise RuntimeError('Assertions required')
    if S<10**int(obj.get('places',62)):raise ValueError('Set QBS_INTERVAL_PLACES to '+str(obj['places'])+' or higher')
    N=int(obj['level']);k=D(obj['inverse']);l1,l2=map(D,obj.get('self_inverse',[2,3]))
    assert 2<=k<=20 and 2<=l1<=12 and 2<=l2<=12 and 1<=N<=80
    start=time.time()
    # All coefficients are X, including 4^D and the square root
    # of the spin multiplicity. Intervals for diagonal products are
    # propagated jointly with all crossing inequalities.
    ctol=D(obj.get('ctol','0'));assert ctol>=0
    c=I(D(obj['c'])-ctol,D(obj['c'])+ctol);assert c.l>S and c.h<25*S
    htol=D(obj.get('deltatol','0'));vtol=D(obj.get('xtol','0'))
    dtol=D(obj.get('diagonal_tolerance',vtol))
    assert htol>=0 and 0<=vtol<1 and 0<=dtol<1
    def box(d,t):return I(D(d)-t,D(d)+t)
    a=box(obj['Di'],htol);b=box(obj['Dj'],htol)
    A=[];B=[];D0=[];state=[];selfD=[];entries=obj['levels']
    seen=set()
    for row in entries:
        no=int(row['p']);assert no not in seen;seen.add(no)
        d=D(row['D']);spin=int(row['J']);assert spin>=0
        if no==0:
            assert d==spin==0 and list(map(D,row['X']))==[1,1,0]
            A.append(I(1));B.append(I(1));D0.append(I(0))
            continue
        di=box(d,htol);assert di.l>spin*S and (di.h<2*S or di.l>=2*S)
        x,y,z=map(D,row['X'])
        if spin%2:assert x==y==0
        if di.h<2*S and spin==0:
            D0.append(di);selfD.append(d)
            A.append(box(x,abs(x)*dtol));B.append(box(y,abs(y)*dtol))
        if z and (not obj.get('subset') or no in obj['subset']):
            state.append((no,di,spin,box(z,abs(z)*vtol)))
    assert 0 in seen and len(D0)==14 and len(set(selfD))==13 and D(obj['Di']) in selfD and D(obj['Dj']) in selfD
    same=obj.get("identical",False)
    if same:
        assert D(obj["Di"])==D(obj["Dj"]) and l1==l2
        assert all(x.l==y.l and x.h==y.h for x,y in zip(A,B))
    else:assert a.h<b.l
    def known(v,u,t):
        return sum((x*y*exponential(pi*t*d) for x,y,d in zip(v,u,D0)),I(0))
    gap=D(obj.get('gap','2'))
    assert 0<gap<=2
    r=diagonal_bound(c,a,lambda t:known(A,A,t),I(gap),l1)
    s=diagonal_bound(c,b,lambda t:known(B,B,t),I(gap),l2)
    assert r.l>0 and s.l>0
    q=exponential(pi*Q(1,k))
    factor=scale(c,(a+b)*2,k)
    uv=known(A,B,I(k))
    err=exponential(pi*(gap*k))*isqrt(r*s)
    upper=factor*(uv+err)
    if verbose:print('known crossed',uv,'omitted budget',err,'upper',upper,flush=True)
    YY=powers(q,N)
    block=Blocks(N,c,a*Q(1,2),b*Q(1,2))
    lower=I(0);contributions={}
    for no,delta,spin,z in state:
        u=block((delta+spin)*Q(1,2))
        v=block((delta-spin)*Q(1,2)) if spin else u
        # Each retained total level is a diagonal contribution of one
        # Virasoro family. There is no assumption on omitted families.
        total=I(0)
        if obj.get('rectangular',False):
            # The left and right descendant dilations commute. Project
            # onto levels 0..N independently in both chiral modules.
            L=sum((q1*t for q1,t in zip(u,YY)),I(0))
            R=sum((q1*t for q1,t in zip(v,YY)),I(0))
            h=L*R;assert h.h>=0
            total=I(max(0,h.l),h.h,True)
        else:
            for level in range(N+1):
                t=sum((u[i]*v[level-i] for i in range(level+1)),I(0))
                assert t.h>=0,('negative level',no,level,t)
                total+=I(max(0,t.l),t.h,True)*YY[level]
        w=z*z*exponential(pi*delta*Q(1,k))*total
        contributions[no]=w
        lower+=w
    if verbose:print('direct partial sum',lower,'difference',lower-upper,'ratio',lower*reciprocal(upper),'seconds %.2f'%(time.time()-start),flush=True)
    return lower,upper,contributions
def verify(obj,**kw):
    d,b,parts=estimate(obj,**kw)
    assert d.l>b.h
    return d,b,parts

if __name__ == "__main__":
    path = Path(__file__).with_name("spin_six.json")
    witness = json.loads(path.read_text(encoding="utf-8"), parse_float=str)
    lower, upper, contributions = verify(witness)
    slot, = contributions
    exchange = next(row for row in witness["levels"] if row["p"] == slot)
    scale = exponential(I(D(exchange["D"])) * logsmall(4))
    spin_normalization = reciprocal(isqrt(I(2)))
    fitted = abs(D(exchange["X"][2])) * scale * spin_normalization
    floor = fitted * (1 - D(witness["xtol"]))
    limit = floor * reciprocal(isqrt(lower * reciprocal(upper)))
    assert limit.h < D("0.01869") * S
    print("Fitted magnitude per spin component", fitted)
    print("Verified upper bound per spin component < 0.01869")
    print("Verified contradiction")
