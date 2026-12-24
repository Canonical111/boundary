"""Verify open/closed exclusion certificates with the Python standard library.
Run python3 check_certificate.py witness/file.json [further files...]
The score and floating searches are never used as sign evidence.
The integer polynomial and interval primitives are shared with the
annulus-orbifold analysis in the same project.
"""
from pathlib import Path
import math,sys,hashlib,json
"""Rational enclosures used by verify.py, with a fixed denominator."""
from fractions import Fraction as F
from math import factorial

# Outward-rounded intervals on an integer grid. Floats are only used in printing.
SCALE = 10**120

class Box:
    def __init__(self,x=0):
        self.lo = x*SCALE//1
        self.hi = -(-x*SCALE//1)

    @staticmethod
    def grid(lo,hi):
        assert lo<=hi
        out = Box()
        out.lo,out.hi = lo,hi
        return out

    def __add__(a,b):
        if not isinstance(b,Box): b=Box(b)
        return Box.grid(a.lo+b.lo,a.hi+b.hi)
    __radd__=__add__

    def __neg__(a):
        return Box.grid(-a.hi,-a.lo)

    def __sub__(a,b):
        return a+-b

    def __mul__(a,b):
        if not isinstance(b,Box): b=Box(b)
        v = (a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi)
        return Box.grid(min(v)//SCALE, -(-max(v)//SCALE))
    __rmul__=__mul__

    def __truediv__(a,n):
        assert isinstance(n,int) and n>0
        return Box.grid(a.lo//n,-(-a.hi//n))

    def __str__(a):
        return f"[{a.lo/SCALE:.12g}, {a.hi/SCALE:.12g}]"

def exp(t):
    x=t/128
    assert -SCALE<=x.lo<=x.hi<=SCALE
    val=Box(1)
    for k in range(96,0,-1):
        val=1+x*val/k
    # Taylor remainder <= e/97! for |x|<=1, less than one unit.
    assert 3*SCALE < factorial(97)
    val+=Box.grid(-1,1)
    for _ in range(7):
        val*=val
    return val

def atan_inv(n):
    # Alternating arctangent series, 100 terms plus a bound on remainder.
    s=sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(100))
    return Box.grid(Box(s).lo,Box(s+F(1,201*n**201)).hi)

# Machin identity for pi.
pi=16*atan_inv(5)-4*atan_inv(239)
pi2=pi*pi


def polynomials(coef):
    """Integer polynomials for the open and negative closed kernels."""
    order = len(coef)-1
    # 2^n n! L_n^(-1/2)(2z), ascending powers of z.
    L = [[1], [1, -4]]
    for n in range(2, order+1):
        L.append([(4*n-3)*a-4*b-2*(n-1)*(2*n-3)*c
                  for a,b,c in zip(L[-1]+[0],[0]+L[-1],L[-2]+[0,0])])
    common = 2**order*factorial(order)
    def poly(s):
        p = [0]*(order+1)
        for i,row in enumerate(L):
            k = coef[i]*(common // (2**i*factorial(i)))*s**(i+1)
            for j,v in enumerate(row):
                p[j] += k*v
        return p
    return poly(1),poly(-1),common*10**12

def translate(p,x):
    """Ascending coefficients of p(x+u)."""
    out = list(p)
    for k in range(len(p)-2,-1,-1):
        for j in range(k,len(p)-1):
            out[j] += out[j+1]*x
    return out

def tail(p,start):
    """Certify p(z)>0 for z>=start by subdividing the positive axis."""
    shifted = translate(p,start)
    m = start.denominator**(len(p)-1)
    init = [int(a*m) for a in shifted]
    assert all(v==a*m for a,v in zip(shifted,init))
    def prove(q,depth):
        assert q[0]>0 and q[-1]>0 and depth<240
        if min(q)>=0:
            return 1
        # The maps s/(1+s) and 1+s, s>=0, cover [0,infinity).
        # In the first piece multiply by (1+s)^degree, which is positive.
        return (prove(translate(q[::-1],1)[::-1],depth+1)
                + prove(translate(q,1),depth+1))
    return prove(init,0)

def evaluate(p,z):
    v=0
    for a in reversed(p):
        v=v*z+a
    return v

def floor(z,k=12):
    d=10**k
    return F((z.lo*d)//SCALE,d)
def ceil(z,k=12):
    return -floor(-z,k)
def interval(q,left,right):
    assert right>left
    # (1+t)^D Q(left+(right-left)t/(1+t)), t >= 0
    z=translate(q,left);D=len(z)-1
    r=[F(0)]*(D+1)
    for k,b in enumerate(z):
        u=b*(right-left)**k
        for j in range(k,D+1):r[j]+=u*math.comb(D-k,j-k)
    scale=math.lcm(*(x.denominator for x in r))
    p=[int(y*scale) for y in r]
    return tail(p,F(0))
def bigexp(t):
    if max(abs(t.lo),abs(t.hi))<=128*SCALE:return exp(t)
    v=bigexp(t/2)
    return v*v
def verify(P,eps='0',H=None,parts=1):
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    a=F(P['a']);c=F(P['c']);d=(c-1)/24;G=F(P['G']);H=F(P['H'] if H is None else H)
    rs=list(map(F,eps)) if isinstance(eps,(tuple,list)) else [F(eps)]*len(P['h'])
    assert len(rs)==len(P['h'])
    assert a>0 and c>1 and G>=0 and H>0 and min(rs)>=0
    assert min(map(F,P['h']))>max(rs)
    p,q,den=polynomials(P['coef'])
    X=pi2*(4*a.denominator)/a.numerator
    hh=floor(Box(a*(H-d)))
    bb=floor(X*(G/2-d))
    assert Box(hh).hi<=Box(a*(H-d)).lo and Box(bb).hi<=(X*(G/2-d)).lo
    n,m=tail(p,hh),tail(q,bb)
    left=F(P.get('L',0))
    assert 0<=left<=G
    if left:
        ll,rr=floor(X*(-d)),ceil(X*(left/2-d))
        assert Box(ll).hi<=(X*(-d)).lo and Box(rr).lo>=(X*(left/2-d)).hi
        m+=interval(q,ll,rr)
    def closed(u):
        z=X*(u-d)
        return bigexp(-z)*evaluate(q,z)/den
    def opened(h,s=F(0)):
        z=a*(h-d);value=bigexp(Box(-z))*evaluate(p,Box(z))/den
        if not s:return value
        diff=[j*x for j,x in enumerate(p)][1:]+[0]
        u=Box.grid(-SCALE,SCALE)*(a*s)
        # Shift using integer coefficients. Maintain a common denominator
        # as we apply synthetic multiplication by z+u, using t=den*u.
        L=z.denominator;w=[0];factor=1
        for b in reversed([x-y for x,y in zip(diff,p)]):
            w=[z.numerator*x+y for x,y in zip(w+[0],[0]+w)]
            w[0]+=b*factor;factor*=L
        v=evaluate(w,L*u)/(factor//L)
        return value+u*v*bigexp(Box(-z)-u)/den
    def checkone(h,r):
        if r<F('0.0001') or parts<=1:return opened(h,r)
        k=min(parts,math.ceil(r*2000))
        boxes=[opened(h-r+(2*j+1)*r/k,r/k) for j in range(k)]
        return Box.grid(min(t.lo for t in boxes),max(t.hi for t in boxes))
    O=opened(0)-opened(1)+sum(checkone(F(h),r) for h,r in zip(P['h'],rs))
    B=closed(0)-closed(1)
    if P.get('side'):
        sg,g0=P['side']
        assert sg in (1,-1) and float(g0)>=0
        # sqrt(2 pi/a), with integer bounds

        u=pi*(2*a.denominator)/a.numerator
        z=Box.grid(math.isqrt(u.lo*SCALE),math.isqrt(u.hi*SCALE)+1)
        O+=z*B*F(str(g0))**2;B*=sg
    assert B.lo>0 and O.lo>0,(O.lo/SCALE,B.lo/SCALE)
    return dict(pieces_open=n,pieces_closed=m,vac_min=B.lo/SCALE,required_min=O.lo/SCALE,radius=list(map(str,rs)) if len(set(rs))>1 else str(rs[0]),open_min=str(H))

def test(file):
    p=Path(file)
    z=json.loads(p.read_bytes())
    assert all(type(u) is int for u in z['coef'])
    assert len(z['coef'])==z['degree']+1
    assert isinstance(z.get('parts',1),int) and z.get('parts',1)>0
    fields=verify(z,z.get('radius','0'),parts=z.get('parts',1))
    # Verify the stated reference spectrum too, if bundled.
    root=p.resolve().parent.parent
    n=z.get('n',len(z['h']))
    assert len(z['h'])==n+int('ext' in z)
    cert=p.name
    if 'ext' in z:
        h,r=z['ext']
        assert F(h)==F(z['h'][-1]) and F(r)==F(z['radius'][-1])
    path=root/'spectra'/(z['id']+'.json')
    if not path.exists():path=root.parent/'fits'/(z['id']+'.json')
    if path.exists():
        blob=path.read_bytes()
        assert hashlib.sha256(blob).hexdigest()==z['sha256']
        s=json.loads(blob)
        assert F(z['c'])==(F(8,7) if s['c']==8/7 else F(str(s['c'])))
        hs=sorted(s['v'][:s['n']])[:n]
        assert list(map(F,map(str,hs)))==list(map(F,z['h'][:n]))
        label='reference verified'
    else:label='signs only'
    print(cert,label,'open',fields['required_min'],'vacuum',fields['vac_min'],flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    if len(sys.argv)<2:raise SystemExit('Supply at least one certificate JSON path')
    for f in sys.argv[1:]:test(f)
