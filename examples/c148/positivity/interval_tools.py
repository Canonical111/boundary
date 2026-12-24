"""Outward-rounded arithmetic for the spin-six pillow calculation."""
import math
import os
from fractions import Fraction as Q

def atan_inv(n,k=31):
    f=lambda i: Q((-1)**i,(2*i+1)*n**(2*i+1))
    s=sum(f(i) for i in range(k))
    return sorted((s,s+f(k)))
def down(z,m=10**22):return Q(int(z*m//1),m)
def up(z,m=10**22):return -down(-z,m)
def expminus(t,upper=False):
    # e^(-t/64) between its successive alternating partial sums.
    assert 0<=t<64
    z=-t/64;x=Q(1);s=Q(1)
    for k in range(1,21 if upper else 20):
        x*=z/k;s+=x
    r=up if upper else down
    for _ in range(6):s=r(s*s)
    return s
S=10**max(62,int(os.environ.get('QBS_INTERVAL_PLACES','62')))
class I:
    __slots__=('l','h')
    def __init__(self,l,h=None,raw=False):
        if h is None:h=l
        self.l=l if raw else (Q(l)*S).__floor__()
        self.h=h if raw else (Q(h)*S).__ceil__()
        assert type(self.l) is int and type(self.h) is int and self.l<=self.h
    def __add__(a,b):
        if not isinstance(b,I):b=I(b)
        return I(a.l+b.l,a.h+b.h,True)
    __radd__=__add__
    def __neg__(a):return I(-a.h,-a.l,True)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return b+(-a)
    def __mul__(a,b):
        if type(b) is int:return I(min(a.l*b,a.h*b),max(a.l*b,a.h*b),True)
        if not isinstance(b,I):b=I(b)
        z=(a.l*b.l,a.h*b.l,a.l*b.h,a.h*b.h)
        return I(min(z)//S,-(-max(z)//S),True)
    __rmul__=__mul__
    def __repr__(self):return f'[{self.l/S:.12g}, {self.h/S:.12g}]'
def powers(a,n):
    r=[I(1)]
    for k in range(n):r.append(r[-1]*a)
    return r
a,b=atan_inv(5,56);u,v=atan_inv(239,56)
pi=I(16*a-4*v,16*b-4*u)
def D(v):return Q(str(v))
def reciprocal(x):
    assert x.l>0
    return I(S*S//x.h,-(-S*S//x.l),True)
def isqrt(x):
    assert x.l>0
    return I(math.isqrt(S*x.l),math.isqrt(S*x.h)+1,True)
def exponential(z):
    # Return exp(-z) with scaling for uniform relative accuracy.
    def one(j):
        a,b=abs(j),1
        while a>4*b*S:b*=2
        q=Q(a,b*S)
        x=I(expminus(q),expminus(q,True))
        while b>1:x=x*x;b//=2
        return reciprocal(x) if j<0 else x
    return I(one(z.h).l,one(z.l).h,True)
