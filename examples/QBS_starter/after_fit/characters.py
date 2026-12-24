"""Chiral Virasoro primary multiplicities, after fitting only.
Neutral SU(2)_5/U(1) character via Weyl-Kac, its conjugation-even
vacuum part and the neutral spin-one sector. Valid through grade 12.
"""
from collections import defaultdict
from fractions import Fraction as F
N=12
def bosons():
    d={(0,0):1}
    for n in range(1,N+1):
        for k in (-1,1):
            t=defaultdict(int)
            for (grade,m),v in d.items():
                for j in range(1+(N-grade)//n):
                    t[grade+n*j,m+k*j]+=v
            d=t
    return d

def project(d,numer):
    return [sum(sign*d.get((i-shift,w),0) for shift,j,sign in numer for w in range(-j,j+1)) for i in range(N+1)]

def twined():
    t=[int(j==0)-int(j in [6,8]) for j in range(N+1)]
    for n in range(2,N+1,2):
        for j in range(n,N+1):
            t[j]+=t[j-n]
    return t

def prim(F,vac):
    t=F[:]
    for n in range(1,N+1):
        for j in range(N,n-1,-1):
            t[j]-=t[j-n]
    t[1]+=int(vac)
    assert min(t)>=0
    return t

def expand(p,base=0):
    return [base+j for j,count in enumerate(p) for _ in range(count)]
if __name__=='__main__':
    d=bosons()
    parent=project(d,[(0,0,1),(6,6,-1),(8,7,1)])
    spin1=project(d,[(0,1,1),(4,5,-1),(10,8,1)])
    T=twined()
    assert all((u+t)%2==0 for u,t in zip(parent,T))
    even=[(u+t)//2 for u,t in zip(parent,T)]
    p=expand(prim(parent,True))
    o=expand(prim(even,True))
    s=expand(prim(spin1,False),F(2,7))
    print('parent vacuum h <= 12:',*p)
    print('orbifold vacuum h <= 12:',*o)
    print('fractional example h < 6:',*(x for x in sorted(p+s) if x<6))
