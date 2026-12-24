"""One meromorphic generator. Compute only pole coefficients from Virasoro Ward identities."""
from functools import lru_cache as cache
from math import comb
from sympy import Matrix, Rational as R, Integer as I, symbols, cancel
from sympy.polys.domains import QQ

c=R(8,7)
def parts(n,r,lo):
    if n==0:
        yield ()
    for k in range(min(n,r),lo-1,-1):
        for p in parts(n-k,k,lo):
            yield (k,)+p
@cache(None)
def inner(p,l,r):
    if not l: return I(int(not r))
    if not r: return I(0)
    if p==0 and (l[-1]==1 or r[-1]==1): return I(0)
    return sum((factor*inner(p,l[1:],new) for new,factor in act(p,l[0],r)),I(0))
@cache(None)
def act(p,m,r):
    out=[]
    for k,n in enumerate(r):
        front,tail=r[:k],r[k+1:]
        if m==n:
            out.append((front+tail,2*m*(p+sum(tail))+c*(m**3-m)/12))
        elif m<n:
            out.append((front+(n-m,)+tail,I(m+n)))
        else:
            for new,v in act(p,m-n,tail):
                out.append((front+new,(m+n)*v))
    return out
def ward(p,l,h):
    ans=I(1)
    for i,k in enumerate(l):
        ans*=p+(k-1)*h+sum(l[i+1:])
    return ans
@cache(None)
def coeff(p,n,h):
    ls=list(parts(n,n,2 if p==0 else 1))
    if not ls:return I(0)
    A=Matrix([[inner(p,l,r) for l in ls] for r in ls])
    b=Matrix([ward(p,l,h) for l in ls])
    N,d=A.to_DM().convert_to(QQ).clear_denoms(convert=True)
    y,z=d.solve_den(b.to_DM().convert_to(d.domain))
    return (b.T*y.to_Matrix())[0]*I(int(N.element))/I(int(z))
def run(h, show=False):
    a=[I(0)]+[coeff(0,2*h-j,h) for j in range(1,2*h+1)]
    b=[I(0)]+[coeff(h,h-j,h) if j<=h else I(0) for j in range(1,2*h+1)]
    def test(p,m):
        return p[m]+sum((-1)**j*comb(m-1,j-1)*p[j] for j in range(1,m+1))-p[2*h-m]
    x=I(0) if h%2 else None
    for m in range(1,2*h):
        u,v=test(a,m),test(b,m)
        if x is None and v:
            x=-u/v
        if u+v*(x or 0)!=0 or (x is not None and x<0):
            print(h,'fails at m',m,'x=',x,flush=True)
            return
    A=[i+x*j for i,j in zip(a,b)]
    z=symbols('z')
    G=1+sum(A[j]*(z**(-j)+(1-z)**(-j)) for j in range(1,2*h+1))
    assert cancel(G-z**(-2*h)*G.subs(z,1/z))==0
    print(h,'pass, x =',x,flush=True)
    if show:
        print('poles',A)
        ans={0:I(1),h:x}
        for n in range(2*h,13):
            r=n-2*h
            fn=I(r==0)+sum(comb(j+r-1,r)*A[j] for j in range(1,2*h+1))
            ans[n]=fn-sum(v*coeff(p,n-p,h) for p,v in ans.items() if v!=0)
            print(n,ans[n],flush=True)
if __name__=='__main__':
    for h in range(3,11):run(h,h<=4)
