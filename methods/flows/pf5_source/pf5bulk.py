"""Leading quadratic Wilsonian flow for real C-even PF_5 relevant scalars.
All UV two-point coefficients are one. x_i = pi g_i, with g_i dimensionless.
Only the resonant terms are universal. Zeros at finite x are diagnostics.
"""
from itertools import product, permutations, combinations_with_replacement
from math import gamma, prod, sqrt, comb
import numpy as np
from scipy.optimize import root

# (ell,m) labels, m and -m combined in a real unit-normalized field.
reps=[(4,4),(2,2),(2,0),(2,4),(4,2),(0,2),(4,0)]
dims=np.array([4,6,20,34,46,56,60])/35
y=2-dims

def G(n):
    return gamma(n/7)/gamma(1-n/7)

def P(n):
    return prod(G(i) for i in range(1,n+1))

def su2(triple):
    """SU(2)_5 coefficient in magnetic basis from hep-th/0703022 (4.3)-(4.9).
    Parameters are twice spin and twice angular momentum along z.
    Extract magnetic polynomial coefficients on both sides and normalize.
    """
    ell, m = zip(*triple)
    assert sum(m)==0 and all(abs(b)<=a and (a+b)%2==0 for a,b in triple)
    J=sum(ell)//2
    if sum(ell)%2 or J>5 or max(ell)>J: return 0.
    cs=sqrt(G(1))*P(J+1)*prod(P(J-a)/P(a)/sqrt(G(a+1)) for a in ell)
    powers=(J-ell[2],J-ell[0],J-ell[1])
    target=tuple((a+b)//2 for a,b in triple)
    coeff=0
    for ns in product(*(range(p+1) for p in powers)):
        if all(ns[i]+powers[i-1]-ns[i-1]==target[i] for i in range(3)):
            coeff+=prod((-1)**(p-n)*comb(p,n) for p,n in zip(powers,ns))
    return cs*coeff**2/prod(comb(a,n) for a,n in zip(ell,target))

def allowed_lifts(i,s):
    a,b=reps[i]
    return [(u,s*v) for u,v in [(a,b),(5-a,b-5)] if u>=abs(v)]

def component(t,signs):
    # Complex components with total charge 0 (mod 10).
    ell=[reps[i][0] for i in t]
    if sum(ell)>10 or 2*max(ell)>sum(ell): return 0.
    if sum(s*reps[i][1] for i,s in zip(t,signs))%10: return 0.
    val=[su2(r) for r in product(*(allowed_lifts(i,s) for i,s in zip(t,signs))) if not sum(b for a,b in r)]
    if val:
        assert max(val)-min(val)<1e-12
        return val[0]
    # Three exceptional triples require a current insertion. Ward identities
    # J^+ = sqrt(5) psi exp(i sqrt(2/5) phi), squared matrix element per bulk.
    if t==(3,3,5): return 4/5  # j=3/2, m=-1/2 to +1/2
    if t==(4,5,6): return 6/5  # j=2, m=0 to +1
    if t==(3,4,4):
        # J^-_{-1}|1,-1> / sqrt(5-2) at 0. Deform contour onto
        # |2,1> at 1 (lowering gives sqrt(6)), other |2,1> at infinity.
        return 2*su2(((2,-2),(4,0),(4,2)))
    raise AssertionError((t,signs))

def tensor():
    # 7 even fields followed by the 5 imaginary (C-odd) combinations.
    fields=list(range(7))+[0,1,3,4,5]
    C=np.zeros((12,)*3)
    for it in combinations_with_replacement(range(12),3):
        if sum(i>=7 for i in it)%2: continue
        indices=sorted((fields[i],i>=7) for i in it)
        t,odd=zip(*indices)
        terms=[]
        for signs in product(*[[-1,1] if reps[i][1] else [1] for i in t]):
            w=prod(((-1j*s if o else 1)/sqrt(2)) if reps[i][1] else 1 for i,s,o in zip(t,signs,odd))
            terms.append(w*component(t,signs))
        for p in permutations(it): C[p]=sum(terms).real
    return C
C=tensor()
even=C[:7,:7,:7]
odd=C[7:,7:,:7]
def f(x):
    return x*y-np.einsum('ijk,j,k->i',even,x,x)
def jac(x):
    return np.diag(y)-2*even@x
def show(x):
    dc=y@x**2
    print('delta c %.10f c_IR %.10f residual %.3g'%(dc,8/7-dc,np.linalg.norm(f(x))))
    print('  pi*g ',x)
    print('  even ',np.linalg.eigvalsh(2*np.eye(7)-jac(x)))
    print('  odd  ',np.linalg.eigvalsh(np.diag(dims[[0,1,3,4,5]])+2*odd@x))
def search():
    sub=np.sqrt(np.prod(y[4:])/y[4:])/2.4
    rng=np.random.default_rng(42657)
    seeds=[np.r_[np.zeros(4),sub*[a,b,a*b]] for a,b in product([1,-1],repeat=2)]
    seeds.extend(rng.normal(size=7)*rng.uniform(.1,.45)/np.sqrt(y) for _ in range(2500))
    sols=[]
    for a in seeds:
        r=root(f,a,jac=jac,tol=1.e-12)
        if np.linalg.norm(r.fun)<1e-10 and np.linalg.norm(r.x)>1.e-5 and all(np.linalg.norm(r.x-s)>1.e-6 for s in sols):
            sols.append(r.x)
    return sorted(sols,key=lambda x:y@x**2)

def backward(x,offset):
    """Check numerically that the inward IR-attractive branch returns to UV."""
    from scipy.integrate import solve_ivp
    lam,V=np.linalg.eigh(jac(x))
    assert lam[0]<0<lam[1]
    v=V[:,0]*np.sign(V[:,0]@x)
    def finish(t,u): return np.linalg.norm(u)-1e-10
    finish.direction=-1
    finish.terminal=True
    sol=solve_ivp(lambda t,u:-f(u), (0.,200.), x-offset*v, method='DOP853',
                  rtol=1e-11,atol=1e-15,events=finish)
    assert sol.status==1
    return sol.t[-1],sol.y[:,-1]

if __name__=='__main__':
    for t in combinations_with_replacement(range(7),3):
        if abs(C[t])>1e-14: print(t,C[t])
    sols=search()
    print('nonzero roots found:',len(sols))
    for x in sols[:4]: show(x)

    for i,x in enumerate(sols[:4]):
        for offset in (1e-5,1e-8):
            t,z=backward(x,offset)
            print('root %d offset %g UV reached at backward time %.6f norm %.4g'%(
                i+1,offset,t,np.linalg.norm(z)))
