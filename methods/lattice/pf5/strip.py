"""Independent exact short-cylinder measurements and vacuum tuning.

Axis transfer D(W^tensor L)D. D^2 multiplies the horizontal bonds. The
translation through a g twist conjugates the spin wrapping around the seam.
Only zero momentum is needed in the search. Reflection is about the seam.
"""
from functools import lru_cache
import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator
from scipy.linalg import eigh
from model import Q, G, B, weights, NCOUP, UV_EVEN, UV_ODD, UV_TWIST, UV_C


def canonical(L, twist=False, charge=1, refl=1):
    """Minimum row in an orbit. Zero a signed orbit with a negative stabilizer."""
    assert charge in (-1,1) and refl in (-1,0,1)
    if twist and charge < 0:
        raise ValueError('invariant twisted space required for momentum zero')
    n = Q**L
    typ = np.int32 if n < 2**31 else np.int64
    ii = np.arange(n,dtype=typ)
    conj, rev = np.zeros_like(ii), np.zeros_like(ii)
    v = ii
    for _ in range(L):
        rev = Q*rev + v%Q
        conj = conj*Q - (v%Q != 0)*(v%Q) + (v%Q != 0)*Q
        v = v//Q
    conj = rev[conj]
    rep = v = ii
    for _ in range(1,L*(1+int(twist))):
        v = v//Q + (((-v if twist else v)%Q)*int(Q**(L-1)))
        rep = np.minimum(rep,v)
    signs = np.ones(n,dtype=np.int8)
    for transform,sign in [(conj,charge),(rev,refl)]:
        if not sign:
            continue
        r = rep[transform]
        signs = np.where(r < rep, signs[transform]*sign, signs)
        signs[(r == rep)&(signs[transform]*sign != signs)] = 0
        rep = np.minimum(rep,r)
    labels, col, num = np.unique(rep,return_inverse=True,return_counts=True)
    col = col.reshape(-1)
    keep = signs[labels] != 0
    if not np.all(keep):
        table = np.cumsum(keep)-1
        table[~keep] = keep.sum()
        col,labels,num = table[col],labels[keep],num[keep]
    return labels, col, signs/np.sqrt(np.r_[num,1][col]), num


def rows(labels,L):
    return labels[:,None]//(Q**np.arange(L))%Q


class Strip:
    def __init__(self,L,charge=1,twist=False,refl=1):
        self.L = L
        self.twist = twist
        self.charge = charge
        self.refl = refl
        labels, self.col, self.factors, self.num = canonical(L,twist,charge,refl)
        x = self.x = rows(labels,L)
        right = self.right = np.roll(x,-1,axis=1)
        if twist:
            right[:,-1] = G[right[:,-1]]
        self.dim = len(labels)
        self.hfield = B[:,x,right].sum(axis=2)/L
        self.with_zero = (self.col.max()==self.dim)
        self.initial = np.random.default_rng(42).standard_normal(self.dim)
        self.size = L

    def lift(self,v):
        if self.with_zero:
            v = np.append(v,0)
        return self.factors*v[self.col]

    def project(self,v):
        return np.bincount(self.col,weights=v*self.factors)[:self.dim]

    def setup(self,u):
        self.w = w = weights(u)
        self.d = np.sqrt(np.prod(w[self.x,self.right],axis=1))
        return self

    def mv(self,v):
        z = self.lift(v*self.d)
        for _ in range(self.L):
            z = self.w @ z.reshape(-1,Q).T
        return self.d*self.project(z.reshape(-1))

    def solve(self,u,k=1,start=None,tol=4e-14):
        self.setup(u)
        if start is None:
            start = self.initial
        if self.dim <= max(18,k+1):
            t = np.array([self.mv(v) for v in np.eye(self.dim)])
            val,vec = eigh(t)
        else:
            op = LinearOperator((self.dim,)*2,dtype=float,matvec=self.mv)
            val,vec = eigsh(op,k=k,ncv=min(self.dim,max(12,2*k+3)),v0=start,
                            tol=tol,which='LA')
        return val[::-1][:k].copy(),vec[:,::-1][:,:k].copy()

    def grad(self,vec):
        """Analytic first derivatives of log(lambda)/L, columns = levels."""
        W = self.w
        R = (B*W)@np.linalg.inv(W)
        out = self.hfield@(vec**2)
        for a,v in enumerate(vec.T):
            bra = self.lift(v*self.d).reshape(Q,-1)
            if self.d.min()>1e-6:
                ket = self.lift(v/self.d).reshape(Q,-1)
            else:
                z = bra
                for _ in range(self.L):
                    z = self.w @ z.reshape(-1,Q).T
                val = bra.reshape(-1)@z.reshape(-1)
                ket = z.reshape(Q,-1)/val
            out[:,a] += R.reshape(NCOUP,-1)@(bra@ket.T).reshape(-1)
        return out

    def overlaps(self,values,vec):
        """Even vacuum to state derivatives, divided by L sqrt(lambda_a lambda_0)."""
        R = (B*self.w)@np.linalg.inv(self.w)
        scale = np.sqrt(values[0]/values)
        out = (self.hfield@(vec*vec[:,0:1]))*((scale+1/scale)/2)
        ket = self.lift(vec[:,0]*self.d).reshape(Q,-1)
        for _ in range(self.L):
            ket = self.w @ ket.reshape(-1,Q).T
        ket = ket/values[0]
        for a,v in enumerate(vec.T):
            bra = self.lift(v*self.d).reshape(Q,-1)
            out[:,a] += scale[a]*(R.reshape(NCOUP,-1)@(bra@ket.T).reshape(-1))
        return out.T


@lru_cache(maxsize=24)
def strip(L,charge=1,twist=False,refl=1):
    return Strip(L,charge,twist,refl)


class Vacuum:
    def __init__(self,t):
        self.t = t
        self.size = t.size
        self.v = None

    def __call__(self,u):
        ev,V = self.t.solve(u,start=self.v)
        self.v = V[:,0]
        return np.log(ev[0])/self.t.L,self.t.grad(V)[:,0]


class Charge:
    """Two-size vacuum Casimir amplitude on axis cylinders."""
    def __init__(self,l,h):
        self.a,self.b = [Vacuum(strip(x)) for x in (l,h)]
        self.scale = 6/np.pi/(l**(-2.)-h**(-2.))
        self.ncall = 0

    def __call__(self,u):
        self.ncall += 1
        a,da = self.a(u)
        b,db = self.b(u)
        return (a-b)*self.scale, (da-db)*self.scale


def spectrum(u,L,even=7,odd=5,twisted=0,refl=1,grads=False):
    """All gaps use the same vacuum. First row is log(lambda_0)/L."""
    nu = L/(2*np.pi)
    out, jac = [], []
    for q,t,k in [(1,False,even+1),(-1,False,odd),(1,True,twisted)]:
        if k==0:
            continue
        T = strip(L,q,t,refl)
        ev,v = T.solve(u,k)
        if not out:
            f0 = np.log(ev[0])/L
            out.append(np.array([f0]))
            if grads:
                df0 = T.grad(v[:,:1])[:,0]
                jac.append(df0[None,:])
            ev,v = ev[1:],v[:,1:]
        out.append(nu*(L*f0 - np.log(ev)))
        if grads:
            jac.append(nu*L*(df0 - T.grad(v).T))
    return (np.concatenate(out),np.concatenate(jac)) if grads else np.concatenate(out)


def verify():
    from time import perf_counter as clk
    np.set_printoptions(precision=7,linewidth=150)
    zero = np.zeros(8)
    for L in range(3,8):
        t = clk()
        S = spectrum(zero,L,twisted=5)
        print(L, strip(L).dim, S, clk()-t)
    print('UV', UV_C, UV_EVEN,UV_ODD,UV_TWIST)
    rng = np.random.default_rng(13)
    for L in [3,4,5,6]:
        u = rng.normal(0,.01,8)
        d = rng.normal(size=8)
        eps = 2.e-6
        s,jac = spectrum(u,L,twisted=5,grads=True)
        fd = (spectrum(u+eps*d,L,twisted=5)-spectrum(u-eps*d,L,twisted=5))/(2*eps)
        err = np.max(abs(fd-jac@d))
        print('gap derivative',L,err)
        assert err < 5e-6
        t = Charge(L,L+1)
        print('c',L,L+1,t(zero))
        tic = clk()
        for x in np.linspace(0,1,6):
            t(x*u)
        print('average per value+grad',L,L+1,(clk()-tic)/6)


if __name__ == '__main__':
    verify()
