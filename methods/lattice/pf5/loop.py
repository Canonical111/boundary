"""D4 lattice tensor RG with a two-site cell and explicit Z2.

Local convention A[x,a,b,y] clockwise, x and y pointing into a 2 by 2
square chosen for refactorization. The other sublattice is A rotated by one
leg. A[i,j,k,l] = A[l,k,j,i] = A[k,l,i,j] = A[j,i,l,k].
A half step scales lengths by sqrt(2). The physical tilt alternates.
"""
from dataclasses import dataclass
import numpy as np
from scipy.linalg import eigh
from model import SIGN, site


def paired(g,h=None):
    if h is None: h=g
    return (g[:,None]*h).reshape(-1)


def blocks(g):
    return [np.flatnonzero(g==s) for s in (1,-1)]


def eig(x):
    return eigh(x,check_finite=False,driver='evd')


def basis(x,g,k,cut=2e-14):
    """Spectral factor of a parity-preserving positive symmetric matrix."""
    modes = []
    data = []
    for s,idx in zip((1,-1),blocks(g)):
        w,v = eig(x[np.ix_(idx,idx)])
        modes.extend((w[i],s,i) for i in range(len(w)))
        data.append((idx,v))
    modes.sort(reverse=True)
    total = sum(w*w for w,s,i in modes)
    k = min(k,sum(w>cut*modes[0][0] for w,s,i in modes))
    f = np.zeros((len(g),k))
    newg = np.empty(k,np.int8)
    for col,(w,s,i) in enumerate(modes[:k]):
        idx,v = data[int(s<0)]
        f[idx,col] = v[:,i]*np.sqrt(w)
        newg[col] = s
    err = np.sqrt(sum(w*w for w,s,i in modes[k:])/total)
    return f,newg,err


def pair_flat(A):
    r,n,n,r = A.shape
    return A.transpose(0,1,3,2).reshape(r*n,r*n)


def to_corner(s):
    """A'[x,a,b,y] from s[x,a,i]s[y,b,i]."""
    r,n,k = s.shape
    ss = s.reshape(r*n,k)
    return (ss@ss.T).reshape(r,n,r,n).transpose(0,1,3,2)


def flatten(A):
    # external pair ab is the fast index
    r,n,n,r = A.shape
    return A.transpose(0,3,1,2).reshape(r*r,n*n)


def undouble(D,p,r):
    return D.reshape(p,r,p,r).transpose(0,2,1,3).reshape(p*p,r*r)


def double(A,B):
    r = A.shape[0]
    q = B.shape[0]
    return (flatten(A)@flatten(B).T).reshape(r,r,q,q).transpose(0,2,1,3).reshape(r*q,r*q)


def loop_norm(A):
    D = double(A,A)
    D2 = D@D
    return np.sum(D2*D2)


def ring(s,inside=False):
    """Four s nodes surround an old edge. Keep internal short loops away
    from the other plaquette class by choosing which centers to group next.
    """
    if inside:
        s = s.transpose(1,0,2)
    r,n,k = s.shape
    v = s.reshape(r,n*k)
    a = (v.T@v).reshape(n,k,n,k).transpose(1,3,0,2).reshape(k*k,n*n)
    b = (a@a.T).reshape(k,k,k,k).transpose(0,1,3,2)
    return np.ascontiguousarray((b+b.transpose(1,0,3,2))*.5)


def gilt(A,g,eps,maxpass=5,trace=False,transforms=None,fast=False):
    """Apply a simultaneous bond filter on the four internal plaquette edges.

    D = E^4 reshuffled as (left bra+ket,right bra+ket), the environment
    Gram matrix of an open internal link. Regularize the identity in this
    norm and take a real PSD approximation before splitting the filter.
    """
    B = A
    h = g
    steps = []
    for it in range(maxpass):
        r,n = B.shape[:2]
        if fast:
            from filterblocks import filter_step
            R=filter_step(B,h,g,eps)
        else:
            E = double(B,B)
            E2 = E@E
            D = undouble(E2@E2,r,r)
            D = (D+D.T)*.5
            I = np.eye(r).reshape(-1)
            ix = np.flatnonzero(paired(h)>0)
            w,V = eig(D[np.ix_(ix,ix)])
            w = np.maximum(0,w)
            scale = np.sqrt(w).sum()
            y = w/(w+(eps*scale)**2)
            R = np.zeros_like(I)
            R[ix] = V@(y*(V.T@I[ix]))
            R = R.reshape(r,r)
            R = (R+R.T)*.5
        v,k,er = basis(R,h,r,cut=1e-8)
        if trace:
            steps.append(np.linalg.eigvalsh(R))
        if v.shape[1]==r and np.linalg.norm(R-np.eye(r)) < 1e-2: break
        t = v.T@B.reshape(r,n*n*r)
        B = (t.reshape(-1,r)@v).reshape(len(k),n,n,len(k))
        if transforms is not None: transforms.append(v)
        h = k
    return B,h,steps


@dataclass
class Tensor:
    A: np.ndarray
    g: np.ndarray
    step: int = 0
    lognorm: float = 0.

    @classmethod
    def initial(cls,u):
        T = site(u)
        scale = np.linalg.norm(T)
        return cls(T/scale,SIGN.copy(),0,np.log(scale))

    def advance(self,chi,eps=0.,sweeps=0,inside=False,maxpass=5,record=False,
                initial=0.,weight=0.,floor=1e-6,exact=0,fastfilter=False,packed=False,**options):
        A,g = self.A,self.g
        n = len(g)
        if packed:
            import permutation
            permutation.install()
        if self.step<exact:
            eps=sweeps=initial=weight=0
        info = {}
        B,h = A,g
        fs = [] if record else None
        if eps>0 and n*n>chi:
            B,h,hist = gilt(A,g,eps,maxpass,record,fs,fastfilter)
            if record: info['hist']=hist
        r = len(h)
        if weight and n*n>chi:
            from environments import outer,metric
            M,Mi = metric(A,g,weight,floor)
            B = outer(B,M)
            A = outer(A,M)
        if initial:
            from environments import weighted_svd
            s,q,err = weighted_svd(B,h,g,chi,initial)
        else:
            U,q,err = basis(pair_flat(B),paired(h,g),chi)
            s = U.reshape(r,n,len(q))
        info.update(err=err,inner=r)
        if sweeps>0 and (err>1e-13 or eps):
            from variational import optimize
            s,diag = optimize(A,s,g,h,q,sweeps,**options)
            info.update(diag)
        if weight and n*n>chi:
            s=(s.transpose(0,2,1)@Mi).transpose(0,2,1)
        if record:
            filt=np.eye(n)
            for f in fs: filt=filt@f
            info.update(s=s,h=h,filt=filt)
            if options.get('exchange'): info['exchange']=True
        if packed and inside and self.step>=exact:
            from fastring import Ring
            R=Ring(s,g,q,h)
            D=R.assemble(R.A)
            z=R.norm
            if record: info['ring']=R
        else:
            D = ring(s,inside)
            z = np.linalg.norm(D)
        info['local'] = np.log(z)
        T = Tensor(D/z,q,self.step+1, 2*self.lognorm+np.log(z))
        return T,info

    def checks(self,atol=2e-12):
        A,g = self.A,self.g
        n = len(g)
        p = paired(g)
        assert np.max(abs(A.reshape(n*n,n*n)[p[:,None]!=p]),initial=0)<atol
        for perm in [(3,2,1,0),(2,3,0,1),(1,0,3,2)]:
            assert np.max(abs(A-A.transpose(*perm)))<atol
        e = np.linalg.eigvalsh(pair_flat(A))
        assert e[0] > -atol

    def row2(self,twist=False):
        A,g = self.A,self.g
        n=len(g)
        a = A.transpose(0,2,1,3).reshape(n*n,n*n)
        # M_ac,bd=sum_uv A(a,u,b,v) B(c,v,d,u) g_v
        # B(c,v,d,u)=A(u,c,v,d).
        b = A.transpose(1,3,0,2)
        if twist: b=b*g
        return (a@b.reshape(n*n,n*n).T).reshape(n,n,n,n).transpose(0,2,1,3)

    def spectrum2(self,twist=False,check=False):
        """One row followed by a translation has a signed real spectrum
        in the projected subspace. Negative eigenvalues include the spin-one
        levels. Do not equate positive eigenvalues to scalars at high energies.
        """
        A,g = self.A,self.g
        n = len(g)
        p = paired(g)
        M = self.row2(twist)
        if twist: M = M*g[None,None,:,None]
        T = M.transpose(0,1,3,2).reshape(n*n,n*n)
        ret = []
        for ix in blocks(p)[:1 if twist else 2]:
            w = T[np.ix_(ix,ix)]
            if check: np.testing.assert_allclose(w,w.T,atol=2e-13)
            ret.append(eigh(w,eigvals_only=True,check_finite=False,driver='evd')[::-1])
        return ret
