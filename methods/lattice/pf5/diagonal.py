"""Independent diagonal-cylinder transfer, ordinary or g-twisted.

Rows of L spins, with lattice circumference L sqrt(2). K_ab is the product
of W(a_i,b_i)W(a_i,b_{i+1}) over i. At the seam b_L = g b_0. On zero
momentum K is symmetric since K^t is a translated K. A single time step has
length 1/sqrt(2). The area per step is L. Reflection pairs the two bond types.
"""
from functools import lru_cache
import numpy as np
from model import G,B,Q,weights,CHINV,bonds
from strip import Strip,Vacuum,Charge


class Diagonal(Strip):
    def __init__(self,L,charge=1,twist=False,refl=1):
        super().__init__(L,charge,twist,refl)
        self.size = np.sqrt(2.)*L

    def setup(self,u):
        self.w = weights(u)
        self.wrap = self.w[:,G] if self.twist else self.w
        return self

    def dense_mv(self,v,grad=False):
        L,W = self.L,self.w
        v = self.lift(v).reshape(Q,-1)
        if L<=7:
            # First index fixes a_{L-1}. Contract b0, b1,... with weights
            # attached to the previous a. Move the last axis to the front.
            z = (v.reshape(1,-1,Q)*self.wrap[:,None,:])
            for i in range(L-1):
                z = W@z.reshape(-1,Q).T
                z = z.reshape(Q,-1,Q)*W[:,None,:]
            z = z.reshape(Q**(L-1),Q,Q)
            if grad:
                return W*(v[:,None,:]@z.transpose(1,0,2))[:,0,:]
            y = np.sum(z*W,axis=2).T.reshape(-1)
        else:
            y = np.empty_like(v) if not grad else np.empty_like(W)
            for a in range(Q):
                z = v.reshape(-1,Q)*self.wrap[a]
                for i in range(L-1):
                    z = W@z.reshape(-1,Q).T
                    z = z.reshape(Q,-1,Q)*W[:,None,:]
                if grad:
                    y[a] = (v[a]@z.reshape(-1,Q))*W[a]
                else:
                    y[a] = z.reshape(-1,Q)@W[a]
            if grad:
                return y
        return self.project(y.reshape(-1))

    def mv(self,v):
        return self.dense_mv(v)

    def grad(self,vec):
        out=[]
        for v in vec.T:
            X = self.dense_mv(v,grad=True)
            out.append((2/X.sum())*(B.reshape(8,25)@X.reshape(-1)))
        return np.array(out).T


@lru_cache(maxsize=12)
def diag(L,charge=1,twist=False,refl=1):
    return Diagonal(L,charge,twist,refl)


class DCharge(Charge):
    def __init__(self,l,h):
        self.a,self.b = [Vacuum(diag(x)) for x in (l,h)]
        self.scale = 12/np.pi/(l**(-2.)-h**(-2.))
        self.ncall = 0


def dspec(u,L,even=7,odd=5,twisted=0,refl=1,grads=False):
    """As in strip.spectrum but with diagonal geometry."""
    nu = L/np.pi
    out, jac = [], []
    for q,t,k in [(1,False,even+1),(-1,False,odd),(1,True,twisted)]:
        if k==0: continue
        T = diag(L,q,t,refl)
        ev,v = T.solve(u,k)
        if not out:
            f0 = np.log(ev[0])/L
            out.append(np.array([f0]))
            if grads:
                df0 = T.grad(v[:,:1])[:,0]
                jac.append(df0[None,:])
            ev,v = ev[1:],v[:,1:]
        out.append(nu*(L*f0 - np.log(ev)))
        if grads: jac.append(nu*L*(df0 - T.grad(v).T))
    return (np.concatenate(out),np.concatenate(jac)) if grads else np.concatenate(out)


def verify():
    from time import perf_counter as clk
    from strip import rows
    rng=np.random.default_rng(42)
    np.set_printoptions(precision=7,linewidth=150)
    for L in [2,3,4,5,6,7,8]:
        t0=clk()
        u=rng.normal(size=8)*.008
        v=rng.normal(size=8)
        W=weights(u)
        if L<=4:
            for g,t in [(1,False),(-1,False),(1,True)]:
                q=diag(L,g,t)
                q.setup(u)
                a=rows(np.arange(Q**L),L)
                r=np.roll(a,-1,axis=1)
                if t: r[:,-1]=G[r[:,-1]]
                X = np.prod(W[a[:,None],a[None,:]]*W[a[:,None],r[None,:]],axis=2)
                b = rng.normal(size=q.dim)
                np.testing.assert_allclose(q.lift(q.mv(b)),X@q.lift(b),atol=2e-13)
        if L<=6:
            o,jac=dspec(u,L,even=3,odd=2,twisted=3,grads=True)
            e=1e-6
            fd=(dspec(u+e*v,L,even=3,odd=2,twisted=3)-dspec(u-e*v,L,even=3,odd=2,twisted=3))/(2*e)
            np.testing.assert_allclose(fd,jac@v,rtol=5e-6,atol=2e-7)
        a=dspec(np.zeros(8),L,even=5,odd=4,twisted=5)
        print(L, a, clk()-t0,flush=True)


if __name__=='__main__':
    verify()
