"""C4-equivariant loop fit on a 2 by 2 square.
Target tr(prod_{i=1..4} A[:,a_i,b_i,:]), variational tensors U[:,a_i,:] U[:,b_i,:]^T.
The same U is used at all four corners. This removes g-invariant short loops
without choosing a spatial direction. No projection relates distinct g sectors.
"""
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from loop import to_corner, double, loop_norm, flatten, undouble, paired, blocks


def cube(E,r,m):
    E2=E@E
    return np.sum(E2*E2),undouble(E2@E,r,m)


class Fit:
    def __init__(self,A,h,q):
        self.A = A
        self.norm = loop_norm(A)
        self.flat = flatten(A)
        self.i = blocks(paired(h,q))

    def fun(self,s,grad=False):
        r,n,k = s.shape
        X = to_corner(s)
        a,b = double(X,self.A),double(X,X)
        if not grad:
            a2,b2 = a@a,b@b
            ab,bb = (a2*a2).sum(),(b2*b2).sum()
            return (self.norm-2*ab+bb)/self.norm,ab,bb
        ab,H = cube(a,r,self.A.shape[0])
        bb,J = cube(b,r,r)
        # F[p,i,a]=sum_{q x y b} H[p,q,x,y] A[x,a,b,y] s[q,b,i]
        F = (H@self.flat).reshape(r,r,n,n).transpose(0,2,1,3).reshape(r*n,r*n)
        F = (F@s.reshape(r*n,k)).reshape(r,n,k).transpose(0,2,1).reshape(r*k,n)
        # N[p,i,x,j]=sum_{q y b} J[p,q,x,y] s[q,b,i] s[y,b,j].
        W = s.transpose(0,2,1).reshape(r*k,n)
        T = (W@W.T).reshape(r,k,r,k).transpose(0,2,1,3).reshape(r*r,k*k)
        N = (undouble(J,r,r)@T).reshape(r,r,k,k).transpose(0,2,1,3).reshape(r*k,r*k)
        g = N@W-F
        return (self.norm-2*ab+bb)/self.norm,ab,bb,g,N

    def inv(self,N,g,reg):
        z = np.zeros_like(g)
        add = N.diagonal().max()*reg
        for ix in self.i:
            if len(ix):
                AA = N[np.ix_(ix,ix)]
                AA.reshape(-1)[::len(ix)+1] += add
                z[ix]=cho_solve(cho_factor(AA,check_finite=False),g[ix],check_finite=False)
        return z


def optimize(A,s,g,h,q,sweeps,reg=.04,method='bfgs',debug=False,mem=7,
             fast=False,reg_min=1e-13,trust=0.,scale=.6,cg=5,rate=.95,power=1.,exchange=False):
    if method=='gn':
        from gauss import optimize_gn
        return optimize_gn(A,s,g,h,q,sweeps,reg,reg_min,trust,debug,cg,rate,power,exchange)
    if fast:
        from blockfit import BlockFit
        fit = BlockFit(A,h,q,g)
    else:
        fit = Fit(A,h,q)
    r,n,k = s.shape
    mask = (paired(h,q)[:,None]!=g[None,:])
    # Work with (p,i) as the preconditioned index. Overall scalar optimized
    # independently since the plaquette wavefunction has degree eight in s.
    val,ab,bb = fit.fun(s)
    if ab>0:
        s *= (ab/bb)**.125
    losses = []
    step=0.5
    best=float('inf')
    hist=[]
    t=0
    while True:
        val,ab,bb,grad,N = fit.fun(s,True)
        x = s.transpose(0,2,1).reshape(r*k,n)
        losses.append(val)
        if debug:
            print(t,'loss',val,'grad',np.linalg.norm(grad),'step',step, 'norm',np.linalg.norm(x))
        if val<best:
            best=val
            res=s.copy()
        if t>=sweeps or val<5e-15:
            break
        if t>0 and val>prev+max(1e-15,prev*1e-4):
            step *= .4
            if step<.00005: break
            hist=[]
            s = (x0-step*d).reshape(r,k,n).transpose(0,2,1)
            t+=1
            continue
        if t>0 and method=='bfgs':
            dx=x-x0
            dg=grad-g0
            eta=np.sum(dx*dg)
            if eta>1e-21:
                hist.append((dx,dg,1/eta))
                if len(hist)>mem: hist.pop(0)
        step=min(1.,step*1.25)
        z=grad.copy()
        alpha=[]
        for dx,dg,rho in hist[::-1]:
            a = rho*np.sum(dx*z)
            z -= a*dg
            alpha.append(a)
        d=fit.inv(N,z,reg*val+reg_min)
        if method=='als':
            d *= .45
        else:
            d *= scale
        for (dx,dg,rho),a in zip(hist,alpha[::-1]):
            d += dx*(a-rho*np.sum(dg*d))
        d[mask]=0.
        if trust:
            step=min(step,trust*np.linalg.norm(x)/max(1e-20,np.linalg.norm(d)))
        prev,x0,g0=val,x,grad
        s=(x-step*d).reshape(r,k,n).transpose(0,2,1)
        t+=1
    return res,dict(loss=np.sqrt(max(0,best)),losses=losses)


def verify():
    from loop import Tensor
    from model import W0
    t = Tensor.initial(W0)
    t = t.advance(12)[0]
    t = t.advance(12)[0]
    _,info=t.advance(12,record=True)
    s=info['s']
    Fit0=Fit(t.A,info['h'],np.ones(12))
    L,ab,bb,G,N=Fit0.fun(s,True)
    H=np.random.default_rng(42).standard_normal(s.shape)
    e=1e-6
    gfd=(Fit0.fun(s+e*H)[0]-Fit0.fun(s-e*H)[0])/(2*e)
    gt=16/Fit0.norm*(G*H.transpose(0,2,1).reshape(G.shape)).sum()
    print(L,gfd,gt)
    np.testing.assert_allclose(gfd,gt,rtol=1e-7,atol=1e-8)
    for method in ('als','bfgs'):
        u,inf=t.advance(12,sweeps=20,method=method,debug=True)
        u.checks()


if __name__=='__main__':
    verify()
