"""Tangent projection through the fitted short loop.

Keep the spaces of the link filters fixed. Project the first variation of
the original loop onto the first variation of the fitted loop by solving
a preconditioned Gram system on the octagon. The source varies the original
plaquette, not the filtered initializer.
"""
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from loop import blocks,paired,flatten,to_corner,pair_flat
from blockfit import BlockFit,Swap,dot,views
from environments import metric,outer
from impurity import Tangent,diff_ring,normalize


class Kernel:
    def __init__(self,fit,X,B,plan,whole=True):
        self.fit=fit
        self.whole=whole
        self.X,self.B,self.plan=X,B,plan
        self.E=plan.apply(dot(X,B,True))
        self.E2=[a@a for a in self.E]
        self.H=plan.undo(dot(self.E2,self.E))

    def apply(self,dB):
        K=dot(self.H,dB)
        if self.whole:
            dE=self.plan.apply(dot(self.X,dB,True))
            # dE E^2 + E^2 dE + E dE E
            T=[a@b for a,b in zip(self.E2,dE)]
            dE3=[m+m.T+(a@b)@a for m,a,b in zip(T,self.E,dE)]
            dH=self.plan.undo(np.concatenate([m.ravel() for m in dE3]))
            K+=dot(dH,self.B)
        return self.fit.y.undo(K)


class Linear:
    def __init__(self,A,s,g,h,q,reg=1.e-10,whole=True,fit=None,exchange=False):
        fit=self.fit=BlockFit(A,h,q,g) if fit is None else fit
        self.s=s
        r,n,k=s.shape
        self.U=[s.reshape(r*n,k)[i] for i in fit.iu]
        X=fit.y.apply(dot(self.U,self.U,True))
        obj=Kernel
        if exchange:
            import exchange as ex
            if ex.lib is not None: obj=ex.Kernel
        self.XX=obj(fit,X,X,fit.b,whole)
        self.XA=obj(fit,X,fit.flat,fit.a,whole)
        W=s.transpose(0,2,1).reshape(r*k,n)
        t=[W[i] for i in fit.isig]
        T=fit.c.apply(dot(t,t,True))
        J=views(*fit.b.dst,dot(self.XX.E2,self.XX.E))
        N=fit.c.undo(dot(J,T))
        m=max(A.diagonal().max(initial=0) for A in N)
        self.inv=[]
        self.shift=m*(reg(self) if callable(reg) else reg)
        for A0 in N:
            A0.ravel()[::len(A0)+1]+=self.shift
            self.inv.append(cho_factor(A0.T,check_finite=False,overwrite_a=True))
        self.iA=[np.ix_(i,j) for i,j in zip(fit.a.src[1],fit.y.dst[1])]

    def project(self,K):
        r,n,k=self.s.shape
        out=np.zeros((r*n,k))
        for i,b,v in zip(self.fit.iu,K,self.U):
            out[i]=b@v
        return out.reshape(r,n,k)

    def gradient(self,dA):
        B=flatten(dA)
        dB=[B[i] for i in self.iA]
        return self.project(self.XA.apply(dB))

    def objective(self):
        cross,selfval=(sum(x.ravel()@x.ravel() for x in k.E2) for k in (self.XA,self.XX))
        return (self.fit.norm-2*cross+selfval)/self.fit.norm,cross,selfval

    def residual(self):
        if hasattr(self.XX,'residual'):
            K=self.XX.residual(self.XA)
        else:
            K=dot(self.XX.H,self.XX.B)-dot(self.XA.H,self.XA.B)
        return self.project(self.fit.y.undo(K))

    def gram(self,dS):
        r,n,k=self.s.shape
        U=[dS.reshape(r*n,k)[i] for i in self.fit.iu]
        buf=dot(U,self.U,True)
        for z in views(*self.fit.y.src,buf):
            z+=z.T
        dX=self.fit.y.apply(buf)
        return self.project(self.XX.apply(dX))

    def pre(self,W):
        r,n,k=self.s.shape
        w=W.transpose(0,2,1).reshape(r*k,n)
        d=np.zeros_like(w)
        for i,H in zip(self.fit.isig,self.inv):
            d[i]=cho_solve(H,w[i],check_finite=False)
        return d.reshape(r,k,n).transpose(0,2,1)

    def solve(self,dA,steps=6,init=None,reg=0,debug=False):
        b=self.gradient(dA)
        return self.solve_rhs(b,steps,init,reg,debug)

    def solve_rhs(self,b,steps=6,init=None,reg=0,debug=False):
        if init is None:
            r=b
            x=np.zeros_like(self.s)
        else:
            x=init.copy()
            r=b-self.gram(x)
        if debug: print('b',np.linalg.norm(b),'initial',np.linalg.norm(r))
        cur=0.
        p=None
        for j in range(steps):
            z=self.pre(r)
            new=np.sum(z*r)
            if new<1e-36: break
            if p is None: p=z
            else: p=z+(new/cur)*p
            a=self.gram(p)
            if reg: a+=reg*self.shift*p
            alpha=new/np.sum(a*p)
            x+=alpha*p
            r=r-alpha*a
            cur=new
            if debug: print('step',j,'res',np.linalg.norm(r),'X',np.linalg.norm(x),'inner',new,'alpha',alpha)
        return x


class Variations(Tangent):
    def __init__(self,T,U,meta,weight=.4,power=1.,fitted=True,steps=5,reg=1.e-10,
                 whole=True,init=False,debug=False,gauge=True,ridge=1.):
        super().__init__(T,U,meta,weight,power,fitted)
        self.M,self.Mi=metric(T.A,T.g,weight)
        W=outer(T.A,self.M)
        self.steps=steps
        self.init=init
        self.debug=debug
        self.gauge=gauge
        self.ridge=ridge
        self.ring=meta.get('ring')
        s=(self.s.transpose(0,2,1)@self.M).transpose(0,2,1)
        self.l=Linear(W,s,T.g,meta['h'],U.g,reg,whole,exchange=meta.get('exchange',False))

    def vary(self,dA):
        s=self.s
        r,n,k=s.shape
        init=None
        if self.init:
            V=pair_flat(dA)@self.Q
            V=(self.F.T@V.reshape(n,n*k)).reshape(r*n,k)
            C=self.P.reshape(r*n,k).T@V
            Z=V-.25*s.reshape(r*n,k)@(C+C.T)
            init=(Z.reshape(s.shape).transpose(0,2,1)@self.M).transpose(0,2,1)
        w=self.l.solve(outer(dA,self.M),steps=self.steps,init=init,debug=self.debug,reg=self.ridge)
        v=(w.transpose(0,2,1)@self.Mi).transpose(0,2,1)
        return horizontal(self.s,v,self.U.g if self.ring else None) if self.gauge else v

    def apply(self,dA):
        dS=self.vary(dA)
        if self.ring: return self.ring.vary(dS)
        dU=diff_ring(self.s,dS)/self.norm
        return normalize(dU,self.U.A)


def horizontal(s,v,q=None):
    """Choose the output leg rotation minimizing the unweighted tangent norm."""
    k=s.shape[-1]
    W=s.reshape(-1,k)
    B=W.T@v.reshape(-1,k)
    gram=W.T@W
    Z=np.zeros_like(gram)
    for idx in ([np.arange(k)] if q is None else blocks(q)):
        ix=np.ix_(idx,idx)
        z,U=np.linalg.eigh(gram[ix])
        Y=U.T@(B-B.T)[ix]@U
        Z[ix]=U@(Y/(z[:,None]+z))@U.T
    return v-s@Z

def verify():
    from tangent import extrap
    from model import bonds
    from series import opts
    from loop import Tensor
    from variational import Fit
    T=Tensor.initial(bonds(extrap()))
    opt=opts(25,n=5)
    opt.pop('n')
    for i in range(4): T,m=T.advance(record=True,**opt)
    U,m=T.advance(record=True,**opt)
    K=Variations(T,U,m)
    A=outer(T.A,K.M)
    fit=Fit(A,m['h'],U.g)
    s=K.l.s
    rng=np.random.default_rng(42)
    ds=s*rng.standard_normal(s.shape)
    dA=A*rng.standard_normal(A.shape)
    dA=(dA+dA.transpose(3,2,1,0))*.5
    def grad(X):
        f=Fit(X,m['h'],U.g)
        return f.fun(s,True)[3].reshape(s.transpose(0,2,1).shape).transpose(0,2,1)
    e=1e-5
    for inc,ref in ((dA,K.l.gradient(dA)),
               ((to_corner(s+e*ds)-to_corner(s-e*ds))/(2*e),K.l.gram(ds))):
        B=A if inc is dA else to_corner(s)
        fd=(grad(B-e*inc)-grad(B+e*inc))/(2*e)
        print('gradient err',np.linalg.norm(fd-ref)/np.linalg.norm(ref))
        np.testing.assert_allclose(fd,ref,rtol=1.e-6,atol=2e-13)
    K.l.solve(dA,steps=10,debug=True)


if __name__=='__main__':
    verify()
