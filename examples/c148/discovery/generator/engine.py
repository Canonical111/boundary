"""Levenberg-Marquardt and trust-region solver with continuous charge.
The chart for normalized amplitudes stays at its initial charge. Physical
kernels, including vacuum normalization and derivatives, use the fitted c.
Recompute normalized amplitudes at the output charge before reporting.
"""
from tier3 import *
class Reuse:
    """Cache rows of a kernel on the center of the current differentiated
    point. Single-external perturbations affect only some word assignments."""
    def __init__(self,k):
        self.k=k
        self.c=k.c
        assert k.dd
        self.base=None
        self.sub={}
        self.calls=0;self.blocks=0
    def clear(self,c):
        self.c=c;self.base=None
    def __call__(self,x,h):
        k=self.k;C=self.c
        self.calls+=1
        if self.base is None:
            k.c=C
            self.blocks+=len(k.assign)
            self.base=C,x.copy(),tuple(h),k(x,h)
            return self.base[-1]
        c,y,g,(F,D)=self.base
        if C!=c or tuple(h)!=g:
            k.c=C
            self.blocks+=len(k.assign)
            return k(x,h)
        changed=x!=y
        if not changed.any():return F,D
        # Derivative without an h-derivative of an h-derivative
        tag=changed.tobytes()
        if tag not in self.sub:
            ids=np.flatnonzero(np.any(changed[k.assign],axis=1))
            self.sub[tag]=(ids,k.subset(ids) if hasattr(k,"subset") else Kernel(C,k.N,k.L,k.assign[ids],True))
        ids,b=self.sub[tag];b.c=C
        V=F.copy();V[ids]=b(x,h)[0]
        self.blocks+=len(ids)
        return V,D
class Fit:
    def __init__(self,m,v,*,cbounds=None,freeze=(),pri=None,slope=.08,floor=.022,ceiling=5.8,bounds=None,eps=7.e-7,central=False,
                 regularizer=0.,correct=None,weights=None):
        assert isinstance(m,Natural) and m.dd
        self.m=m
        self.c0=m.c;self.cbounds=cbounds
        self.dynamic=cbounds is not None
        self.pri=pri;self.eps=eps;self.central=central
        self.v0=v
        self.K=Reuse(m.ker);self.R=Reuse(m.ref)
        m.ker=self.K;m.ref=self.R
        self.reg=regularizer;self.correct=correct
        self.change=np.setdiff1d(np.arange(m.e),freeze)
        n=m.n
        self.index=np.setdiff1d(np.arange(m.nx+int(self.dynamic)),freeze)
        y=m.pack(v)
        lo=np.full(m.nx,-np.inf);hi=-lo
        lo[:n]=np.maximum(m.d+.0004,floor)
        hi[:n]=m.H;hi[:m.e]=ceiling
        if bounds:bounds(lo,hi)
        if self.dynamic:
            lo[:n]=np.maximum((cbounds[1]-1)/24+.0004,lo[:n])
            y=np.r_[y,m.c];lo=np.r_[lo,cbounds[0]];hi=np.r_[hi,cbounds[1]]
        self.start=y.copy()
        self.vec=y.copy()
        self.lo=lo[self.index];self.hi=hi[self.index]
        self.finite=np.isfinite(self.lo)
        assert np.all(self.lo<self.hi)
        if weights is None:weights=np.exp(-slope*np.arange(m.L))
        self.w=np.repeat(np.broadcast_to(weights,(len(m.words),m.L)).ravel(),2)[m.mask]
        self.tag=None;self.lm=False;self.calls=0;self.jcalls=0
    def setc(self,c):
        self.K.c=c;self.R.c=c
    def x0(self,lm):
        self.lm=lm;within=self.finite
        x=np.clip(self.start[self.index],self.lo+1e-8,self.hi-1e-8)
        if lm:
            a,b=self.lo[within],self.hi[within]
            x[within]=np.arcsin(np.sqrt(np.clip((x[within]-a)/(b-a),2.e-6,1-2.e-6)))
        return x
    def unpack(self,x):
        self.vec[self.index]=x
        if self.lm:
            ids=self.index[self.finite]
            a,b=self.lo[self.finite],self.hi[self.finite]
            z=x[self.finite]
            self.vec[ids]=a+(b-a)*np.sin(z)**2
            self.jacscale=(b-a)*np.sin(2*z)
        self.y=self.vec[:self.m.nx]
        self.v=self.m.unpack(self.y)
        self.c=self.vec[-1] if self.dynamic else self.c0
    def fun(self,x):
        if self.tag is not None and np.array_equal(self.tag,x):return self.res
        self.calls+=1
        self.tag=x.copy()
        self.unpack(x)
        m=self.m
        self.K.clear(self.c);self.R.clear(self.c)
        raw=realimag(m.ev(self.v))[m.mask]
        if self.correct is not None:raw+=self.correct
        r=self.w*raw
        if self.pri is not None:
            e,self.P=self.pri(m,self.v)
            r=np.r_[r,e]
        if self.reg:r=np.r_[r,(self.vec-self.start)*self.reg]
        self.res=r
        return r
    def jac(self,x):
        self.jcalls+=1
        self.fun(x)
        m=self.m; c=self.c
        r,J=m.ev(self.v,True,self.change,eps=self.eps,central=self.central)
        if self.dynamic:
            step=min(8e-6,max(1.0e-7,self.eps*3),.005*(c-1))
            self.setc(c+step)
            up=realimag(m.ev(self.v))[m.mask]
            if self.central:
                self.setc(c-step);dn=realimag(m.ev(self.v))[m.mask]
                dC=(up-dn)/(2*step)
            else:dC=(up-r)/step
            self.setc(c)
        J*=self.w[:,None]
        if self.pri is not None:J=np.vstack([J,self.P])
        J=m.applyjac(self.y,J)
        if self.dynamic:
            q=np.zeros(len(J));q[:len(r)]=dC*self.w;J=np.column_stack([J,q])
        if self.reg:J=np.vstack([J,self.reg*np.eye(J.shape[1])])
        J=J[:,self.index]
        if self.lm:J[:,self.finite]*=self.jacscale
        return np.ascontiguousarray(J)
    def run(self,steps=400,lm=True,tol=4e-11):
        t=perf_counter()
        x=self.x0(lm)
        if lm and len(self.fun(x))<len(x):raise ValueError('underdetermined LM')
        opt=least_squares(self.fun,x,jac=self.jac,bounds=(-np.inf,np.inf) if lm else (self.lo,self.hi),
             method='lm' if lm else 'trf',x_scale='jac',max_nfev=steps,ftol=tol,xtol=tol,gtol=max(5e-15,tol*.001))
        self.unpack(opt.x)
        self.setc(self.c)
        self.elapsed=perf_counter()-t
        return self.v.copy(),float(self.c),opt
    def reset(self):
        for k in (self.K,self.R):k.k.c=self.c0
        self.m.ker=self.K.k;self.m.ref=self.R.k
    def summary(self,opt):
        return dict(nfev=opt.nfev,jeval=self.jcalls,evals=self.calls,blocks=self.K.blocks,sec=self.elapsed,cost=opt.cost,optimality=opt.optimality)
def runfit(m,x,steps=400,lm=True,tol=4e-11,**params):
    engine=Fit(m,x,**params)
    try:
        v,c,opt=engine.run(steps,lm,tol)
        return v,c,engine.summary(opt)
    finally:engine.reset()
def test():
    rng=np.random.default_rng(4137)
    for k,e,n in [(2,2,12),(2,3,15),(3,3,16)]:
        m=Natural(8/7,k,e,n,8,28,True,True)
        y=rng.normal(size=m.nx);y[:n]=np.sort(rng.uniform(.25,12.4,n))
        y[:e]=np.array([.56,1.31,1.96])[:e]
        v=m.unpack(y)
        for lm in [False,True]:
            E=Fit(m,v,cbounds=(1.03,1.2),pri=priors(cap=1.5),eps=2e-6,central=True)
            x=E.x0(lm)
            J=E.jac(x)
            h=1e-6
            f=rng.normal(size=len(x));f[-1]=.19
            d=(E.fun(x+h*f)-E.fun(x-h*f))/(2*h)
            print(k,e,lm,'gradient',np.linalg.norm(J@f-d)/np.linalg.norm(d))
            u,c,opt=E.run(20,lm)
            E.reset()
            b,_=Natural.load(m.export(v),c=c)
            chk=realimag(b.ev(u))[b.mask]*E.w
            print('match',max(abs(chk-opt.fun[:len(chk)])),'c',c,'ms',E.elapsed*1000/opt.nfev,flush=True)
if __name__=='__main__':test()

