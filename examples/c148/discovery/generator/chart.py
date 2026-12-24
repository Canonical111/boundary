"""Locally tabulate moving external labels and charge. Interpolate the
intermediate label separately with the rational Kac-pole basis. A chart
is valid only within its external box. Recheck each output, recenter,
and shrink the box at later steps.
"""
from rational import *
from flight import *
class Series:
    """Total-degree polynomial with interpolation on a lower set."""
    def __init__(self,x,width,degree):
        self.x=np.array(x)
        self.width=np.broadcast_to(width,self.x.shape).copy()
        n=len(x)
        self.exp=np.array([p for p in it.product(range(degree+1),repeat=n) if sum(p)<=degree])
        self.nodes=np.array([0.,1.,-1.,.51,-.47,.76,-.77,.25,-.21])[self.exp]
        self.mix=np.linalg.inv(np.array([self.monomials(row)[0] for row in self.nodes]))
        self.points=self.x+self.width*self.nodes
        E=np.eye(n,dtype=int)
        self.expder=np.maximum(0,self.exp[None]-E[:,None,:])
    def monomials(self,z,der=False):
        a=np.prod(z**self.exp,axis=1)
        if not der:return a,None
        d=np.prod(z**self.expder,axis=-1)*self.exp.T
        return a,d/self.width[:,None]
    def at(self,x,der=False):return self.monomials((x-self.x)/self.width,der)
class Chart:
    def __init__(self,m,v,rad,crad=0.,degree=2,rule=2.,low=None,r=None,dist=1.42,free=4,baseN=None):
        tic=perf_counter()
        self.m=m
        assert m.dd and m.tail is None
        self.crad=crad
        self.ext=v[:m.e].copy()
        rad=np.broadcast_to(rad,(m.e,)).copy()
        self.rad=rad
        self.series=Series(np.r_[self.ext,m.c] if crad else self.ext,np.r_[rad,crad] if crad else rad,degree)
        if low is None:low=max(m.d+.0001,.55*min(v[:m.n]))
        if r is None:r=np.clip(2.5+2.35*min(v[:m.e])+.14*max(v[:m.e]),3.,10.8)
        self.basis=Rational(m.c,m.N,m.L,low,m.H,r=r,free=free,dist=dist)
        self.grid=np.r_[0.,self.basis.x]
        E=len(self.series.exp)
        F=np.empty((E,len(m.recs),len(self.grid),m.L))
        R=np.empty((E,len(m.refx),m.L))
        for j,point in enumerate(self.series.points):
            ext=point[:m.e]
            c=point[-1] if crad else m.c
            a=i32(m.recs)-1
            if j==0 or c!=m.c:
                ids=np.arange(len(a));ref=np.arange(len(m.refx))
            else:
                ids=np.flatnonzero(np.any(ext[a]!=self.ext[a],axis=1))
                ref=np.flatnonzero(np.any(ext[m.refx]!=self.ext[m.refx],axis=1))
                F[j]=F[0];R[j]=R[0]
            N=m.N if j or baseN is None else baseN
            kernel=Selective(c,N,m.L,i32(a[ids]),rule)
            F[j,ids]=kernel(ext,self.grid)[0]
            refker=Kernel(c,N,m.L,[(x,)*4 for x in range(len(ref))],True)
            f=refker(ext[m.refx[ref]].mean(axis=1),[0.])[0]
            R[j,ref]=np.hypot(1.,f[:,0])
        self.rs=R.shape[1:]
        self.rt=self.series.mix@R.reshape(E,-1)
        self.fs=(len(self.grid),len(m.recs),m.L)
        self.ft=self.series.mix@F.transpose(0,2,1,3).reshape(E,-1)
        self.sec=perf_counter()-tic
    def map(self,w,B):
        v=w@self.ft
        g=v.reshape(len(self.grid),-1)
        z=np.empty((len(B),g.shape[1]))
        z[0]=g[0];z[1:]=B[1:]@g[1:]
        return f64(z.reshape(len(B),len(self.m.recs),self.m.L).transpose(1,0,2))
    def tensors(self,ext,h,c,grad=False):
        m=self.m
        y=np.r_[ext,c] if self.crad else ext
        terms,D=self.series.at(y,grad)
        F=(terms@self.ft).reshape(self.fs[0],-1)
        R=(terms@self.rt).reshape(self.rs)[m.refsel]
        if grad:B,T=self.basis.matrix(h,True)
        else:B=self.basis.matrix(h)
        M=np.empty((len(h)+1,F.shape[1]))
        M[0]=F[0];M[1:]=B@F[1:]
        expand=lambda a:f64(a.reshape(len(h)+1,len(m.recs),m.L).transpose(1,0,2))
        if not grad:return expand(M),R
        DM=np.zeros_like(M);DM[1:]=T@F[1:]
        DER=(D@self.ft).reshape(len(y),len(F),-1)
        v=np.empty((len(y),len(M),M.shape[1]))
        v[:,0]=DER[:,0];v[:,1:]=B@DER[:,1:]
        V=v.reshape(len(y),len(h)+1,len(m.recs),m.L).transpose(0,2,1,3)
        E=(D@self.rt).reshape(len(y),*self.rs)[:,m.refsel]
        return expand(M),R,expand(DM),V,E
    def ev(self,v,c=None,jac=False):
        m=self.m
        U=m.array(v)
        A,B=m.amps(U)
        vals=self.tensors(v[:m.e],v[:m.n],m.c if c is None else c,jac)
        if not jac:return m.sums(A,B,vals[0])/vals[1]
        F,sc,G,V,E=vals
        shape=(len(m.words),m.L)
        J=np.zeros((2*shape[0]*m.L,m.nx+int(bool(self.crad))))
        r=np.zeros(shape,dtype=complex)
        lib.assemble(m.L,m.n+1,shape[0],J.shape[1],m.e,*m.pa,ptr(U),ptr(F),ptr(G),ptr(sc),ptr(r),ptr(J))
        for j,(dF,dsc) in enumerate(zip(V,E)):
            J[:,j if j<m.e else -1]+=realimag((m.sums(A,B,dF)-r*dsc)/sc)
        return realimag(r)[m.mask],J[m.mask]
class ChartFit(Fit):
    def __init__(self,table,v,*,cbounds=None,freeze=(),pri=None,slope=.08,floor=.022,ceiling=6.2,bounds=None,weights=None,
            regularizer=0.,correct=None):
        self.table=table
        self.m=m=table.m
        self.change=np.setdiff1d(np.arange(m.e),freeze)
        self.c0=m.c;self.cbounds=cbounds
        self.dynamic=cbounds is not None
        assert self.dynamic==bool(table.crad)
        self.pri=pri;self.v0=v
        self.reg=regularizer;self.correct=correct
        self.index=np.setdiff1d(np.arange(m.nx+int(self.dynamic)),freeze)
        y=m.pack(v)
        lo=np.full(m.nx,-np.inf);hi=-lo
        lo[:m.n]=max(m.d+.0004,floor)
        hi[:m.n]=m.H;hi[:m.e]=ceiling
        if bounds:bounds(lo,hi)
        lo[:m.n]=np.maximum(lo[:m.n],table.basis.lo)
        lo[:m.e]=np.maximum(lo[:m.e],table.ext-table.rad)
        hi[:m.e]=np.minimum(hi[:m.e],table.ext+table.rad)
        if self.dynamic:
            y=np.r_[y,m.c];lo=np.r_[lo,max(cbounds[0],m.c-table.crad)];hi=np.r_[hi,min(cbounds[1],m.c+table.crad)]
        self.start=y.copy();self.vec=y.copy()
        self.lo=lo[self.index];self.hi=hi[self.index]
        self.finite=np.isfinite(self.lo)
        assert np.all(self.lo<self.hi)
        if weights is None:weights=np.exp(-slope*np.arange(m.L))
        self.w=np.repeat(np.broadcast_to(weights,(len(m.words),m.L)).ravel(),2)[m.mask]
        self.tag=None;self.lm=False;self.calls=0;self.jcalls=0
    def setc(self,c):pass
    def fun(self,x):
        if self.tag is not None and np.array_equal(self.tag,x):return self.res
        self.calls+=1;self.tag=x.copy()
        self.unpack(x)
        m=self.m
        raw=realimag(self.table.ev(self.v,self.c))[m.mask]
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
        m=self.m
        r,J=self.table.ev(self.v,self.c,True)
        J*=self.w[:,None]
        if self.pri is not None:
            J=np.vstack([J,np.pad(self.P,((0,0),(0,int(self.dynamic))))])
        m.applyjac(self.y,J[:,:m.nx])
        if self.reg:J=np.vstack([J,self.reg*np.eye(J.shape[1])])
        J=J[:,self.index]
        if self.lm:J[:,self.finite]*=self.jacscale
        return np.ascontiguousarray(J)
    def summary(self,opt):
        return dict(nfev=opt.nfev,jeval=self.jcalls,evals=self.calls,build=self.table.sec,sec=self.elapsed,cost=opt.cost,optimality=opt.optimality)
def bench(name='w022_039ZM0D1',steps=125):
    from audit import sources
    q=sources()[name]
    m,v=Natural.load(q,K=11,N=35,dd=True)
    rule=1.85
    bolster(m,rule)
    truth=m.ev(v)
    print(name,m.c,m.n,'ampl',abs(truth).max(),flush=True)
    rng=np.random.default_rng(855901)
    for charge,degree in [(False,2),(True,2),(True,3)]:
        rad=.005
        C=Chart(m,v,rad=rad,crad=.0008 if charge else 0.,degree=degree,rule=rule)
        E=ChartFit(C,v,cbounds=(1.03,1.2) if charge else None,pri=priors(cap=6.84,level=.003))
        x=E.x0(True)
        J=E.jac(x)
        d=rng.normal(size=len(x))
        h=3.e-7
        approx=(E.fun(x+h*d)-E.fun(x-h*d))/(2*h)
        print('order',degree,charge,'build %.2fs'%C.sec,'at center',np.max(abs(C.ev(v)-truth)),
               'grad',np.linalg.norm(J@d-approx)/np.linalg.norm(approx))
        u,c,opt=E.run(int(steps),True)
        Q=m.export(u);Q['c']=c
        b,_=Natural.load(Q);bolster(b,rule)
        direct=b.ev(u)
        print('solve %.2fs n%d'%(E.elapsed,opt.nfev),c,'moves',u[:m.e]-v[:m.e],
              'max',abs(direct).max(),'chart err',abs(direct-C.ev(u,c)).max(),flush=True)
if __name__=='__main__':bench(*sys.argv[1:])

