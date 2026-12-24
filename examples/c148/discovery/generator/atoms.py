"""Positive matrix-valued spectral measures and their rank-one atoms.

A fresh internal primary supplies a real vector of independent normalized
cyclic entries. Its contribution to every commutator is one quadratic
form. The adjoint of the linear map on the Gram matrices is cheap even
on a fine grid. All operations here keep the external labels fixed.
"""
from flight import *
from scipy.optimize import minimize_scalar
class Atoms:
    def __init__(self,m,v,grid,*,slope=0.,weights=None,rule=2.2,mp=False,bits=280,chart=None,c=None):
        self.m=m
        self.v=v
        self.h=h=v[:m.n]
        self.grid=f64(grid)
        self.w0=np.exp(-slope*np.arange(m.L)) if weights is None else weights
        self.w=np.repeat(np.broadcast_to(self.w0,(len(m.words),m.L)).ravel(),2)[m.mask]
        # Determine a basis for a single new column with label e+1.
        t=m.e+1
        self.dirs=[a for a in m.keys if a[2]==t]
        assert m.n>=t
        self.dim=D=len(self.dirs)
        self.pos=np.array([[m.keys[(*a[:2],j,*a[3:])] for a in self.dirs] for j in range(t,m.n+1)],dtype=int)
        self.z=np.zeros((m.e,m.e,D),complex)
        for i,k in enumerate(self.dirs):
            a,b=k[0]-1,k[1]-1
            q=1j if len(k)==4 else 1.
            self.z[a,b,i]=q;self.z[b,a,i]=np.conjugate(q)
        self.X=self.coords(self.grid)
        i,j,k,l=m.word.T
        def products(i,j,k,l):
            T=self.z[i,j,:,None]*self.z[k,l,None,:]
            return .5*(T+T.transpose(0,2,1))
        self.S=products(i,j,k,l)
        self.T=products(l,i,j,k)
        if chart is not None:
            F,self.scale=chart.tensors(self.h[:m.e],self.grid,m.c if c is None else c)
            self.F=F[:,1:]
        elif mp:
            a=Natural(m.c,m.k,m.e,len(grid)+m.e,m.K,m.N,imag=m.imag,dd=True,H=m.H,only=[key(w) for w in m.words])
            F,self.scale=gmpkernel(a,np.r_[self.h[:m.e],self.grid],m.N,bits)
            self.F=F[:,t:]
        else:
            k=Selective(m.c,m.N,m.L,i32(m.recs)-1,rule)
            self.F=k(self.h[:m.e],self.grid)[0]
            self.scale=m.scale(self.h)
        self.Fs=self.F[m.fs].transpose(1,0,2)/self.scale
        self.Ft=self.F[m.ft].transpose(1,0,2)*m.sg/self.scale
        self.Sflat=self.S.reshape(-1,D*D)
        self.Tflat=self.T.reshape(-1,D*D)
    def coords(self,hs):
        m=self.m
        P=np.sqrt(self.h[:m.e]-m.d)
        ii=np.array([[q[0]-1,q[1]-1] for q in self.dirs])
        return scale01(m.c,P[ii[:,0]],P[ii[:,1]],np.sqrt(hs[:,None]-m.d))
    def adjoint(self,y):
        m=self.m
        r=np.zeros((len(m.words),m.L),complex)
        r.view(float).ravel()[m.mask]=self.w*y
        s=np.einsum('twl,wl->tw',self.Fs,r.conj())
        t=np.einsum('twl,wl->tw',self.Ft,r.conj())
        C=(s@self.Sflat-t@self.Tflat).real.reshape(len(self.grid),self.dim,self.dim)
        return C*self.X[:,None,:]*self.X[:,:,None]
    def columns(self,ids,x):
        """One Gram rank per supplied real vector in normalized coordinates."""
        q=x*self.X[ids]
        outer=(q[:,:,None]*q[:,None,:]).reshape(len(q),-1)
        s=outer@self.Sflat.T;t=outer@self.Tflat.T
        Z=self.Fs[ids]*s[:,:,None]-self.Ft[ids]*t[:,:,None]
        return (Z.view(float).reshape(len(q),-1)[:,self.m.mask]*self.w).T
    def condensed(self,ids):
        """Linear map on isometric columnwise upper triangle storage."""
        J,I=np.tril_indices(self.dim)
        S=self.S[:,I,J].T;T=self.T[:,I,J].T
        mats=[]
        for i in ids:
            scale=self.X[i,I]*self.X[i,J]*np.where(I==J,1.,np.sqrt(2.))
            Z=(self.Fs[i][None]*S[:,:,None]-self.Ft[i][None]*T[:,:,None])*scale[:,None,None]
            mats.append(np.ascontiguousarray(Z).view(float).reshape(len(I),-1)[:,self.m.mask]*self.w)
        return np.array(mats)
    def vec(self,r):return realimag(r)[self.m.mask]*self.w
    def residual(self,retain):
        m=self.m
        v=self.v.copy()
        v[self.pos[~retain]]=0.
        return self.vec(m.ev(v))
    def current(self):
        return self.m.pack(self.v)[self.pos]
    def greedy(self,r,count,clip=4.5,projection=None,existing=(),minsep=.015):
        """Greedily add one direction at a new or previously degenerate
        energy. Profit is the linearized decrease after reequilibration.
        """
        raw=r.copy()
        P=lambda x:x if projection is None else projection@x
        added=[]
        for _ in range(count):
            y=P(raw);Z=self.adjoint(y)
            lam,V=np.linalg.eigh(Z)
            ix,jx=np.where(lam<-max(1e-18,max(abs(lam[:,0]))*1e-12))
            if not len(ix):break
            vec=V[ix,:,jx]
            B=self.columns(ix,vec)
            prod=lam[ix,jx]
            den=np.maximum(np.einsum('ij,ij->j',B,P(B)),1e-20)
            t=np.minimum(-prod/den,clip**2)
            gain=-2*t*prod-t*t*den
            for old,ev in [*existing,*[(q['h'],q['vec']) for q in added]]:
                distance=abs(self.grid[ix]-old)
                gain[(distance<minsep)&(abs(vec@np.asarray(ev))>.7)]=0.
            j=np.argmax(gain)
            if gain[j]<1.e-26:break
            raw+=B[:,j]*t[j]
            added.append(dict(h=self.grid[ix[j]],vec=vec[j].tolist(),norm=np.sqrt(t[j]),gain=gain[j],eigen=prod[j]))
        return added
def project(J,damping=1.e-4):
    norm=np.linalg.norm(J,axis=0)
    use=norm>max(norm)*1e-10
    U,s,V=np.linalg.svd(J[:,use]/norm[use],full_matrices=False)
    return np.eye(len(J))-(U*(s*s/(s*s+damping*damping)))@U.T
def infer(m,u,grid,add,*,slope,rule=2.,damping=.0006,holdout=None,clip=4.8,sep=.01):
    ca=Atoms(m,u,grid,slope=slope,rule=rule)
    r,J=m.ev(u,True,eps=1.e-6)
    JP=m.applyjac(m.pack(u),J*ca.w[:,None])
    P=project(JP,damping) if damping else None
    r=r*ca.w
    now=ca.current()
    existing=[(h,e/np.linalg.norm(e)) for h,e in zip(u[m.e:m.n],now) if np.linalg.norm(e)>.2]
    choices=ca.greedy(r,add,clip=clip,projection=P,existing=existing,minsep=sep)
    return ca,choices
def insert(ca,choices,**kw):
    m,u=ca.m,ca.v;n=m.n+len(choices)
    cfg=dict(c=m.c,k=m.k,e=m.e,n=n,K=m.K,N=m.N,H=m.H,imag=m.imag,dd=True,only=[key(w) for w in m.words])
    p=Natural(**dict(cfg,**kw))
    x=p.from_model(m,u)
    for i,rec in enumerate(choices):
        x[m.n+i]=rec['h']
    y=p.pack(x)
    for i,rec in enumerate(choices):
        for d,t in zip(ca.dirs,rec['vec']):
            y[p.keys[(*d[:2],m.n+i+1,*d[3:])]]=t*rec['norm']
    return p,p.unpack(y)
def check():
    rng=np.random.default_rng(411)
    for k,e,im in [(2,2,True),(2,3,True),(3,3,True),(2,3,False)]:
        m=Natural(8/7,k,e,13,7,30,im,True,omit=['1323'])
        y=rng.normal(size=m.nx);y[:m.n]=np.r_[np.linspace(.52,1.93,e),np.sort(rng.uniform(1.,16.,m.n-e))]
        v=m.unpack(y)
        grid=np.r_[y[e:m.n],2.,4.,5.]
        ca=Atoms(m,v,grid,slope=.082)
        cur=ca.current();ids=np.arange(len(cur))
        terms=ca.columns(ids,cur)
        base=ca.residual(np.zeros(m.n-e,dtype=bool))
        r=ca.vec(m.ev(v))
        err=max(abs(r-base-terms.sum(axis=1)))
        H=rng.normal(size=len(base));Q=ca.adjoint(H)
        prod=np.einsum('ij,ijk,ik->i',cur,Q[ids],cur)
        err2=max(abs(H@terms-prod))
        J,I=np.tril_indices(ca.dim)
        tri=cur[:,I]*cur[:,J]*np.where(I==J,1.,np.sqrt(2.))
        err3=np.max(abs(np.einsum('ti,tij->jt',tri,ca.condensed(ids))-terms))
        t=perf_counter()
        ca,extra=infer(m,v,np.linspace(.25,17.,200),3,slope=.082)
        p,w=insert(ca,extra)
        print(k,e,im,ca.dim,err,err2,err3,len(extra),'profit',np.linalg.norm(r),np.linalg.norm(ca.vec(p.ev(w))),perf_counter()-t,flush=True)
        assert max(err,err2,err3)<1e-8
if __name__=='__main__':check()

