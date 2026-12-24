"""Positive extension of the two generating rows to a 33 row.

The five new mixed equations are linear in C33m, and the 3333 equations
are linear in the squares. Let A_m rescale C33m. The measured component is
A_m g_m. A positive strength A_m^2 t_m can be realized by another, orthogonal
direction at this weight if t_m>=g_m^2. The calculation measures how much
such a relaxation buys. We can fix C333 and force equality at that state.
The linear fit omits 3333 by construction. It supplies a true prediction.
"""
from thirdwave import *
from promote import fixedblocks
from strong import bolster
import clarabel as cl
import scipy.sparse as sp
NEW=['1133','1233','2233','1333','2333','3333']
def arr(z):
    # z is words, internal, probes
    return np.ascontiguousarray(z.transpose(1,0,2),dtype=complex).view(float).reshape(z.shape[1],-1).T
def rescale(m,h3,h):
    r=np.sqrt(h3-m.d)
    p=np.sqrt(h-m.d)
    beta=np.sqrt(1.+cardy.rho0(m.c,p)/(2.4*p))
    return scale01(m.c,r,r,p)*beta
def solve_cones(U,b,dim,*,bound=None,lin=0.,reg=1.e-7,tol=2.e-9,accuracy=1.e-4,aux=False):
    """min |U x + b|^2/2 + reg^2 |x|^2/2 + lin sum(t).
    x = (g, t, z) with t>=g^2 and z>=0.
    """
    t0=perf_counter()
    rows,n=U.shape
    d=dim
    nz=n-2*d
    assert nz>=0
    z=np.r_[np.zeros(dim),np.ones(n-dim)]
    q=lin*z/accuracy**2
    # Sparse cone incidence. Slack is rhs - A@x.
    # (1+t,2g,1-t) in the Lorentz cone.
    ar=np.arange(d)
    row=np.column_stack([3*ar,3*ar+1,3*ar+2]).ravel()
    col=np.column_stack([d+ar,ar,d+ar]).ravel()
    data=np.tile([-1.,-2.,1.],d)
    A=sp.csc_matrix((data,(row,col)),shape=(d*3,n))
    cones=[cl.SecondOrderConeT(3) for _ in range(d)]
    rhs=np.tile([1.,0.,1.],d)
    if nz:
        A=sp.vstack([A,-sp.eye(nz,n,k=2*d)])
        cones.append(cl.NonnegativeConeT(nz))
        rhs=np.r_[rhs,np.zeros(nz)]
    if bound is not None:
        A=sp.vstack([A,sp.csc_matrix(z[None,:])])
        cones.append(cl.NonnegativeConeT(1));rhs=np.r_[rhs,bound]
    if aux:
        # Keep the residual as a variable. This avoids squaring the condition number.
        aa=sp.bmat([[sp.csc_matrix(U/accuracy),-sp.eye(rows)],[A,None]],format='csc')
        cones=[cl.ZeroConeT(rows)]+cones
        rhs=np.r_[-b/accuracy,rhs]
        q=np.r_[q,np.zeros(rows)]
        P=sp.diags(np.r_[np.full(n,(reg/accuracy)**2),np.ones(rows)],format='csc')
    else:
        P=sp.triu(sp.csc_matrix(U.T@U+reg**2*np.eye(n)),format='csc')/accuracy**2
        q=q+U.T@b/accuracy**2
        aa=A.tocsc()
    opt=cl.DefaultSettings();opt.verbose=False
    opt.max_threads=1
    opt.tol_gap_abs=tol;opt.tol_gap_rel=tol;opt.tol_feas=tol
    opt.max_iter=200;opt.iterative_refinement_max_iter=15
    sol=cl.DefaultSolver(P,q,aa,rhs,cones,opt).solve()
    x=np.array(sol.x)[:n]
    return x,dict(status=str(sol.status),prim=sol.r_prim,dual=sol.r_dual,secs=perf_counter()-t0,it=sol.iterations,
             cost=float(np.linalg.norm(U@x+b)),trace=float(z@x),feas=float(min(np.r_[x[d:2*d]-x[:d]**2,x[2*d:]])))
class Completion:
    def __init__(self,q,K=12,N=38,extra=(),mp=False,bits=280,w=None,rule=1.75):
        a,u=Natural.load(q)
        self.parent=q
        self.n=a.n;self.d=a.n-2
        assert a.k==2 and a.e==3
        extra=np.array(extra,dtype=float)
        self.bonus=extra
        self.m=m=Natural(a.c,3,3,a.n+len(extra),K,N,imag=True,dd=True,H=max(a.H,np.max(extra,initial=0.)),only=NEW)
        self.v=x=m.from_model(a,u)
        x[a.n:m.n]=extra
        idx=self.idx=np.array([m.keys[(3,3,j)] for j in range(3,m.n+1)])
        assert np.all(x[idx]==0.)
        self.scale=A=rescale(m,x[2],x[2:m.n])
        bolster(m,rule)
        F,sc=fixedblocks(m,x,mp,bits)
        r,J=m.ev(x,True,[])
        j=m.words.index((3,3,3,3))
        self.wd=m.mask//(2*m.L)
        self.js=m.mask//2 % m.L
        self.h=x[2:m.n].copy()
        R=np.zeros((len(m.words),len(idx),m.L))
        R[j]=F[m.fs[j],3:]*((1.-m.sg)/sc[j])*(A[:,None]**2)
        self.U=np.column_stack([J[:,idx[:self.d]]*A[:self.d],arr(R)[m.mask]])
        self.b=r
        self.names=np.array([key(w) for w in m.words])
        self.fullrow=self.names[self.wd]
        self.w=w
        if w is not None:
            assert w.m.c==m.c and w.m.k==3 and w.m.e==3
            assert np.all(x[3:m.n]>=w.h[0]-1.e-8) and np.all(x[3:m.n]<=w.h[-1]+1.e-8)
            S,T=w.result(m,x)
            Y=x.copy();Y[idx]=A
            P,Q=w.result(m,Y)
            use=np.array([list(map(tuple,w.W)).index(z) for z in m.words])
            self.ps=(S-T)[use].sum(axis=1)
            self.PS=(P-Q-S+T)[use,3:]
            # Absolute-contribution scale from the part whose parameters are fixed.
            self.psc=np.maximum(.065,(abs(S)+abs(T))[use].sum(axis=1))
            L=self.PS[:,:self.d].copy();L[j]=0.
            M=self.PS.copy();M[:j]=0.
            self.pU=arr(np.concatenate([L,M],axis=1))
            self.pb=realimag(self.ps)
            self.pname=np.repeat(self.names,self.ps.shape[1]*2)
            self.pid=(np.arange(len(self.pb))//2)%self.ps.shape[1]
    def data(self,slope=.08,pw=0.,K=None,ntrain=None,exclude=(),wself=1.):
        if K is None:K=self.m.K
        wt=np.exp(-slope*self.js)*(self.js<2*K)
        U=self.U;b=self.b;names=self.fullrow
        if pw:
            if ntrain is None:ntrain=self.w.ntrain
            wt=np.r_[wt,(self.pid<ntrain)*(pw/np.repeat(self.psc.ravel(),2))]
            U=np.vstack([U,self.pU]);b=np.r_[b,self.pb];names=np.r_[names,self.pname]
        wt[np.isin(names,exclude)]=0.
        wt[names=='3333']*=wself
        keep=wt>0.
        return U[keep]*wt[keep,None],b[keep]*wt[keep]
    def linear(self,cut=1.e-6,exclude=(),**kw):
        U,b=self.data(exclude=(*exclude,'3333'),**kw)
        assert np.all(U[:,self.d:]==0.)
        A=U[:,:self.d]
        L,s,R=np.linalg.svd(A,full_matrices=False)
        dam=s/(s*s+(cut*s[0])**2)
        g=-R.T@(dam*(L.T@b))
        out=np.r_[g,g*g,np.zeros(len(self.bonus))]
        return out,dict(status='linear',condition=s[-1]/s[0],lev3=float(np.sum(s*dam*R[:,0]**2)),
                 rank=float(s@dam),norm=np.linalg.norm(g),cost=float(np.linalg.norm(A@g+b)))
    def fit(self,C333=None,options=None,**kw):
        U,b=self.data(**kw)
        d=self.d
        if C333 is None:return solve_cones(U,b,d,**(options or {}))
        fixed=np.zeros(U.shape[1])
        fixed[0]=C333/self.scale[0];fixed[d]=fixed[0]**2
        ids=np.delete(np.arange(len(fixed)),[0,d])
        fixed[ids],info=solve_cones(U[:,ids],b+U@fixed,d-1,**(options or {}))
        return fixed,info
    def clean(self,y):
        d=self.d;x=y.copy()
        x[d:2*d]=np.maximum(y[d:2*d],y[:d]**2)
        x[2*d:]=np.maximum(0.,x[2*d:])
        return x
    def export(self,y,idtag='co',thresh=1e-8):
        d=self.d
        x=self.clean(y);slack=x[d:].copy();slack[:d]-=x[:d]**2
        where=np.flatnonzero(slack>thresh)
        m=self.m
        b=Natural(m.c,3,3,self.n+len(where),m.K,m.N,imag=True,dd=True,H=m.H)
        u=b.from_model(m,self.v,list(range(1,self.n+1))+[0]*len(where))
        u[self.n:b.n]=self.h[where]
        v=np.r_[x[:d]*self.scale[:d],np.sqrt(slack[where])*self.scale[where]]
        for j,z in enumerate(v):u[b.keys[(3,3,j+3)]]=z
        return dict(id=self.parent['id']+idtag,parent=self.parent['id'],**b.export(u),where=where.tolist(),slack=slack.tolist())
    def evaluate(self,y,packet=True):
        d=self.d
        x=self.clean(y)
        slack=x[d:].copy();slack[:d]-=x[:d]**2
        r=self.U@x+self.b
        stats={}
        for name in self.names:
            sel=self.fullrow==name
            stats[name]=dict(rms=np.mean(r[sel]**2)**.5,peak=max(abs(r[sel])))
        extra={}
        if self.w is not None and packet:
            q=self.export(y,thresh=0.)
            m,v=Natural.load(q)
            S,T=self.w.result(m,v)
            d1,a,R=score(S,T)
            U0=(S-T).sum(axis=1)
            pick=[m.words.index(z) for z in self.m.words]
            assert np.allclose(realimag(U0[pick]),self.pU@x+self.pb,rtol=3e-7,atol=1.e-9)
            for i,j in enumerate(pick):
                h=self.w.ntrain
                r1=d1[j]/np.maximum(.00001,a[j])
                stats[self.names[i]].update(train=max(r1[:h]),held=max(r1[h:]),scale=max(a[j]),abserr=max(d1[j]))
        return dict(C333=x[0]*self.scale[0],slack3=slack[0]*self.scale[0]**2,
             bnorm=float(np.linalg.norm(r)),gmax=max(abs(x[:d])),tmax=max(x[d:]),extra=float(slack.sum()),
             lowextra=float(slack[self.h<12].sum()),stats=stats,**extra)
    def check(self,seed=992475):
        x=self.v.copy()
        rng=np.random.default_rng(seed)
        g=rng.normal(size=len(self.idx))
        g[self.d:]=0.
        x[self.idx]=g*self.scale
        v=np.r_[g[:self.d],g**2]
        r=realimag(self.m.ev(x))[self.m.mask]
        assert np.allclose(r,self.b+self.U@v,rtol=1.e-10,atol=1e-10)
        self.evaluate(v)
        return float(np.max(abs(r-self.b-self.U@v)))
def short(C,x,info):
    s=C.evaluate(x)
    print(info['status'],'cost %.3g'%info['cost'],'C333 %.7g'%s['C333'],'extra3 %.3g'%s['slack3'],
        'low %.3g'%s['lowextra'],'gmax %.3g'%s['gmax'],'errors',*[f"{a['rms']:.2g}" for a in s['stats'].values()],
        'pkt',*[f"{a['held']:.3g}" for a in s['stats'].values() if 'held' in a],flush=True)
def demo(i=0,mode='block',N=38,K=13):
    i=int(i)
    name=PICKS[i]
    q=row(name)
    w=Waves(root/'diagnostic'/'wave'/(name+'_third.npz')) if mode=='wave' else None
    h=np.linspace(LOW[i]+.18,45.,77)
    C=Completion(q,int(K),int(N),extra=h,w=w,mp=int(N)>=43)
    print(C.check(),C.U.shape,C.scale[:6],C.h[:6],flush=True)
    for pw in ([0.,.002,.03] if w is not None else [0.]):
        for cut in (3.e-4,1.e-5,1.e-6,3.e-8):
            x,t=C.linear(cut=cut,pw=pw,K=11)
            short(C,x,t)
        for aux in (False,True):
            for reg in (1.e-6,1.e-8):
                x,t=C.fit(pw=pw,K=11,options=dict(aux=aux,reg=reg))
                short(C,x,t)
                x,t=C.fit(C333=C.scale[0]*x[0],pw=pw,K=11,options=dict(aux=aux,reg=reg))
                short(C,x,t)
if __name__=='__main__':demo(*sys.argv[1:])

