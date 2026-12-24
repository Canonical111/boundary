"""Common rank-one spectral completion using blocks AND packet matrices.
External weights are fixed in this pass. Keep every low coupling initially
fixed. Append freely moving effective high states with shared columns X.
The optional reflection splits a complex column into a real or an imaginary
one. It can be switched off for the independent check.
"""
from wave import *
from gauss import gauss
from atoms import Atoms
from budget import diagnostics
from scipy.linalg import solve
from scipy.optimize import least_squares
class Bulk:
    """Precompute bilinear forms in the vector of independent X entries.
    The public axis x of the interior columns is the momentum P.
    The remaining entries are X / beta. beta^2 roughly converts a smooth
    density to a mass per effective column. It is an optimizer conditioning.
    """
    def __init__(self,w,K=10,N=36,rule=2.1,order=9,nodes=2601,grid=None):
        m,v=Natural.load(w.m.export(w.v),K=K,N=N,dd=True)
        self.w=w;self.m=m;self.v=v
        self.nw=len(m.words);self.nt=w.ntrain
        self.ca=ca=Atoms(m,v,m.d+np.linspace(w.R[0],w.R[-1],11)**2,rule=rule)
        self.D=D=ca.dim
        self.rec=i32(m.recs)-1
        self.dirs=ca.dirs
        self.isimag=np.array([len(d)==4 for d in self.dirs])
        # independent X amplitudes map to two ordered pair products
        mat=np.stack([ca.S,ca.T])
        self.Z=mat.reshape(-1,D*D)
        self.ZD=mat.transpose(2,0,1,3).reshape(D,-1)
        self.lo=w.R[0];self.hi=w.R[-1]
        if grid is not None:
            self.startF,self.ca.scale,self.fs=grid(m,self.v,[self.lo,self.hi],order)
        else:
            Q=np.linspace(self.lo,self.hi,nodes)
            P=np.sqrt(v[:m.e]-m.d)
            sc={}
            for i,j in it.combinations_with_replacement(range(m.e),2):
                s=scale01(m.c,P[i],P[j],Q)
                sc[i,j]=s;sc[j,i]=s
            X=np.array([sc[i,j]*sc[k,l] for i,j,k,l in m.word]).T
            Y=np.array([sc[l,i]*sc[j,k] for i,j,k,l in m.word]).T
            ker=Selective(m.c,N,m.L,self.rec,rule)
            h=m.d+Q*Q
            F=ker(v[:m.e],h)[0]
            S=F[m.fs].transpose(1,0,2)/ca.scale
            T=F[m.ft].transpose(1,0,2)/ca.scale*m.sg
            val=np.stack([X[:,:,None]*S,-Y[:,:,None]*T],axis=1)
            self.fs=make_interp_spline(Q,val,k=order)
        self.df=self.fs.derivative()
        # A cyclic rotation by one swaps s and t. Multiply the rotated residual
        # by -1 to re-use the same X products in both representations.
        self.flipped=flip=np.array([not np.array_equal(a,b) for a,b in zip(m.words,w.W)])
        for k,a in enumerate(m.words):
            if flip[k]:assert tuple(w.W[k])==a[1:]+a[:1]
        self.startS=w.start.copy()
        self.startS[:,:,flip]=self.startS[:,::-1,flip].copy()
        self.startS[:,1]*=-1
        # Compute vacuum and all internal columns of low fields exactly.
        if grid is None:
            F=ker(v[:m.e],np.r_[0.,v[:m.e]])[0]
            self.startF=np.stack([F[m.fs].transpose(1,0,2)/ca.scale,-F[m.ft].transpose(1,0,2)*m.sg/ca.scale],axis=1)
        # Fixed relative scale from the original solution on each packet.
        allowed=(v[m.e:m.n]>w.h[0])&(v[m.e:m.n]<w.h[-1])
        keep=[*range(1,m.e+1),*list(m.e+1+np.flatnonzero(allowed))]
        b=Natural(m.c,m.k,m.e,len(keep),m.K,N,imag=True,dd=True)
        y=b.from_model(m,v,keep)
        S,T=w.result(b,y)
        d,a,r=score(S,T)
        self.sc=np.maximum(a,.055)
        self.base=self.low(v)
        self.rel(np.exp(-.075*np.arange(m.L)),.003)
    def rel(self,bw,pw,ntrain=None):
        if ntrain is None:ntrain=self.nt
        self.bw=np.broadcast_to(bw,(self.nw,self.m.L))
        self.pw=np.zeros_like(self.sc)
        self.pw[:,:ntrain]=pw/self.sc[:,:ntrain]
        self.bvec=np.repeat(self.bw.ravel(),2)[self.m.mask]
        self.pmask=np.flatnonzero(np.repeat(self.pw.ravel(),2))
        self.pvec=np.repeat(self.pw.ravel(),2)[self.pmask]
    def low(self,v):
        m=self.m
        A,B=m.amps(m.array(v))
        xy=np.stack([A[:,:m.e+1],B[:,:m.e+1]]).transpose(2,0,1)
        A,B=m.amps(m.array(m.pack(v)))
        xx=np.stack([A[:,:m.e+1],B[:,:m.e+1]]).transpose(2,0,1)
        return self.startF*xy[:,:,:,None],self.startS*xx[:,:,:,None]
    def coeff(self,h):
        m=self.m
        # Effective quadrature directions at roughly 0.6 per unit h.
        return np.sqrt(1.+cardy.rho0(m.c,h)/(1.2*2*h))
    def P(self,x):return np.sqrt(x-self.m.d)
    def physical(self,V):
        x=V.copy()
        x[:,1:]*=self.coeff(x[:,0])[:,None]
        x[:,0]=self.m.d+x[:,0]**2
        return x
    def from_physical(self,X):
        x=X.copy()
        x[:,0]=self.P(x[:,0])
        x[:,1:]/=self.coeff(x[:,0])[:,None]
        return x
    def tab(self,P,grad=False):
        a,b=self.fs(P),self.w.spl(P)
        b[:,:,self.flipped]=b[:,::-1,self.flipped].copy()
        b[:,1]*=-1.
        wt=self.coeff(P)[:,None,None,None]**2
        if not grad:return a*wt,b*wt
        da,db=self.df(P),self.w.ds(P)
        db[:,:,self.flipped]=db[:,::-1,self.flipped].copy()
        db[:,1]*=-1.
        eps=1.e-6
        dw=((self.coeff(P+eps)**2-self.coeff(P-eps)**2)/(2*eps))[:,None,None,None]
        return a*wt,b*wt,da*wt+a*dw,db*wt+b*dw
    def terms(self,V):
        n=len(V);x=V[:,1:];D=self.D
        amps=(x[:,:,None]*x[:,None,:]).reshape(n,-1)@self.Z.T
        amp=amps.reshape(n,2,-1)
        a,b=self.tab(V[:,0])
        f=np.concatenate([self.base[0],a*amp[:,:,:,None]])
        p=np.concatenate([self.base[1],b*amp[:,:,:,None]])
        return f,p
    def vec(self,F,Y):
        f=np.ascontiguousarray(F).view(float).reshape(-1,self.nw*self.m.L*2)[:,self.m.mask]
        y=np.ascontiguousarray(Y).view(float).reshape(-1,2*self.nw*Y.shape[-1])[:,self.pmask]
        return np.concatenate([f*self.bvec,y*self.pvec],axis=1)
    def eval(self,V,jac=False):
        n=len(V);x=V[:,1:];D=self.D
        A=self.tab(V[:,0],jac)
        a,b=A[:2]
        amp=((x[:,:,None]*x[:,None,:]).reshape(n,-1)@self.Z.T).reshape(n,2,-1)
        g=np.einsum('ntw,ntwk->wk',amp,a)+self.base[0].sum(axis=(0,1))
        z=np.einsum('ntw,ntwk->wk',amp,b)+self.base[1].sum(axis=(0,1))
        r=self.vec(g,z).ravel()
        if not jac:return r
        damp=(2*x@self.ZD).reshape(n,2,-1,D).transpose(0,1,3,2)
        def diff(B,dB):
            dh=amp[:,0,:,None]*dB[:,0]+amp[:,1,:,None]*dB[:,1]
            dX=damp[:,0,:,:,None]*B[:,0,None]+damp[:,1,:,:,None]*B[:,1,None]
            return np.concatenate([dh[:,None],dX],axis=1)
        J=self.vec(diff(a,A[2]),diff(b,A[3]))
        return r,J.T
    def model(self,V):
        m=self.m;e=m.e
        p=Natural(m.c,m.k,e,e+len(V),m.K,m.N,imag=True,dd=True,H=self.w.h[-1])
        x=p.from_model(m,self.v,list(range(1,e+1))+[0]*len(V))
        X=self.physical(V)
        x[e:p.n]=X[:,0]
        y=p.pack(x)
        for i,v in enumerate(X):
            for d,t in zip(self.dirs,v[1:]):
                y[p.keys[(*d[:2],e+i+1,*d[3:])]]=t
        return p,p.unpack(y)
    def init(self,cut,nadd=29,high=69.,seed=829503,mode='rev',replace=0):
        m=self.m
        v=self.v
        keep=(v[m.e:m.n]>cut)&(v[m.e:m.n]<high)
        first=np.r_[m.e:m.n][keep]
        first=first[np.argsort(v[first])]
        if replace:first=first[:-replace]
        n=len(first)
        rng=np.random.default_rng(seed)
        V=rng.normal(size=(n+nadd,self.D+1))
        y=m.pack(v)
        V[:n,0]=v[first]
        V[:n,1:]=y[self.ca.pos[first-m.e]]
        V[:n]=self.from_physical(V[:n])
        lo=max(12.,np.percentile(v[first],82))
        V[n:,0]=self.P(lo+(np.arange(nadd)+rng.uniform(.09,.91,nadd))*(high-lo)/nadd)
        active=np.ones_like(V,dtype=bool)
        if mode!='free':
            a=np.linalg.norm(V[:,1:][:,self.isimag],axis=1)
            b=np.linalg.norm(V[:,1:][:,~self.isimag],axis=1)
            odd=a>b
            odd[n:]=rng.random(nadd)<.32
            if mode=='real':odd[:]=False
            active[:,1:]=(odd[:,None]==self.isimag)
            V[~active]=0.
        return V,active
    def stats(self,V):
        f,y=self.terms(V)
        z=self.physical(V)
        R=f.sum(axis=(0,1))
        S,T=y[:,0].transpose(1,0,2),-y[:,1].transpose(1,0,2)
        d,a,r=score(S,T);Y=self.nt
        rms=lambda x:np.mean(abs(x)**2)**.5
        e=d/np.maximum(a,.055)
        return dict(block=rms(R),blockmax=abs(R).max(),end=float(z[:,0].max()),amp=abs(V[:,1:]).max(),
               train=rms(e[:,:Y]),held=rms(e[:,Y:]),worst=e[:,Y:].max(),abshold=d[:,Y:].max(),
               per={key(w):[rms(t),max(u[:Y]),max(u[Y:]),max(t0[Y:]),max(a0[Y:])] for w,t,u,t0,a0 in zip(self.m.words,R,e,d,a)})
    def check(self,V,active):
        G=np.random.default_rng(855900).normal(size=V.shape)
        G[~active]=0.
        r,J=self.eval(V,True)
        v=(self.eval(V+G*1.e-6)-self.eval(V-G*1.e-6))/(2.e-6)
        g=J@G.ravel()
        m,x=self.model(V)
        s,t=self.w.result(m,x)
        R=self.terms(V)
        diff=(s-t).sum(axis=1)
        diff[self.flipped]*=-1
        err=abs(diff-R[1].sum(axis=(0,1))).max()
        print('jac',np.linalg.norm(g-v)/np.linalg.norm(g),'packets',err,flush=True)
        assert err<1.e-8 and np.linalg.norm(g-v)/np.linalg.norm(g)<1e-5
    def fit(self,V,active,steps,cap=4.2,smooth=1.e-4,reg=1e-9,top=None,low=None,gn=False):
        start=perf_counter()
        lo=self.lo if low is None else self.P(low)
        hi=self.hi if top is None else self.P(top)
        id=np.flatnonzero(active)
        x=V.copy()
        x[:,0]=np.arcsin(np.sqrt(np.clip((x[:,0]-lo)/(hi-lo),1e-6,1-1.e-6)))
        startx=x.ravel()[id]
        U=V.copy()
        allowed=np.flatnonzero(id%(self.D+1)!=0)
        pos=np.flatnonzero(id%(self.D+1)==0)
        L=len(allowed)
        def eval(y,jac):
            U[:]=x
            U.ravel()[id]=y
            P=U[:,0].copy()
            U[:,0]=lo+(hi-lo)*np.sin(P)**2
            val=y[allowed]
            a=np.maximum(abs(val)-cap,0.)
            if not jac:return np.r_[self.eval(U),reg*val+np.sign(val)*(.5*smooth/cap)*a**2]
            _,J=self.eval(U,True)
            J=J[:,id]
            J[:,pos]*=(hi-lo)*np.sin(2*P[active[:,0]])
            P=np.zeros((L,len(y)))
            P[np.arange(L),allowed]=reg+smooth*a/cap
            return np.vstack([J,P])
        solver=gauss if gn else least_squares
        kw=dict(shift=1e-6) if gn else dict(x_scale='jac',method='lm')
        opt=solver(lambda y:eval(y,False),startx,jac=lambda y:eval(y,True),max_nfev=steps,**kw,
               ftol=2e-11,xtol=2e-11,gtol=1.e-14)
        eval(opt.x,False)
        return U,dict(steps=opt.nfev,cost=opt.cost,sec=perf_counter()-start)
def epoch(w,B,name,cut,n=25,high=64.,seed=734036,mode='rev',steps=260,schedule=(.002,.0003,.00004),replace=0,K=10,freeze=0,gn=False):
    t0=perf_counter()
    V,active=B.init(cut,n,high,seed,mode,replace)
    active[:freeze]=False
    B.check(V,active)
    out=[]
    def record(U,info,pw):
        stats=B.stats(U)
        m,v=B.model(U)
        print(name,'%.1fs'%(perf_counter()-t0),'n',m.n,'pw',pw,'loss',*['%.3g'%stats[k] for k in ['block','train','held','worst','end','amp']],flush=True)
        out.append(dict(**info,wt=pw,**stats,**m.export(v),V=U.tolist()))
    record(V,{},0.)
    for j,pw in enumerate(schedule):
        B.rel(np.exp(-.075*np.arange(B.m.L)),pw)
        V,info=B.fit(V,active,steps,top=high,low=cut,gn=gn)
        record(V,info,pw)
    return dict(id=name,parent=name.split('_stage')[0],initseed=seed,mode=mode,low=cut,active=active.tolist(),top=high,frozen=freeze,history=out)
def trial(name,lo,label='trial',stage=0,steps=214,k=10,gn=0):
    path=root/'diagnostic'/'wave'/(name+'_'+label+'.npz')
    w=Waves(path)
    B=Bulk(w,K=int(k),N=36)
    folder=root/'search'/'waves'
    folder.mkdir(exist_ok=True)
    i=int(stage)
    cut=float(lo)+.001
    r=epoch(w,B,name+'_stage'+str(i),cut,n=[23,32,44,37][i%4],high=[58.,72.,86.,76.][i%4],seed=734036+i,
          mode='free' if i%4==3 else 'rev',steps=int(steps),replace=[0,3,4,2][i%4],freeze=3 if i%4==2 else 0,gn=bool(int(gn)))
    (folder/(name+'_'+label+str(i)+'.json')).write_text(json.dumps(r,allow_nan=False))
if __name__=='__main__':trial(*sys.argv[1:])

