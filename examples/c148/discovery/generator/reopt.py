"""Vary the entire low coupling tensor at fixed external weights and c,
together with all heavier positions and a shared set of moving rank-one
columns. The external basis comes from the chosen precomputed wave table.
All new high directions are chosen from the adjoint of the training loss.
"""
from thirdwave import *
from ladder import sources3,PARENTS
from gauss import gauss
def reduced(m,v):
    return {t:v[j] for t,j in m.keys.items() if t[2]<=m.e}
def setbase(B,y):
    # y contains the normalized X coordinates for all low triples.
    B.v[B.idx]=y*B.cs
    B.base=B.low(B.v)
def take(B,q):
    p,u=Natural.load(q)
    y=p.pack(u)
    m=B.m
    # Match the external labels of the precomputed table. This is an
    # explicit conditional initialization from an already fitted seed.
    b=Natural(m.c,m.k,m.e,p.n,m.K,m.N,imag=True,dd=True,H=m.H)
    z=b.from_model(p,y)
    z[:b.e]=B.v[:b.e]
    return dict(id=q['id']+'m',**b.export(b.unpack(z)))
class Total(Bulk):
    def __init__(self,w,K=11,N=41,rule=1.,nodes=2201,mode='rev',omit=(),ignore=(),grid=None):
        super().__init__(w,K=K,N=N,rule=rule,nodes=nodes,grid=grid)
        m=self.m;v=self.v
        self.mode=mode;self.omit=omit
        self.keys=[t for t in m.keys if t[2]<=m.e]
        self.idx=np.array([m.keys[t] for t in self.keys])
        self.cs=m.kinematics(v[:m.n])[0][self.idx-m.n]
        self.show=np.array([t not in ignore and (mode=='free' or len(t)==3) for t in self.keys])
        self.y0=m.pack(v)[self.idx]
        self.y0[~self.show]=0.
        self.setup()
        setbase(self,self.y0)
    def initialize(self,q):
        r=take(self,q)
        m,u=Natural.load(r)
        self.y0=np.array([m.pack(u)[m.keys[t]] for t in self.keys])
        if self.mode!='free':
            self.y0[[len(t)==4 for t in self.keys]]=0.
        setbase(self,self.y0)
        return sample(self,r,self.mode)
    def setup(self):
        # The vacuum is independent of every light coupling. The other
        # low-state terms in both residuals are quadratic forms in y.
        n=len(self.idx)
        mm=self.m;D=mm.e
        I,J=mm.word[:,0],mm.word[:,1]
        A=np.zeros((n,len(mm.words),D),complex)
        T=np.zeros((n,2,len(mm.words),D),complex)
        U=T.copy()
        p=self.v.copy()
        for i,k in enumerate(self.idx):
            p[self.idx]=0.;p[k]=1.
            C=mm.array(p)[:,:,1:D+1]
            a,b,c,d=mm.word.T
            T[i,0]=C[a,b];T[i,1]=C[d,a]
            U[i,0]=C[c,d];U[i,1]=C[b,c]
        M=np.einsum('itwk,jtwk->ijtwk',T,U)
        M=.5*(M+M.transpose(1,0,2,3,4))
        S=self.cs
        L=M*S[:,None,None,None,None]*S[None,:,None,None,None]
        self.Mb=np.einsum('ijtwk,ktwl->ijwl',L,self.startF[1:])
        self.Mp=np.einsum('ijtwk,ktwl->ijwl',M,self.startS[1:])
    def reweight(self,pw,bw=.094,ntrain=None):
        b=np.ones((self.nw,self.m.L))*np.exp(-bw*np.arange(self.m.L))
        off=np.array([key(w) in self.omit for w in self.m.words])
        b[off]=0.
        self.rel(b,pw,ntrain=ntrain)
        self.pw[off]=0.
        self.pmask=np.flatnonzero(np.repeat(self.pw.ravel(),2))
        self.pvec=np.repeat(self.pw.ravel(),2)[self.pmask]
        n=len(self.idx)
        self.mat=self.vec(self.Mb,self.Mp).reshape(n,n,-1)
    def joint(self,V,y,jac=False):
        setbase(self,y)
        u=self.eval(V,jac)
        if not jac:return u
        g=(2.*y@self.mat.reshape(len(y),-1)).reshape(len(y),-1)
        return u[0],np.column_stack([g.T,u[1]])
    def identity(self,V,y):
        setbase(self,y)
        return self.model(V)
    def testjoint(self,V,y):
        u,g=self.joint(V,y,True)
        r=np.random.default_rng(855901)
        a,b=r.normal(size=V.shape),r.normal(size=y.shape)
        a[:,0]*=.03
        a[:,1:]*=.34
        b*=.5
        h=3.e-7
        obs=(self.joint(V+h*a,y+h*b)-self.joint(V-h*a,y-h*b))/(2*h)
        err=np.linalg.norm(g@np.r_[b,a.ravel()]-obs)/np.linalg.norm(obs)
        m,v=self.identity(V,y)
        s,t=self.w.result(m,v)
        B,W=self.terms(V)
        pred=(s-t).sum(axis=1)
        pred[self.flipped]*=-1
        e=abs(pred-W.sum(axis=(0,1))).max()
        print('full jacobian',err,'wave roundtrip',e,flush=True)
        assert err<1.e-5 and e<1.e-8
        return err,e
    def solve(self,V,allowed,y,steps,low,top,cap=4.2,smooth=1.e-4,reg=1.e-9,lofix=None,shift=1.e-6,base=2e-7,prior=0.):
        st=perf_counter()
        lo=self.P(low);hi=self.P(top)
        n=len(y);idx=np.flatnonzero(np.r_[self.show,allowed.ravel()])
        u=V.copy()
        u[:,0]=np.arcsin(np.sqrt(np.clip((u[:,0]-lo)/(hi-lo),1e-6,1.-1.e-6)))
        origin=np.r_[y,u.ravel()]
        start=origin[idx]
        pos=np.flatnonzero((idx>=n)&((idx-n)%(self.D+1)==0))
        active=np.flatnonzero((idx>=n)&((idx-n)%(self.D+1)!=0))
        small=np.flatnonzero(idx<n)
        L=len(active)
        def unpack(a):
            p=origin.copy()
            p[idx]=a
            z=p[n:].reshape(V.shape)
            t=z[:,0].copy()
            z[:,0]=lo+(hi-lo)*np.sin(t)**2
            return z,p[:n],(hi-lo)*np.sin(2*t[allowed[:,0]])
        def ev(a,grad):
            z,p,der=unpack(a)
            x=a[active]
            over=np.maximum(abs(x)-cap,0.)
            if not grad:
                val=self.joint(z,p)
                # The regularization is applied to high vector entries in
                # X/beta. The low tensor has a separate optional prior.
                return np.r_[val,reg*x+np.sign(x)*(.5*smooth/cap)*over**2,prior*(p[self.show]-self.y0[self.show])]
            _,J=self.joint(z,p,True)
            J=J[:,idx];J[:,pos]*=der
            A=np.zeros((L+len(small),len(a)))
            A[np.arange(L),active]=reg+smooth*over/cap
            A[L+np.arange(len(small)),small]=prior
            return np.vstack([J,A])
        res=gauss(lambda x:ev(x,False),start,lambda x:ev(x,True),max_nfev=steps,ftol=1.e-11,xtol=2.e-11,gtol=4.e-15,shift=shift,base=base)
        V,y,_=unpack(res.x)
        setbase(self,y)
        return V,y,dict(steps=res.nfev,cost=res.cost,sec=perf_counter()-st,nvar=len(idx),mu=res.mu,optimality=res.optimality)
def file3(name,tag):
    folder=root/'search'/'waves3';folder.mkdir(exist_ok=True)
    return folder/(name+'_'+tag+'.jsonl')
def load3(idx=0,tag='A',stage=-1):
    return list(map(json.loads,open(file3(PICKS[int(idx)],tag))))[stage]
def optimize3(idx=0,tag='A',steps=240,k=11,N=41,start=None,mode='rev',schedule=None,margin=.1,prior=0.,seed=301411,omit=(),check=True,wt=.087,scaling=None):
    idx,steps,k,N=map(int,[idx,steps,k,N])
    name=PICKS[idx]
    t0=perf_counter();loc=file3(name,tag)
    done=list(map(json.loads,open(loc))) if loc.exists() else []
    if schedule is None:schedule=[(.0001,0),(.0007,9),(.003,13),(.008,13),(.015,13),(.008,12),
               (.003,12),(.001,10),(.0004,9),(.00012,5),(.00004,0)]
    if len(done)>=len(schedule):return done
    w=Waves(root/'diagnostic'/'wave'/(name+'_third.npz'))
    B=Total(w,K=k,N=N,rule=.68,nodes=2101,mode=mode,omit=omit)
    if start is None:start=sources3()[PARENTS[idx]+'V1pilot0']
    V,active=B.initialize(start)
    y=B.y0.copy()
    if scaling is None:scaling='legacy' if tag=='A' else 'initial'
    if scaling=='initial':
        # A scale from the auxiliary linear lift may be huge in 3333.
        # Use the joint input tensor. The held samples do not enter the loss.
        m0,u0=B.identity(V,y)
        B.sc=np.maximum(.035,score(*w.result(m0,u0))[1])
    elif scaling=='fixed':
        B.sc[:]=.3
    elif scaling!='legacy':raise ValueError(scaling)
    if done:
        V=np.array(done[-1]['V']);active=np.array(done[-1]['active'])
        y=np.array(done[-1]['y'])
    print('start',tag,name,len(V),'k',k,'h',B.v[:3],flush=True)
    low=B.w.h[0]+margin
    for i,(pw,d) in enumerate(schedule):
        if i<len(done):continue
        hi=96. if i>0 else 76.
        B.reweight(pw,wt)
        if check:
            B.testjoint(V,y);check=False
        setbase(B,y)
        if d:
            V,active=extend(B,V,active,d,low,hi,mode=mode,seed=seed+i,screen=2.e-8)
        V,y,info=B.solve(V,active,y,steps,low,hi,smooth=.057*pw+1.e-5,reg=1.e-10,prior=prior)
        m,u=B.identity(V,y)
        q=dict(id=name+'_'+tag+str(i)+'k3',parent=start['id'],base=name,stage=i,pw=pw,bw=wt,mode=mode,omit=list(omit),
             seed=seed,low=low,top=hi,added=d,prior=prior,scaling=scaling,**m.export(u),V=V.tolist(),active=active.tolist(),y=y.tolist(),
             **info,**B.stats(V),window=diagnostics(m,u,4.55,15.65))
        with open(loc,'a') as f:print(json.dumps(q,allow_nan=False),file=f)
        print('%.1fs'%(perf_counter()-t0),q['id'],m.n,pw,'loss',*['%.3g'%q[s] for s in ['block','train','held','worst','end','amp']],
            'h',np.round(np.sort(u[3:m.n])[:6],5),'C333',round(u[m.keys[3,3,3]],7),flush=True)
        done.append(q)
    return done
if __name__=='__main__':optimize3(*sys.argv[1:])

