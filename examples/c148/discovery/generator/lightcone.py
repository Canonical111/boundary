"""Nonlinear light factors and an adaptive positive matrix measure.

Keep the external fields and their charge fixed. Fit the low common
couplings, isolated *rank-one* exchanges with movable positions, and an
arbitrary positive heavy measure. Use a linearized step for the light
variables. Eliminate it exactly from a damped least-squares objective
by an SVD. The cost of the conic search then scales with the number
of moments rather than the number of tentative light poles.
"""
from masscone import *
from scipy import linalg as la
from pathlib import Path
import time,copy
def eliminate(T,J,reg):
    """For r=b+H:M minimize ||[T^t(r+Jd), reg*d]|| over d.
    The minimum is ||R^t r|| and d=solve(r).
    """
    Y=T.T@J
    U,s,V=la.svd(Y,full_matrices=True,check_finite=False)
    k=len(s)
    R0=U.copy()
    R0[:,:k]*=reg/np.hypot(s,reg)
    R=T@R0
    S=(V[:k].T*(-s/(s*s+reg*reg)))@U[:,:k].T@T.T
    return R,S
def soc(M,table,ids,W,R,b,prec,verbose=False):
    """Dual cone for ||R^t(b+H:M)|| and a linear heavy trace penalty."""
    T,D,E=table.normalized(ids,W)
    A,cs,groups=posmap(M,T);n=M.size
    H=np.vstack([np.zeros((1,n)),np.eye(n),A@R])
    f=np.zeros(len(H));f[0]=1.
    if E is not None:f[n+1:]=np.concatenate([svec(E[:,p[:,None],p,None]).ravel() for p in groups])
    opt=cl.DefaultSettings();opt.max_threads=1
    opt.verbose=verbose;opt.max_iter=172
    opt.tol_gap_abs=prec;opt.tol_gap_rel=prec;opt.tol_feas=prec
    sol=cl.DefaultSolver(sparse.csc_matrix((n,n)),-b@R,sparse.csc_matrix(-H),f,[cl.SecondOrderConeT(n+1)]+cs,opt).solve()
    val=np.array(sol.z);y=R@np.asarray(sol.x)
    U=reconstruct(len(W),groups,val[n+1:])
    trace=0.
    if D is not None:
        trace=float(np.sum(U*E));U*=D[:,:,None]*D[:,None,:]
    r=b+np.einsum('nij,nijr->r',U,W)
    kkt=la.norm(r@R+val[1:n+1])
    cost=float(la.norm(r@R)+trace)
    return dict(cost=cost,kkt=kkt,status=str(sol.status),penalty=trace,dual=float(b@y),secs=sol.solve_time,
                min_ev=float(np.linalg.eigvalsh(U).min())),U,r,y
class LightCone(Taper):
    def __init__(self,env,q,indices,*,power=.35,tol=3e-11,gap=None,upper=39.,wt=1.e-10,freeze=0):
        super().__init__(env,power=power,tol=tol)
        M=self.M
        m,x=Natural.load(q)
        self.wt=wt
        self.gap=gap;self.upper=upper
        self.low=len(M.low)
        self.entries=[]
        # Sign choices of the reference fields are carried through.
        vector=list(np.array([x[m.keys[t]] for t in M.low])/self.s)
        self.proj=list(range(self.low))
        self.pts=[]
        self.free=[]
        self.lo=[]
        for i,k in enumerate(indices):
            h=x[k-1]
            assert m.e<k or k>M.e
            D=np.exp(self.ls(h))/np.sqrt(M.norm)
            z=np.array([x[m.keys[(*t[:2],k,*t[3:])]]*d for t,d in zip(M.high,D)])
            # Fix the empirically occupied reflection sector for this pole.
            g=max(M.groups,key=lambda a:la.norm(z[a]))
            if la.norm(z)**2-la.norm(z[g])**2>1.e-10:raise ValueError('mixed phase')
            sl=slice(len(vector)+1,len(vector)+1+len(g))
            self.entries.append((len(vector),sl,g))
            self.pts.append(len(vector));self.lo.append(float(h))
            if i>=freeze:self.free.append(len(vector))
            vector+=[h]+list(z[g])
        self.start=np.array(vector)
        self.move=np.ones(len(vector))
        self.move[self.pts]=0.;self.move[self.free]=1.
        for ih,sl,g in self.entries:
            self.move[sl]=max(1.e-3,la.norm(self.start[sl]))
        self.hi=q
        self.indices=indices
        self.prep()
    def prep(self):
        env=self.env
        a=self.a=env.to_t(self.gap);b=self.btop=env.to_t(self.upper)
        assert 0<=a<b<1
        self.ts=np.r_[a,env.t[(env.t>a+1.e-11)&(env.t<b-1.e-11)],b]
        self.W,self.D,self.E=self.normalized(self.ts,env.sp(self.ts))
        m,u=Natural.load(self.hi)
        seed=u[:m.n][(u[:m.n]>self.gap)&(u[:m.n]<self.upper)]
        self.ids=np.unique(np.r_[np.linspace(a,b,45),env.to_t(seed)])
    def map(self,x):
        M=self.M
        w=x[:self.low]
        r=self.b+energy(M.lowunit,w)
        J=np.zeros((len(r),len(x)))
        J[:,:self.low]=2*M.lowunit.transpose(2,0,1)@w
        env=self.env
        for i,sl,g in self.entries:
            z=x[sl];h=x[i];t=env.to_t(h)
            A=env.sp(t)[g[:,None],g];D=env.sp(t,1)[g[:,None],g]
            r+=energy(A,z)
            J[:,sl]=2*A.transpose(2,0,1)@z
            J[:,i]=energy(D,z)*(1.-t)**2/env.rate
        return r,J
    def ticks(self,y):
        G=self.W@y
        if self.E is not None:G+=self.E
        sp=make_interp_spline(self.ts,G,k=7)
        cand=sorted(z for g in self.M.groups for z in critical(self.ts,g,G,sp))
        return cand
    def step(self,x,reg,rounds=10,batch=10,verbose=False,eps=2.e-10,prune=0.):
        b,J=self.map(x)
        use=self.move>0
        R,S=eliminate(self.T,J[:,use]*self.move[use],reg)
        env=self.env;M=self.M
        history=[];t0=perf_counter()
        for it in range(rounds):
            W=env.sp(self.ids)
            out,U,r,y=soc(M,self,self.ids,W,R,b,self.tol)
            cand=self.ticks(y)
            out.update(r=it,n=len(W),worst=cand[0][0],where=env.to_h(cand[0][1]),elapsed=perf_counter()-t0)
            history.append(out)
            if verbose:print('step',it,len(W),out['status'],'p%.2g d%.2g kkt%.2g tr%.2g worst%.2g at%.7g'%
                (out['cost'],out['dual'],out['kkt'],out['penalty'],out['worst'],out['where']),flush=True)
            if out['worst']>-eps or it+1==rounds or out['cost']<3.*self.tol:break
            extra=[]
            for v,t in cand:
                if v>=-eps:break
                if min(abs(t-self.ids))>1.e-9 and (not extra or min(abs(t-u) for u in extra)>1e-9):extra.append(t)
                if len(extra)>=batch:break
            if not extra:break
            self.ids=np.unique(np.r_[self.ids,extra])
        dx=np.zeros_like(x);dz=S@r
        dx[use]=dz*self.move[use]
        rate=min(1.,.07/max(max(abs(dx[self.pts]),default=0.),1.e-15),.40/max(la.norm(dz),1.e-14))
        while self.pts and (min((x+rate*dx)[self.pts])<=env.lo or max((x+rate*dx)[self.pts])>=self.gap):
            rate*=.5
            if rate<1.e-6:raise ValueError('light weight left covered interval')
        new=x+rate*dx
        temp=self.map(new)[0]
        linear=la.norm(self.T.T@(r+J@dx))
        full=la.norm(self.T.T@(r+temp-b))
        stat=dict(reg=reg,norm=la.norm(dz),rate=rate,linear=linear,full=full,curvature=la.norm(self.T.T@(temp-b-J@(rate*dx))),
             cost=out['cost'],penalty=out['penalty'],n=len(W),rounds=it+1,history=history,
             dx=dx.tolist(),absolute=la.norm(r+temp-b)*M.norm,elapsed=perf_counter()-t0)
        ids=self.ids.copy()
        if prune>0 and len(self.ids)>90:
            use=np.trace(U,axis1=-1,axis2=-2)>prune
            use[::7]=True;use[[0,-1]]=True
            self.ids=self.ids[use]
        return new,U,ids,stat
    def save(self,x,U,ids,name,tag,history):
        M=self.M
        nodes=[self.env.to_h(t) for t in ids]
        extra=[];V=[];low=[]
        for i,sl,g in self.entries:
            z=np.zeros(len(M.high));z[g]=x[sl]
            extra.append(x[i]);V.append(np.outer(z,z))
            low.append(dict(h=x[i],v=(z*np.sqrt(M.norm)/np.exp(self.ls(x[i]))).tolist()))
        order=np.argsort(np.r_[extra,nodes])
        YY=np.concatenate([np.asarray(V).reshape(-1,len(M.high),len(M.high)),U])[order]
        return dict(c=M.c,K=M.K,N=M.N,ext=M.ext.tolist(),gap=self.gap,allowed=list(extra),upper=self.upper,
                 name=name,tag=tag,label=len(self.pts)+3,order=M.mask.tolist(),low=low,lowkeys=[list(v) for v in M.high],
                 target=(x[:self.low]*self.s).tolist(),initial=(self.start[:self.low]*self.s).tolist(),wt=self.wt,
                 nodes=np.r_[extra,nodes][order].tolist(),U=YY.tolist(),origin=self.hi['id'],indices=self.indices,
                 start=self.start.tolist(),solution=x.tolist(),hist=history)
def folder(name,tag,K,count):
    d=root/'diagnostic'/'lightcone'/f'{name}_{K}_{tag}_l{count}'
    d.mkdir(exist_ok=True,parents=True)
    return d
def source(name):
    if name.startswith('l'):
        from largefollow import readrows
        a,b=name[1:].split('_')
        return next(v for v in readrows(int(b[:4]),b[4],int(a)) if v['id']==name)
    if name.startswith('G'):return next(q for q in readgrid(int(name[1]),name[2]) if q['id']==name)
    if name.startswith('s'):return next(z for z in loadset('calibration/sparsefollow') if z['id']==name)
    raise KeyError(name)
def check(name,K,tag,count,i='last',bits=480,thresh=3e-12):
    f=folder(name,tag,K,count)
    paths=sorted(f.glob('solution*.json'))
    v=paths[-1] if i=='last' else paths[int(i)]
    z=json.loads(v.read_text())
    q=factor(z,cap=z['upper']+.01,threshold=thresh,eig=thresh,mp=bits)
    m,u=Natural.load(q)
    r=precise_fit(m,u,K=3,N=m.N+8,bits=bits+40)
    amp=np.linalg.norm(m.array(m.pack(u))[:,:,1:],axis=(0,1))
    seq=u[:m.n][amp>.39]
    q.update(r,visible=seq.tolist(),xnorm=amp.tolist(),maxX=max(abs(m.pack(u)[m.n:])),record=v.name)
    (f/f'factor_{v.stem}.json').write_text(json.dumps(q,allow_nan=False))
    print('factor',name,K,count,tag,m.n,'%.4g/%.4g X%.3g'%(r['fit'],r['extra'],q['maxX']),np.round(seq[:10],7),flush=True)
    return q
def run(name='G0A0',K=15,N=68,tag='A',counts='6',wt=1.e-10,top=39.,pattern='.0003,.00004,.00001,.000002',
        n=1633,mp=352,power=.35,rounds=11,verbose=0,freeze=0,probe=1,e=2):
    K,N,n,mp,rounds,verbose,freeze,probe,e=map(int,[K,N,n,mp,rounds,verbose,freeze,probe,e])
    wt,top,power=map(float,[wt,top,power])
    q=source(name);m,x=Natural.load(q)
    allp=np.arange(m.n);sel=allp[np.argsort(x[:m.n])]
    assert np.all(sel[:e]==np.arange(e))
    H=x[sel]
    base=H[e]-.36
    env=Envelope(m.c,H[:e],base,K,N,mp,n,limit=max(78.,top+12.),rate=14.)
    for count in map(int,counts):
        f=folder(name,tag,K,count)
        gap=H[count]-.30*(H[count]-H[count-1])
        C=LightCone(env,q,(sel[e:count]+1).tolist(),power=power,tol=2.e-11,gap=gap,upper=top,wt=wt,freeze=freeze)
        z=C.start
        hist=[]
        print(name,K,'count',count,'env',base,'gap',gap,'high',top,'seed',len(C.ids),'low norm',C.s,flush=True)
        for j,t in enumerate(map(float,pattern.split(','))):
            z,U,ids,a=C.step(z,t,rounds=rounds,verbose=verbose,prune=3.e-10)
            hist.append(a)
            out=C.save(z,U,ids,name,tag,hist)
            (f/f'solution{j:02d}.json').write_text(json.dumps(out,allow_nan=False))
            print(name,K,count,j,'%.2fs'%a['elapsed'],len(ids),'reg%.2g step%.2g raw%.2g lin%.2g full%.2g curv%.2g trace%.2g'%
                 (t,a['norm'],a['absolute'],a['linear'],a['full'],a['curvature'],a['penalty']),
                 np.round(out['target'],8),np.round(z[C.pts],9),flush=True)
        if probe:check(name,K,tag,count)
if __name__=='__main__':run(*sys.argv[1:])
