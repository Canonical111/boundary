"""Variable projection with a genuine low tensor, free high Gram columns.

Linearize the physical low tensor at the current iterate u. With b(u)
its full crossing contribution, J its derivative, M the positive high
measure, minimize

  ||T^t ( b(u) + J z + H:M )|| + a ||z||.

The low step is z in scaled coordinates. The dual has two Euclidean
balls and a positive matrix polynomial constraint. Resolve the high
support by adding negative local eigenvalue minima. A short trust region
regularization on each low step tames rank-deficient directions.
This is a numerical reconstruction. Separate tests are used for exclusions.
"""
from angles import *
def energy(A,V):
    return np.einsum('ijr,i,j->r',A,V,V)
def posmap(M,W):
    AA=[];cones=[];groups=[]
    for group in M.groups:
        d=len(group);part=W[:,group[:,None],group]
        AA.append(svec(part).reshape(-1,M.size))
        if d==1:cones.append(cl.NonnegativeConeT(len(W)))
        else:cones.extend([cl.PSDTriangleConeT(d) for _ in range(len(W))])
        groups.append(group)
    return np.vstack(AA),cones,groups
def reconstruct(n,groups,z):
    p=sum(map(len,groups))
    U=np.zeros((n,p,p))
    j=0
    for g in groups:
        d=len(g);a,b=np.tril_indices(d)
        X=z[j:j+len(a)*n].reshape(n,len(a))/np.where(a==b,1.,np.sqrt(2.))
        U[:,g[a],g[b]]=U[:,g[b],g[a]]=X
        j+=len(a)*n
    assert j==len(z)
    return U
class Project:
    def __init__(self,env,power=.47,tol=4e-11):
        self.env=env;self.M=M=env.M
        M.scales(power=power)
        self.T=M.transform
        self.L=M.lowunit
        self.s=np.sqrt(M.norm)/M.scale_lo
        self.b=M.unit0
        self.tol=tol
    def normalized(self,ids,W):
        return W,None,None
    def solve(self,W,x,penalty,change=None,verbose=False,ids=None):
        M=self.M;T=self.T;L=self.L
        R,D,E=self.normalized(ids,W)
        A,cones,groups=posmap(M,R)
        nu=M.size
        s=self.s
        z=x/s
        b=self.b+energy(L,z)
        J=2.*L.transpose(2,0,1)@z
        if change is not None:J=J@change
        nd=J.shape[1];t=J.T@T
        # The primal residual and step are dual slacks of the two balls.
        H=np.vstack([np.zeros((1,nu)),np.eye(nu),np.zeros((1,nu)),t,A@T])
        rhs=np.zeros(len(H));rhs[0]=1.;rhs[nu+1]=penalty
        if E is not None:rhs[nu+nd+2:]=np.concatenate([svec(E[:,p[:,None],p,None]).ravel() for p in groups])
        P=sparse.csc_matrix((nu,nu))
        opt=cl.DefaultSettings();opt.max_threads=1
        opt.verbose=verbose;opt.max_iter=157
        opt.tol_gap_abs=self.tol;opt.tol_gap_rel=self.tol;opt.tol_feas=self.tol
        K=[cl.SecondOrderConeT(nu+1),cl.SecondOrderConeT(nd+1)]+cones
        sol=cl.DefaultSolver(P,-b@T,sparse.csc_matrix(-H),rhs,K,opt).solve()
        val=np.array(sol.z);y=T@np.array(sol.x)
        U=reconstruct(len(W),groups,val[nu+nd+2:])
        trace=0.
        if D is not None:
            trace=float(np.sum(U*E))
            U=U*D[:,:,None]*D[:,None,:]
        dz=val[nu+2:nu+nd+2]
        low=dz if change is None else change@dz
        delta=low*s
        resid=b+J@dz+np.einsum('nij,nijr->r',U,W)
        full=resid+energy(L,low)
        kkt=la.norm(resid@T+val[1:nu+1])
        return dict(x=x.tolist(),proposal=(x+delta).tolist(),step=delta.tolist(),step_size=float(la.norm(dz)),
           linear=float(la.norm(resid)),raw=float(la.norm(full)),conditioned=float(la.norm(full@T)),kkt=float(kkt),
           penalty=penalty,tracecost=trace,status=str(sol.status),cost=float(b@y),dual=y.tolist(),solve_time=float(sol.solve_time),
           bound=float(la.norm(J.T@y)),min_hi=float(np.linalg.eigvalsh(U).min())),U
    def advance(self,initial,allowed=(),gap=None,penalty=3.e-7,steps=8,rounds=23,batch=10,seeds=(),verbose=False,change=None,tol=2.e-10,high=None):
        M=self.M;env=self.env
        if gap is None:gap=env.lo
        t0=perf_counter();a=env.to_t(gap)
        top=env.to_t(high) if high is not None else 1.
        assert top>a
        z=(env.t>a+1.e-14)&(env.t<top-1.e-14)
        test=np.r_[a,env.t[z],top]
        table=np.concatenate([env.sp(a)[None],env.all[z],env.sp(top)[None]])
        table,DT,ET=self.normalized(test,table)
        extra=[env.to_t(i) for i in seeds if i>gap and env.to_t(i)<top]
        sub=np.array([env.to_t(z) for z in allowed])
        if len(sub):assert min(sub)>=-1.e-13 and max(sub)<a
        ids=np.unique(np.r_[sub,np.linspace(a,top,35),extra])
        x=np.array(initial,float)
        hist=[]
        for j in range(steps):
            for r in range(rounds):
                W=env.sp(ids)
                out,U=self.solve(W,x,penalty,change,ids=ids)
                q=np.array(out['dual'])
                Z=table@q
                if ET is not None:Z=Z+ET
                sp=make_interp_spline(test,Z,k=7)
                mine=[]
                for g in M.groups:mine+=critical(test,g,Z,sp)
                mine.sort()
                worst,t=mine[0]
                out.update(j=j,r=r,loc=env.to_h(t),worst=float(worst),n=len(W),elapsed=perf_counter()-t0)
                hist.append(out)
                if verbose:print(j,r,out['status'],len(W),'dz %.3g linear %.3g full %.3g dual %.3g worst %.3g KKT %.3g'%
                    (out['step_size'],out['linear'],out['raw'],out['cost'],worst,out['kkt']),flush=True)
                if worst>-tol or out['cost']<self.tol*.1 or r+1>=rounds:break
                more=[]
                for v,t in mine:
                    if v>=-tol:break
                    if min(abs(ids-t))>5e-10 and (not more or min(abs(w-t) for w in more)>5e-10):more.append(t)
                    if len(more)>=batch:break
                if not more:break
                ids=np.unique(np.r_[ids,more])
            dz=np.array(out['step'])
            print('%.1fs'%(perf_counter()-t0),j,len(W),r,'linear%.3g full%.3g kkt%.3g step%.3g eig%.3g worst%.3g'%
                (out['linear'],out['raw'],out['kkt'],out['step_size'],out['min_hi'],worst),np.round(x+dz,10),flush=True)
            x=x+dz
            if out['raw']<self.tol*30 and out['linear']<self.tol*30:break
            if out['step_size']<self.tol*2:break
        return dict(c=M.c,K=M.K,N=M.N,ext=M.ext.tolist(),gap=gap,allowed=list(allowed),initial=np.array(initial).tolist(),target=x.tolist(),
                     hist=hist,nodes=[env.to_h(r) for r in ids],t=ids.tolist(),U=U.tolist(),elapsed=perf_counter()-t0,order=M.mask.tolist())
def outpath(name,K,tag,j):
    f=root/'diagnostic'/'proximal'
    f.mkdir(exist_ok=True,parents=True)
    return f/f'{name}_{K}_{tag}_h{j}.json'
def run(names='G0A0,large',K=12,N=60,tag='A',fields='3',steps=6,penalty=.000006,n=1281,mp=352,power=.46,verbose=0,high=0):
    K,N,mp,n,steps,verbose=map(int,[K,N,mp,n,steps,verbose])
    power=float(power);penalty=float(penalty);high=float(high) or None
    for name in names.split(','):
        t0=perf_counter();c,h,u=spectrum(name)
        todo=[j for j in map(int,fields) if j<=len(h) and not outpath(name,K,tag,j).exists()]
        if not todo:continue
        env=Envelope(c,h[:2],h[2],K,N,mp,n)
        print('start',name,K,N,'%.1fs'%(perf_counter()-t0),'h',h[:7],'C',u,flush=True)
        for j in todo:
            p=Project(env,power)
            out=p.advance(u,allowed=h[2:j-1],gap=h[j-1],steps=steps,penalty=penalty,verbose=verbose,high=high)
            out.update(name=name,label=j,tag=tag,power=power,high=high)
            outpath(name,K,tag,j).write_text(json.dumps(out,allow_nan=False))
if __name__=='__main__':run(*sys.argv[1:])
