"""Fit a positive Gram tail, projecting out all linear variations of the
low data. This is a finite-mesh diagnostic. Signed-tail weights are used
only as an invertible preconditioner. Both of the Hermitian parity blocks
are PSD in the primal variables."""
from scan import *
from replay_gap import fits as seeds
import itertools as it
import time
class PSD:
    def __init__(self,B,q,n,K,e,reg=1e-10,cut=None,step=1.3,order=6,top=None,mode=None,hold=(),grid_weight=None):
        start=perf_counter()
        if cut is None:cut=settings(q['base'],n)
        if mode is None:mode='orb' if q['base'].startswith('G1') else 'rev'
        self.q=q;self.e=e;self.n=n;self.K=K;self.cut=cut;self.reg=reg
        self.b=b=B.restrict(Natural(B.c,e,e,e+1,K,B.full.N,True,True,H=B.full.H))
        self.D=d=Low(b,q,n,mode=mode)
        self.P=P=Tail(b,cut,step=step,order=order,top=top,grid_weight=grid_weight)
        self.h=h=P.h;nh=len(h)
        allkeys=[];self.split=[]
        labels=[]
        for im in [0,1]:
            lab=[(a,b) for a,b in it.combinations_with_replacement(range(1,e+1),2) if a!=b or not im]
            labels.append(lab)
            u,v=np.triu_indices(len(lab))
            from0=len(allkeys)
            allkeys.extend((lab[i],lab[j],im) for i,j in zip(u,v))
            self.split.append((slice(from0,len(allkeys)),u,v,len(lab)))
        self.labels=labels
        self.scale=np.array([1. if p1==p2 else np.sqrt(2.) for p1,p2,im in allkeys])
        self.mean=np.array([np.sqrt(.5*P.w)*float(p1==p2) for p1,p2,im in allkeys])
        self.blocks=[];self.idx=[];self.W=np.zeros((len(P.mask),len(P.mask)))
        for (I,A),t in zip(P.blocks,P.labels):
            ii=np.array([allkeys.index(a) for a in t])
            U,s,V=la.svd(A,full_matrices=False)
            den=np.hypot(s,reg)
            self.W[np.ix_(I,I)]=V/den[:,None]
            self.blocks.append((I,ii,np.ascontiguousarray((U*(s/den)).T)))
            self.idx+=list(ii)
        assert sorted(self.idx)==list(range(len(self.mean)))
        self.use=use=np.flatnonzero(~np.isin(d.active,hold))
        self.verify=la.norm(self.forward(self.mean)-self.W@P.T[0])
        self.dims=nh,len(allkeys),len(self.W),len(use)
        self.setdata()
        self.init=perf_counter()-start
    def setdata(self):
        D=self.D;P=self.P
        D.T=np.zeros_like(P.T)
        D.curr=None
        y,J=D.raw(D.y[D.active],True)
        self.right=self.W@y
        self.J=self.W@J[:,self.use]
        col=la.norm(self.J,axis=0)
        U,s,V=la.svd(self.J/col,full_matrices=False)
        valid=s>s[0]*2.e-13
        self.Q=U[:,valid]
        self.inv=((V[valid].T/col[:,None])/s[valid])@self.Q.T
    def proj(self,y):return y-self.Q@(self.Q.T@y)
    def forward(self,x):
        r=np.empty(len(self.W))
        for I,j,W in self.blocks:r[I]=W@x[j].ravel()
        return r
    def adjoint(self,r):
        x=np.empty_like(self.mean)
        for I,j,W in self.blocks:x[j]=(W.T@r[I]).reshape(len(j),-1)
        return x
    def tomat(self,x):
        t=(x/self.scale[:,None]).T
        data=[]
        for ix,u,v,k in self.split:
            A=np.zeros((len(t),k,k));A[:,u,v]=A[:,v,u]=t[:,ix];data.append(A)
        return data
    def tovec(self,X):
        a=np.empty_like(self.mean)
        for A,(ix,u,v,k) in zip(X,self.split):a[ix]=A[:,u,v].T
        return a*self.scale[:,None]
    def positive(self,x):
        y=[]
        for F in self.tomat(x):
            if F.shape[1]==1:y.append(np.maximum(F,0.))
            else:
                e,v=np.linalg.eigh(F)
                y.append((v*np.maximum(e[:,None],0.))@v.transpose(0,2,1))
        return self.tovec(y)
    def iterate(self,steps=4000,lmb=0.,x0=None,verbose=False,track=(),use_moment=True):
        t0=perf_counter()
        ref=self.mean
        X=ref.copy() if x0 is None else x0.copy()
        q0=1.;V=X.copy()
        log=[]
        for j in range(steps+1):
            R=self.right+self.forward(V)
            rr=self.proj(R)
            G=self.adjoint(rr)
            F=self.positive((V-G+lmb*ref)/(1.+lmb))
            if j in track or j==steps:
                delta=-self.inv@R
                Y=self.W.T@rr
                pos=self.positive(-G)
                pn=la.norm(pos);objective=self.right@rr
                z=dict(step=j,loss=la.norm(rr),mass=la.norm(V-ref),disp=delta.tolist(),dy=la.norm(delta),
                       neg=pn,minimum_norm=float(objective/pn) if pn>0 else None,rhs=float(objective),
                       maxchange=la.norm(F-X),elapsed=perf_counter()-t0)
                if verbose:print(j,'err%.4g norm%.4g delta%.3g max%.4g minnorm%.3g'%(z['loss'],z['mass'],z['dy'],max(abs(delta)),z['minimum_norm'] or 1e99),
                                    np.round(delta[:4],10),'%.2fs'%z['elapsed'],flush=True)
                log.append(z)
            if j==steps:break
            q1=.5+.5*np.sqrt(1.+4*q0*q0)
            if not use_moment or np.sum((V-F)*(F-X))>0.:q1=q0=1.
            V=F+((q0-1)/q1)*(F-X);q0=q1;X=F
        return F,Y,log
def run(name,e=2,K=24,n=10,reg=1e-10,steps=3000,out='psd',order=5,step=1.5,cut=None,verbose=True):
    qs=seeds(n=n if n in [8,10,12] else 10) if n<=12 else seeds(pattern='fuse*',n=n)
    q=qs[name]
    if name=='G1A0':
        q=dict(q,v=[1.2,3.,3.2,4.,5.,7.2,8.,9.2,10.,10.2][:min(q['n'],10)]+q['v'][min(q['n'],10):])
    if cut is None and n>12:cut=q['cut']
    S=PSD(Bank(name),q,n,K,e,reg=reg,step=step,order=order,cut=cut)
    print(name,e,K,n,reg,S.dims,'init %.3g check%.2g'%(S.init,S.verify),flush=True)
    F,Y,log=S.iterate(steps=steps,verbose=verbose,track=[0,5,20,50,100,200,500,1000,2000,5000,10000,20000])
    path=work/'psd';path.mkdir(exist_ok=True)
    tag=f'{out}_{Path(name).stem}_e{e}_k{K}_n{n}'
    np.savez(path/(tag+'.npz'),q=json.dumps(q),W=S.W,labels=json.dumps(S.labels),w=S.P.w,h=S.h,
        Re=S.tomat(F)[0],Im=S.tomat(F)[1],dual=Y,log=json.dumps(log))
    record=dict(base=name,e=e,K=K,n=n,c=q['c'],reg=reg,steps=steps,cut=S.cut,log=log,file=tag)
    saverec(out,record)
    print('final',name,e,K,n,log[-1]['loss'],log[-1]['minimum_norm'],log[-1]['elapsed'],flush=True)
if __name__=='__main__':
    for name in sys.argv[1].split(','):
        run(name,*[t(s) for t,s in zip([int,int,int,float,int,str,int,float,float],sys.argv[2:])])

