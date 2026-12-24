"""Coupling search at approximate h1-h3, with no supplied OPE data.
Nonlinear positive Gram projection is used after a batch search in the
signed high response. The onset of the high sector is scanned rather
than placed using the next known external h."""
from unseeded_light import *
from scipy.optimize import least_squares
from pathlib import Path
from scan import fits
class Search:
    def __init__(self,T,K=22):
        self.T=T;self.B=B=AtCenter(T)
        m=self.m=Natural(T.u[-1],3,3,3,K,B.full.N,True,True,H=B.full.H)
        b=B.restrict(m)
        h=T.u[:3].copy()
        D,lab,ij=features(b,h,h)[0]
        self.active=a=np.array([i for k,i in m.keys.items() if len(k)==3])
        pos=np.array([[np.flatnonzero(a==m.keys[tuple(sorted([i,j,k]))])[0] for i,j in lab] for k in [1,2,3]])
        pairs,ii=np.unique(np.sort(pos[:,ij].transpose(0,2,1).reshape(-1,2),axis=1),axis=0,return_inverse=True)
        self.pairs=pairs
        A=np.zeros((D.shape[1],len(pairs)))
        for k,j in enumerate(ii.reshape(len(pos),-1)):A[:,j]+=D[k]
        x=np.zeros(m.nx);x[:3]=h
        self.x=x
        self.b=b.ev(m.unpack(x)).real.ravel()[m.mask[m.mask%2==0]//2]
        self.A=A
        self.gauge=np.array([np.prod(np.array(s)[m.indices[a-m.n]],axis=1) for s in it.product([-1,1],repeat=3)])
    def model(self,z):
        x=self.x.copy()
        x[self.active]=z
        return dict(**self.m.export(self.m.unpack(x)),sign=[1]*3,anti=[1]*3,base=self.T.case)
    def initialize(self,cut,reg=1.e-7,seed=5212,dx=1.5,order=6):
        self.cut=cut
        S=self.S=PSD(self.B,self.model(np.random.default_rng(seed).normal(size=10)),3,self.m.K,3,reg,
                       step=dx,order=order,cut=cut,mode='rev')
        self.r=S.W@self.b
        self.L=S.W@self.A
        self.tail=S.forward(S.mean)
        self.C=la.qr(np.column_stack([self.r+self.tail,self.L]),mode='r')[0][:len(self.pairs)+1]
    def features(self,z):
        a,b=self.pairs.T
        return z[a]*z[b]
    def jac(self,z):
        p=self.pairs
        D=np.zeros((len(p),len(z)));ii=np.arange(len(p))
        D[ii,p[:,0]]=z[p[:,1]]
        D[ii,p[:,1]]+=z[p[:,0]]
        return D
    def starts(self,count=54,seed=811304):
        rng=np.random.default_rng(seed)
        def fun(z):
            return self.C[:,0]+self.C[:,1:]@self.features(z)
        def deriv(z):
            return self.C[:,1:]@self.jac(z)
        group=[]
        for j in range(count):
            z=rng.normal(size=10)*rng.uniform(.5,3.8)
            res=least_squares(fun,z,jac=deriv,method='lm',max_nfev=100,x_scale='jac',xtol=5.e-13,ftol=1.e-13,gtol=1.e-12)
            u=res.x.copy()
            if max(abs(u))>16.:continue
            val=la.norm(res.fun)
            ix=next((i for i,(r,f,n) in enumerate(group) if la.norm(f-self.gauge*u,axis=1).min()<.012),None)
            if ix is not None:
                r,f,n=group[ix]
                group[ix]=(val,u,n+1) if val<r else (r,f,n+1)
            else:group.append((val,u,1))
        return sorted(group,key=lambda t:t[0])
    def positivefit(self,z,F=None,loops=18,steps=110,verbose=False):
        S=self.S
        records=[]
        for j in range(loops):
            S.right=self.r+self.L@self.features(z)
            S.J=self.L@self.jac(z)
            col=np.maximum(la.norm(S.J,axis=0),1.e-20)
            U,s,V=la.svd(S.J/col,full_matrices=False)
            k=s>s[0]*2.e-12
            S.Q=U[:,k]
            S.inv=((V[k].T/col[:,None])/s[k])@S.Q.T
            F,_,hist=S.iterate(steps=steps,x0=F)
            high=S.forward(F)
            # Nonlinear low refit conditional on the updated positive tail
            def fun(t):return self.r+high+self.L@self.features(t)
            est=least_squares(fun,z,jac=lambda t:self.L@self.jac(t),method='lm',x_scale='jac',max_nfev=48,
                   xtol=2.e-12,ftol=2.e-11,gtol=2.e-12)
            err=la.norm(est.fun);change=la.norm(est.x-z)
            records.append([err,change,hist[-1]['loss']])
            if verbose:print(j,err,change,hist[-1]['loss'],np.round(est.x,3),flush=True)
            z=est.x
        return z,F,records
def run(case,degree,K,gaps,out,reg=1.e-8,starts=72,positive=0,loops=14,steps=96):
    t0=perf_counter();T=Table(case,degree)
    P=Search(T,K)
    for gap in gaps:
        cut=round(T.u[2],1)+gap
        P.initialize(cut,reg)
        records=P.starts(starts)
        print(case,cut,len(records),'%.2fs'%(perf_counter()-t0),flush=True)
        for i,(score,z,count) in enumerate(records[:max(5,positive)]):
            q=P.model(z)
            r=dict(q,cut=cut,count=count,init=z.tolist(),score=score,rank=i,reg=reg,gap=gap)
            msg=''
            if i<positive:
                v,F,h=P.positivefit(z,loops=loops,steps=steps)
                msg=' -> %.5g %s'%(h[-1][0],np.round(v,3))
                X=packed_from_mesh(P.S,F,merge=.19,minmass=.00008,overlap=.94)
                trial=compress_all(X,17,17.,1.4)
                y=P.S.D.y.copy();y[P.active]=v
                u=store_solution(P.S,trial,y)
                u.update(initial=P.model(v),cut=cut,ep=reg,phase=0)
                r.update(positive=v.tolist(),stat=h,mesh=u)
            print('%.4g x%d'%(score,count),np.round(z,3),msg,flush=True)
            saverec(out,r)
if __name__=='__main__':
    a=sys.argv
    for case in a[1].split(','):
        run(case,int(a[2]),int(a[3]),list(map(float,a[4].split(','))),a[5],*[t(s) for t,s in zip([float,int,int,int,int],a[6:])])

