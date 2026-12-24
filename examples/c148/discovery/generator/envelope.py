"""Adaptive positive-matrix separation on a compactified h interval.
Interpolate to locate all extrema, then test the resulting functional
independently using high precision polynomials (bernstein.py).
"""
from bernstein import *
from scipy.interpolate import make_interp_spline
from scipy.optimize import minimize_scalar
def infinite(M):
    # Leading coefficient of Laguerre at order 2K-1 after division
    # by the common exponential and by h^(2K-1).
    m=M.m;o=M.ord;k=M.iw
    A=2.*M.ext[m.word].sum(axis=1)-6*m.d
    a=np.maximum(1.,A)
    y=np.ones(len(a))
    for j in range(1,m.L):
        y*=(-2*np.pi)/np.sqrt(j*(a+j-1))
    s=np.where(o==m.L-1,y[k]/M.scale[k,o],0.)
    return M.highblk(s[None],-s[None])[0]
def grid_1(a,rate,n,limit):
    tf=(limit-a)/(limit-a+rate)
    t=np.arange(0,int(np.floor(n*tf))+1)/n
    h=a+rate*t/(1-t)
    return t,h
def critical(u,group,Z,sp):
    T=Z[:,group[:,None],group]
    eig=np.linalg.eigvalsh(T)[:,0]
    cand=np.flatnonzero((eig<=np.r_[np.inf,eig[:-1]])&(eig<=np.r_[eig[1:],np.inf]))
    def cost(x):
        a=sp(x)
        return float(np.linalg.eigvalsh(a[group[:,None],group])[0])
    out=[]
    for j in cand:
        if j==0 or j+1==len(T):
            out.append((float(eig[j]),u[j]));continue
        res=minimize_scalar(cost,method='bounded',bounds=(u[j-1],u[j+1]),options={'xatol':8.e-14})
        out.append((res.fun,float(res.x)) if res.fun<eig[j] else (float(eig[j]),float(u[j])))
    return out
class Envelope:
    def __init__(self,c,h,lo,K=10,N=53,mp=352,n=1450,limit=668.,rate=17.,sign=None,backend=None):
        self.lo=lo;self.rate=rate
        t,x=grid_1(lo,rate,n,limit)
        M=MatrixGrid(c,h,x,K,N,mp=mp,sign=sign,backend=backend)
        self.M=M
        self.jac=M.check()
        self.t=np.r_[t,1.]
        inf=infinite(M)
        self.all=np.concatenate([M.unit,gram_scale(inf)[0][None]])
        # The table is used for optimization only. Endpoint t=1 is exact
        # for the leading degree of the truncated recurrence.
        self.sp=make_interp_spline(self.t,self.all,k=7)
        self.H=M.H;self.unit=M.unit;self.d=M.scale_hi;self.grid=x
    def to_t(self,h):
        return (h-self.lo)/(h-self.lo+self.rate)
    def to_h(self,t):
        return float(self.lo+self.rate*t/(1.-t)) if t<1. else None
    def solve(self,gap,*,power=.32,tol=1.e-10,rounds=23,batch=11,verbose=True,seeds=(),source='unknown',x=None,
              tight=True,finish=.18,min_t=1.e-10,side=None,allowed=(),bands=()):
        M=self.M
        M.unit=self.unit;M.H=self.H;M.scale_hi=self.d;M.grid=self.grid
        M.scales(source,x,power)
        ta=self.to_t(gap)
        assert ta>=-1.e-12
        isolated=np.asarray(allowed,dtype=float)
        if len(isolated):
            if np.min(isolated)<self.lo-1e-12 or np.max(isolated)>=gap:
                raise ValueError('isolated levels must be covered by the table below the start of the continuum')
            exact=self.sp(self.to_t(isolated))
        z=self.t>ta+1.e-13
        test=np.r_[ta,self.t[z]]
        table=np.concatenate([self.sp(ta)[None],self.all[z]])
        collect=np.array([self.to_t(s) for s in seeds])
        ids=np.unique(np.r_[np.linspace(ta,1.,35),collect[collect>=ta]])
        windows=[]
        for a,b in bands:
            if not self.lo-1e-13<=a<b<gap:raise ValueError((self.lo,a,b,gap))
            u,v=self.to_t(float(a)),self.to_t(float(b))
            ids=np.unique(np.r_[ids,np.linspace(u,v,6)])
            tt=np.linspace(u,v,max(16,int(np.ceil((v-u)*len(self.t)))+1))
            windows.append((tt,self.sp(tt)))
        step0=perf_counter();steps=[];best=-np.inf
        for j in range(rounds):
            M.unit=self.sp(ids)
            if len(isolated):M.unit=np.concatenate([M.unit,exact])
            y,t,sec,status=M.propose(np.arange(len(M.unit)),tol,side=side)
            Z=table@y
            sp=make_interp_spline(test,Z,k=7)
            points0=[]
            for g in M.groups:points0+=critical(test,g,Z,sp)
            for tt,W in windows:
                U=W@y
                spline=make_interp_spline(tt,U,k=7)
                for g in M.groups:points0+=critical(tt,g,U,spline)
            points0.sort()
            val,worst=points0[0]
            vx,lx,eig=M.evaluate(y)
            if side is not None:vx,lx=side.modified(M,y)
            current=min(vx,lx,eig.min())
            val=min(current,val)
            if val>best:
                best=val;f=y.copy();bestj=j
                meta={} if side is None else side.details()
            if verbose:print('step',j,'n',len(ids),status,'%.2fs %.5g (%.5g) worst %.4g'% (sec,t,current,val),
                               'at',self.to_h(worst),flush=True)
            steps.append(dict(n=len(ids),status=status,t=float(t),current=float(current),margin=float(val),
                worst=self.to_h(worst),seconds=sec,vacuum=vx,low=lx if M.LS else None))
            if t<min_t or val>max(finish*t,min_t) and not tight:break
            more=[]
            for v,w in points0:
                if v>=t-max(2.e-5*abs(t),tol*2):continue
                if np.min(abs(w-ids))>1.e-8 and (not more or min(abs(w-s) for s in more)>1.e-8):more.append(w)
                if len(more)>=batch:break
            if not more:break
            ids=np.unique(np.r_[ids,more])
        M.unit=self.unit
        proj={} if getattr(M,'projection',None) is None else dict(projection=np.asarray(M.projection,float).tolist())
        if bands:proj['bands']=[list(map(float,ab)) for ab in bands]
        return dict(**proj,c=M.c,ext=M.ext.tolist(),K=M.K,N=M.N,bits=M.mp,n=len(self.t),gap=float(gap),power=power,source=source,
                  margin=best,round=bestj,dual=f.tolist(),allowed=isolated.tolist(),**meta,time=perf_counter()-step0,steps=steps,order=M.mask.tolist(),
                  nodes=[self.to_h(q) for q in ids],rate=self.rate,first=self.lo,limit=self.grid[-1])
def dest(name,K,tag):
    folder=root/'diagnostic'/'envelope';folder.mkdir(exist_ok=True,parents=True)
    return folder/f'{name}_{K}_{tag}.jsonl'
def readall(name,K,tag='A'):
    f=dest(name,K,tag)
    return list(map(json.loads,open(f))) if f.exists() else []
def run(ids='10',K=10,N=54,tag='A',deltas='.005,.015,.05',n=1501,mp=352,higher=0,verbose=0):
    K,N,n,mp,higher,verbose=map(int,[K,N,n,mp,higher,verbose])
    t0=perf_counter()
    for i in map(int,ids):
        name,c,h,lo=DEFAULTS[i];file=dest(name,K,tag)
        existing={q['offset'] for q in readall(name,K,tag)}
        D=[v for v in map(float,deltas.split(',')) if v not in existing]
        if not D:continue
        env=Envelope(c,h,lo+min(0.,min(D)),K,N,mp,n)
        print('prepared %.1fs'%(perf_counter()-t0),name,c,h,K,env.jac,flush=True)
        for t in D:
            u=env.solve(lo+t,verbose=bool(verbose),tight=False,min_t=1.e-10,finish=.14)
            u.update(name=name,offset=t,control_start=lo,tag=tag)
            print('%s %.8f margin %.4g final %.4g n%d t%.1f'%(name,u['gap'],u['margin'],u['steps'][-1]['t'],len(u['steps']),u['time']),flush=True)
            if u['margin']>2.e-10:
                u['proof']=verify(u)
                if higher and u['proof']['positive']:u['higher']=verify(u,N=higher,bits=1232)
            with open(file,'a') as f:print(json.dumps(u,allow_nan=False),file=f)
if __name__=='__main__':run(*sys.argv[1:])
