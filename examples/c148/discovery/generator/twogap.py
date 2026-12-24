"""Explore the boundary of the relaxed two-field cone, including the
common low Gram matrix. All c,h choices are logged. This finite numerical
experiment is independent of the nonlinear optimization code.
"""
from conegrid import *
from pathlib import Path
DEFAULTS=[
    ('large',8/7,[4.,8.],10.),
    ('branch',1.135,[1.89350974,3.01471809],4.67757612),
    ('current',8/7,[3.,4.],5.),
    ('orbit',8/7,[1.2,3.],3.2)]
class Gap:
    def __init__(self,c,h,start=0.,K=8,N=38,n=1400,step=.005,mp=0,sign=None,extra=(),high=82.,far=627.,logn=100):
        self.start=start=max(float(start),max(h)+.0001)
        end=start+step*n
        A=np.linspace(start,end,n+1)
        B=np.linspace(end,high,427)
        C=np.geomspace(high,far,logn)
        self.mesh=grid=np.unique(np.r_[A,B,C,extra])
        self.M=m=MatrixGrid(c,h,grid,K,N,sign,mp=mp)
        m.check()
        self.all=m.H,m.grid,m.unit,m.scale_hi
        self.n=n;self.step=step;self.K=K;self.N=N;self.mp=mp
        self.c=c;self.h=list(h)
    def at(self,g,opts=None,save=True):
        j=np.searchsorted(self.mesh,g-1.e-10)
        m=self.M
        m.H,m.grid,m.unit,m.scale_hi=[v[j:] for v in self.all]
        result=m.sweep(**(opts or {}))
        if save and hasattr(m,'primal'):
            low,high=m.primal
            r=np.linalg.eigvalsh(low)
            result.update(rank_evals=r.tolist(),low=low.tolist(),ids=m.ids[:len(high)].tolist(),high=high.tolist(),powers=high[:,0,0].tolist())
        result['order']=m.mask.tolist()
        return result
    def series(self,probes=(),opts=None):
        for g in probes:yield self.at(float(g),opts)
def file(name,K=8,tag='A'):
    base=root/'diagnostic'/'twogap';base.mkdir(exist_ok=True)
    return base/f'{name}_{K}_{tag}.jsonl'
def read(name,K=8,tag='A'):
    f=file(name,K,tag)
    return list(map(json.loads,open(f))) if f.exists() else []
def run(ids='0123',K=7,N=36,n=1600,tag='A',mp=0):
    K,N,n,mp=map(int,[K,N,n,mp])
    for ii in map(int,ids):
        name,c,h,init=DEFAULTS[ii]
        dt=perf_counter()
        delta=[0.,.005,.015,.05,.1,.2,.4,.7]
        done=read(name,K,tag)
        existing={q['offset'] for q in done}
        if existing.issuperset(delta):continue
        support=np.arange(3.,46.,1.) if name in ('large','current') else []
        # At known weights include the rest of the comparison grid only
        # as additional allowed (arbitrary strength) support.
        mesh=Gap(c,h,init,K,N,n,step=min(.005,6./n),mp=mp,extra=support)
        for t in delta:
            if t in existing:continue
            u=mesh.at(init+t,dict(rounds=19,tol=4.e-10,batch=10))
            if u.get('rank_evals'):
                e=u['rank_evals']
                ratio=e[-2]/max(1.e-30,e[-1])
            else:ratio=-1.
            u.update(name=name,offset=t,control_start=init,step=mesh.step,nsample=n,extra=list(support),tag=tag)
            with open(file(name,K,tag),'a') as f:print(json.dumps(u,allow_nan=False),file=f)
            print('%.1fs'%(perf_counter()-dt),name,K,'%.8f'%u['gap'],'margin %.4g final %.4g r%d ratio%.3g'%(u['margin'],u['steps'][-1]['t'],len(u['steps']),ratio),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
