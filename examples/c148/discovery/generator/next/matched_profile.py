"""Equal-information local identifiability test.
Use the inferred three-state tensor and the observed PSD maxima. In
particular, ignore all known exact weights and all internal symmetries.
The only symmetry imposed is reflection. A projected derivative is a
sensitivity in this norm and cannot serve as a statistical error bar.
"""
from scratch_fit import *

def inferred(case,n):
    data=readrows(fits/('infer'+case+'.jsonl'))
    q=min(data,key=lambda d:d['stat'][-1][0])['mesh']
    ex,s=groups(q)
    if n-3>len(ex):raise ValueError(n)
    return highmodel(q['initial'],ex[:n-3])
def check_J(J,n):
    d=J[:,-1];A=J[:,:-1]
    def norm(k):
        a=A[:,k:]
        D=a/np.maximum(la.norm(a,axis=0),1e-40)
        du,_,r,_=la.lstsq(D,-d,cond=2.e-13)
        return float(la.norm(d+D@du))
    return {str(k):norm(k) for k in set([0,1,2,3,n])}
def fitted(A,q):
    src,v=Natural.load(q)
    y=A.m.pack(A.m.from_model(src,v))
    return np.r_[y,q['c']][A.active].copy()
def execute(T,n,tag,K=24,gap=.25,fixed=False,nh=148,seed=617,amp=.02,reg=1.e-11,window=1.42,steps=74,starts=(-10.,10.)):
    t0=perf_counter();case=T.case
    seeddata=inferred(case,n);cut=round(float(seeddata['v'][n-1]),1)+gap
    kw=dict(seeddata=seeddata,seed=seed,amp=amp)
    A=Coupled(T,n,K,'rev',cut,nh,'sym',**kw)
    save='match_'+case+'_'+tag
    def report(x,q,at,fix):
        q.update(tag=tag,nh=nh,seed=seed,amp=amp,gap=gap,fix=fix,offset=at,psens=check_J(A.ev(x,True),n))
        print(case,n,K,reg,gap,fix,at,'c%.12f loss%.8g profile%.4g bound%d steps%d t%.1f'%(
            q['c'],q['cost'],q['profile'],sum(np.abs(q['active'])),q['steps'],perf_counter()-t0),
            ['%.3g'%q['psens'][k] for k in ('1','3',str(n))],flush=True)
        saverec(save,q)
    def path(x,hold,eps):
        for ep in eps:x,q=A.solve(ep,x,hold=hold,steps=steps,window=window)
        return x,q
    if not fixed:
        for at in starts:
            _,_,ini,_,_=commonseed(T,n,K,'rev',start=at*1.e-6,**kw)
            x,q=path(ini[A.active],[],[ep for ep in (1.e-5,1.e-7,1.e-9,1.e-10) if ep>reg]+[reg])
            report(x,q,at,False)
        return
    # Hold the displaced c and re-optimize all h's and OPE coordinates.
    # Carry the previous solution as an initial guess in each direction.
    x=A.y[A.active].copy();x[-1]=T.u[-1]-3e-6
    x,q=path(x,[A.m.nx],[ep for ep in (1.e-5,1.e-7,1.e-9,1.e-10) if ep>reg]+[reg])
    report(x,q,-3.,True)
    xc=x.copy();qc=q
    for direction in [-1,1]:
        x=xc.copy();q=qc
        for delta in [.15,1.,3.,7.,10.]:
            at=-3.+delta*direction;c=T.u[-1]+at*1.e-6
            # Linear continuation from the local h tangent. Freshly
            # solve for all free entries at the new point.
            x[:n]+=np.array(q['slope'])*(c-x[-1]);x[-1]=c
            x,q=path(x,[A.m.nx],[ep for ep in (1.e-8,1.e-10) if ep>reg]+[reg])
            report(x,q,at,True)
def scan(case,tag='base',nlist='10,8,6,4,3',gaps='.25',fixed=0,degree=4,K=24,ep=1.e-11):
    T=Table(case,degree)
    for n in map(int,nlist.split(',')):
        for gap in map(float,gaps.split(',')):
            execute(T,n,tag,K=K,gap=gap,fixed=bool(fixed),reg=ep)
if __name__=='__main__':
    scan(*[t(s) for t,s in zip([str,str,str,str,int,int,int,float],sys.argv[1:])])

