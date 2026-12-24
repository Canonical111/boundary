"""Independent five-dimensional c, h1, h2, h3, h4 chart. All other
retained h and parity-compatible OPE coordinates are also variables.
The fold charts use h1 only to label the initial neighborhood.
"""
from matched_profile import *
from challenge4 import ladder_row,sub,cutoff
from bend import predict
from light_charge import trim
four_spec=(4,22,78,608,53.)
four_step=np.array([.00031,.00031,.00039,.00048,.000011])
cases={'test':1.15,'near':1.1481,'far':1.153,'ctrl':'orb'}
def refdata(case):
    if case in cases:
        c=cases[case]
        return readrows(fits/('washed'+sub(c)+'.jsonl'))[-1]
    if case=='turn':
        qs=[q for q in readrows(fits/'bend.jsonl') if q['v'][0]>=1.58]
        return predict(1.60528,extra=qs,num=7,deg=6)
    if case.startswith('h'):
        h=int(case[1:])/1.e4
        return next(q for q in readrows(fits/'bend.jsonl') if abs(q['v'][0]-h)<1.e-7)
    raise ValueError(case)
def config(case):
    q=refdata(case)
    p=np.r_[np.round(q['v'][:4],5)+np.array([.0000037,-.0000013,.0000049,-.0000023]),q['c']+.0000011]
    return dict(center=p,settings=four_spec,step=four_step)
def create(case,degree=3,part=0,procs=1):
    generate('joint4_'+case,degree,part,procs,**config(case))
def chart4(case,degree):
    return Table('joint4_'+case,degree,**config(case))
def threshold(case,n):
    if n>16:
        from profile_high import gap
        return gap(cases[case],n)
    if case in cases:return cutoff(cases[case],n)
    q=refdata(case)
    return max(q['v'][:n])+(.44 if n==10 else .20)
if __name__=='__main__' and sys.argv[1]=='generate':
    for case in sys.argv[2].split(','):create(case,*map(int,sys.argv[3:]))

from bring import lift
from c4diff import summarize
def restrict3(T):
    """Match exactly the kernels, normalization, N and all h nodes."""
    import copy
    z=copy.copy(T)
    use=np.array([0,1,2,4]);ok=np.flatnonzero(T.ix[:,3]==0)
    z.ix=T.ix[ok][:,use].copy()
    z.points=T.points[ok][:,use].copy()
    z.step=T.step[use].copy()
    z.u=T.u[use].copy();z.coords=T.coords[ok][:,use].copy()
    z.inv=np.linalg.inv(rotation(z.points[:,None,:],z.ix))
    z.dex=np.maximum(0,z.ix[:,None,:]-np.eye(4,dtype=int))
    z.spec=(3,*T.spec[1:])
    a=T.m;z.m=m=Natural(a.c,3,3,4,a.K,a.N,True,True,H=a.H)
    ids=[a.recs.index(t) for t in m.recs]
    z.ref=T.ref[[list(map(tuple,a.refx)).index(tuple(r)) for r in m.refx]]
    z.coef=T.coef[:,ids]
    z.data=T.data[ok[:,None],:,np.asarray(ids)[None,:],:].transpose(0,2,1,3).copy()
    return z
def initial(case,n):
    if n<=10:
        q=refdata(case)
        return trim(dict(q,base=case,sign=[1]*q['n']),n)
    c=cases[case]
    if n>16:
        from profile_high import model
        q=model(c,3,n)
        assert q['n']==n, f"Only {q['n']} measured positions"
        return q
    return trim(dict(baseline('starts/a'+Path(key_c(c)).name),base=case),n)
def begin(T,case,n,K,nh=136,cut=None,kind='sym',low=None,init_reg=None):
    t=perf_counter();b=initial(case,n) if low is None else low
    # All higher four-probe coefficients are estimated afresh.
    if b['e']<T.m.e:
        assert b['e']==T.m.e-1
        b=lift(b,T.m.e)
    if cut is None:cut=threshold(case,n)
    A=Coupled(T,n,K,'rev',cut=cut,nh=nh,kind=kind,seeddata=b,amp=0,jitter=0,upper=0)
    A.box=T.step.copy()
    m=A.m
    x=fitted(A,b)
    if m.e>=4 and init_reg!=0:
        A.eps=init_reg if init_reg is not None else (1.e-6 if n<=16 else 1.e-10)
        A.cache=None
        G=A.grams[0]
        counts=np.array([m.words[i].count(m.e) for i in G.iw])
        for cnt in [1,2]:
            ii=np.array([j for j,i in enumerate(A.active) if m.n<=i<m.nx and m.zerokeys[i-n][1]==m.e and int(m.zerokeys[i-n][0]==m.e)==cnt-1])
            x[ii]=0.
            J=A.ev(x,True)
            rows=counts==cnt
            L=J[rows][:,ii];d=A.r[rows]
            inc=la.lstsq(L,-d,cond=1e-10)[0]
            x[ii]=np.clip(inc,-11.,11.)
    print('start',case,m.e,n,K,T.degree,'params',len(x),'dt%.3g'%(perf_counter()-t),flush=True)
    return A,x
def perpendicular(L,i):
    cols=np.flatnonzero(np.arange(L.shape[1])!=i)
    d=L[:,i];A=L[:,cols];n=la.norm(A,axis=0)
    du=la.lstsq(A/n,-d,cond=2.e-13)[0]/n
    direction=np.ones(L.shape[1]);direction[cols]=du
    return direction,la.norm(L@direction)
def info(A,x,k):
    J=A.ev(x,True)
    y=A.r.copy()
    d,t=perpendicular(J,k)
    z=summarize(A,x)
    v=J@d
    return d,dict(z,axis=float(x[k]),axis_n=k,alpha=float(t),
           axis_gradient=float((v@y)/la.norm(y)),axis_slope=d[np.r_[0:A.n,len(d)-1]].tolist())
def variable(T,case,n,K,tag=None,nh=135,cut=None,steps=60,eps=(1e-6,1e-8,1e-10,1e-11),axes='profile',
          shifts=(-8.,-3.,3.,8.),jitter=.0,window=1.30,seed=9407):
    A,x0=begin(T,case,n,K,nh,cut)
    k=0 if case=='turn' or axes=='h1' else len(x0)-1
    scale=1.e-4 if k==0 else 1.e-6
    m=A.m;degree=T.degree;t=perf_counter()
    if tag is None:tag='jointc4_'+case
    def solve(x,at,free,ep,prior):
        hold=[] if free else [A.active[k]]
        x,q=A.solve(ep,x,hold=hold,steps=steps,window=window)
        d,a=info(A,x,k)
        q.update(case=case,shift=at,jitter=jitter,axis=axes,free=free,obs=a,nh=nh,seed=seed,prior=prior)
        print(case,m.e,n,K,'free' if free else 'axis',at,ep,'h1%.11f c%.13f cost%.8g Jc%.4g Jax%.4g dc%.4g it%d bound%d sec%.2f'%(
            x[0],x[-1],q['cost'],q['profile'],a['alpha'],a['naive_dc'],q['steps'],sum(abs(np.array(q['active']))),perf_counter()-t),flush=True)
        saverec(tag,q)
        return x,d
    x=x0.copy()
    for ep in eps:x,d=solve(x,0.,False,ep,'center')
    if axes=='center':return A,x
    for at in shifts:
        y=x+d*at*scale
        if jitter:
            rng=np.random.default_rng(seed)
            y[m.e:n]+=rng.normal(size=n-m.e)*.003
            y[n:-1]+=jitter*rng.normal(size=len(y)-n-1)
            y[:m.e]+=rng.normal(size=m.e)*.000017
        y[k]=x[k]+at*scale
        if axes=='free':
            for ep in eps:y,tan=solve(y,at,True,ep,'moving')
        else:
            for ep in eps[1:]:y,tan=solve(y,at,False,ep,'profile')
            if axes=='both':y,tan=solve(y,at,True,ep,'release')
    return A,x
def batch(case,degree,es,ns,K,axes='center',output=None,ep='1e-6,1e-8,1e-10,1e-11',shifts='-7,-3,3,7',nh=135,jitter=0.,gap=None):
    if case=='turn' and shifts=='-7,-3,3,7':shifts='-3,-1.5,1.5,3'
    T=chart4(case,degree)
    for e in map(int,es.split(',')):
        Z=T if e==4 else restrict3(T)
        for n in map(int,ns.split(',')):
            variable(Z,case,n,K,tag=output,axes=axes,eps=tuple(map(float,ep.split(','))),
               shifts=tuple(map(float,shifts.split(','))),nh=nh,jitter=jitter,cut=gap)
if __name__=='__main__' and sys.argv[1]=='run':
    batch(*[t(s) for t,s in zip([str,int,str,str,int,str,str,str,str,int,float,float],sys.argv[2:])])

