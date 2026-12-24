from coverage import *
from natural import *
from scipy.optimize import minimize_scalar
def config(m,v,n,K,N,H,skip=(),imag=None):
    return Natural(m.c,m.k,m.e,n,K,N,imag=m.imag if imag is None else imag,dd=True,H=H,omit=skip)
def clean(m,v,H=None):
    y=m.pack(v)
    y[m.n:]=np.clip(y[m.n:],-4.8,4.8)
    if H is not None:y[:m.n]=np.minimum(y[:m.n],H-.0001)
    return m.unpack(y)
def enrich(m,v,add,H,K,N,rng,skip=(),mode='high',amp=.22,imag=None,perturb=0.):
    b=config(m,v,m.n+add,K,N,H,skip,imag)
    y=rng.normal(size=b.nx)*amp
    y[:m.n]=v[:m.n]
    low=min(np.max(v[:m.e])+.1,.9*H)
    lo=max(low,np.percentile(v[:m.n],70))
    if mode=='high':
        y[m.n:b.n]=np.sort(rng.uniform(lo,H,add))
    elif mode=='broad':
        y[m.n:b.n]=np.sort(rng.uniform(.15,H,add))
    elif mode=='hole':
        # Start each new level at a random point inside a large support gap.
        for j in range(m.n,b.n):
            cuts=np.sort(np.r_[low,y[:j][y[:j]>low],H])
            d=np.diff(cuts);i=rng.choice(len(d),p=d*d/(d@d))
            y[j]=cuts[i]+d[i]*rng.uniform(.24,.76)
    elif mode=='split':
        y[m.n:b.n]=np.clip(rng.choice(y[:m.n],add,replace=True)+rng.normal(size=add)*.3,.01,H-.001)
    else:raise ValueError(mode)
    y[:b.n]=np.minimum(y[:b.n],H-1e-4)
    x=b.from_model(m,v,defaults=b.unpack(y))
    x=clean(b,x,H)
    if perturb:
        y=b.pack(x)
        y[:b.n]=np.clip(y[:b.n]+rng.normal(size=b.n)*perturb,b.d+.003,H-.001)
        y[b.n:]+=rng.normal(size=b.nx-b.n)*perturb
        x=b.unpack(y)
    return b,x
def linearinfo(m,u):
    y=m.pack(u)
    e=m.array(y)[:m.k,:m.e,1:]
    s=np.linalg.norm(e,axis=(0,1))
    return dict(Xmax=float(max(abs(y[m.n:]))),xrms=np.mean(s**2)**.5,energy=s.tolist(),
               reach=np.linalg.norm(m.array(u)[:m.k,:m.k,3]))
def optimize(m,x,steps=250,slope=.1,guard=.55,cap=6.5,pri=.001,freeze=(),bound=None,soft=0.,full=False):
    if m.e==3:gr,lim=hold(m,x,guard)
    else:gr=None
    pars=priors(gr,cap,pri,soft)
    w=np.exp(-slope*np.arange(2*m.K))
    def bnd(lo,hi):
        lo[:m.n]=np.maximum(m.d+.005,min(.25,.55*np.min(x[:m.n])))
        hi[:m.e]=np.maximum(hi[:m.e],x[:m.e]+.3)
        if bound:bound(lo,hi)
    u,opt=m.ls(x,maxeval=steps,full=True,setbounds=bnd,weight=w,eps=3.e-7,priors=pars,freeze=freeze,tol=2e-11)
    return (u,opt) if full else u
def once(q,idx,add,K,steps=250,skip=('1323',),jitter=0.,N=34,mode=None,stage='A'):
    rng=np.random.default_rng([981143,idx,ord(stage)])
    orig,v=Natural.load(q)
    H=max(15.,min(24.,np.percentile(v[:orig.n],95)+3.6))
    if stage!='A':H=max(H,21.)
    choice=mode or ['high','broad','hole','split'][idx%4]
    b,x=enrich(orig,v,add,H,K,N,rng,skip,choice,amp=.16,perturb=jitter)
    tic=perf_counter()
    slope=[.06,.105,.15][idx%3] if stage=='A' else .083
    u,opt=optimize(b,x,steps,slope=slope,full=True)
    stats=measure(b,u,K=K+2,N=max(N+2,36))
    return dict(id=q['id']+stage+str(idx),parent=q['id'],init=x[:b.n].tolist(),Kstage=K,Nstage=N,**b.export(u),**linearinfo(b,u),
        cost=opt.cost,fit=b.stats(u)['rms'],nfev=opt.nfev,sec=perf_counter()-tic,stats=stats,slope=slope)
def run(w,ns,repeats):
    loc=root/'calibration'/'growth'/f'A{w}.jsonl'
    done={q['id'] for q in map(json.loads,open(loc))} if loc.exists() else set()
    ref=loadset('calibration/covered')
    fixed=['gap275g0','light584g0','light73g0','light1021g0','gap395g0']
    for group in ('light','gap'):
        Q=[q for q in ref if q['id'].startswith(group) and q['mode']==0 and q['maxcoeff']<80 and max(q['v'][:3])<5.4]
        fixed.extend(q['id'] for q in sorted(Q,key=lambda q:q['fit']) if q['id'] not in fixed and q['fit']<6e-4)
    source={q['id']:q for q in ref}
    t0=perf_counter()
    for j in range(w,len(fixed)*repeats,ns):
        name=fixed[j%len(fixed)]
        i=j//len(fixed)
        if i>=4 and fixed.index(name)>=5:continue
        if name+'A'+str(i) in done:continue
        q=source[name]
        r=once(q,i,add=[5,7,5,4,8,7,6,9,10,7,8,5][i%12],K=10+i%2,steps=325,N=34 if max(q['v'][:3])<4 else 36,
             jitter=[0.,.04,.015,.006][i%4])
        with open(loc,'a') as f:print(json.dumps(r,allow_nan=False),file=f,flush=True)
        print(j,len(fixed),r['id'],'%.2fs'%(perf_counter()-t0),np.round(r['v'][:3],5),r['fit'],r['stats']['1323'],r['Xmax'],flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
