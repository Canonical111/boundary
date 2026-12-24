"""Blind, post-calibration search with one or two generators, both heavy.
The gap hierarchy and rank distribution intentionally favor small counts.
All trial energies and couplings are real variables in broad intervals.
Choices here were made with the general scale of the target in mind.
"""
from sparsepair import *
from budget import density,diagnostics
from sparsego import record
from mpkern import Precise
from safechart import precise_fit
LSEED=261249
def make(c,num,batch=0,reps=10,seed=LSEED,k=None):
    rng=np.random.default_rng([seed,batch,num])
    u=qmc.Sobol(19,scramble=True,seed=seed+157*batch).random_base2(reps)[num]
    h1=2.15+3.45*u[0]
    h2=h1+.72+u[1]*min(4.5,9.3-h1)
    if u[2]<.43:h2=h1+.53+(min(9.1,2.52*h1)-h1-.53)*u[1]
    if k is None:k=1+int(u[3]>.47)
    H=23.2+8.6*u[4]
    K=8+int(4*u[5])
    N=30+2*(K-8)+int(h2>6.0)+int(h2>8.)
    n=K+int(rng.integers(0,7))+(k-1)*3
    g=.085+.33*u[6]
    mu=g*g*cardy.count(c,1.,np.sqrt(h2-(c-1)/24),np.sqrt(H-(c-1)/24))
    raw=rng.poisson(mu)+2
    countdraw=u[7]<.50
    if countdraw:n=int(np.clip(raw,K-2,25))
    m=Natural(c,k,2,n,K,N,True,True,H=H)
    sign=np.ones(n,dtype=int);anti=sign.copy()
    # A reversal sector. A negative label denotes imaginary C_12m.
    if u[8]>.19:
        anti[2:]=rng.choice([-1,1],p=[.12+.32*u[9],.88-.32*u[9]],size=n-2)
        if u[10]<.78:anti[2]=1
    x=rng.normal(size=m.nx)*(.96+2.65*u[11])
    al=.79+u[12]*.18;am=.69+u[13]*.28
    lo=np.full(n,h2+.07+u[14]*min(2.66,.44*h2))
    if u[16]<.50:lo[3:]+=1.92*u[15]
    if np.any(anti<0) and u[16]>.19:lo[anti<0]+=min(4.,.55*h1)*u[15]
    lo[:2]=h1*al,max(h1+.125,h2*am)
    hi=np.full(n,H)
    hi[:2]=min(lo[1]-.02,h1+1.27),min(lo[2]-.03,h2+2.21)
    assert h1<hi[0] and h2<hi[1] and np.all(lo<hi)
    x[:2]=h1,h2
    s=(np.arange(n-2)+rng.uniform(.09,.86,n-2))/(n-2)
    x[2:n]=lo[2:]+(H-lo[2:])*s**(.87+u[17]*.77)
    x[m.keys[1,1,1]]=abs(x[m.keys[1,1,1]])*.72+.04
    x[m.keys[1,1,2]]=1.3+rng.uniform(0.,3.84)
    v=m.unpack(x)
    b,z,drop=gauged(m,v,sign,anti,rule=.46)
    incl=bool(u[18]<.57)
    q=dict(id=f'l{batch:03d}_{num:04d}',gid=batch,tid=num,reps=reps,seed=seed,lo=lo.tolist(),hi=hi.tolist(),
        sign=sign.tolist(),anti=anti.tolist(),start=x[:n].tolist(),g=g,rawcount=int(raw),countdraw=bool(countdraw),
        expected=mu,reweight=incl,slope=[.039,.078,.115,.016][num%4],minimum=[.55,1.05,2.1,1.51][(num//4)%4])
    return q,b,z,drop
def optimize(m,x,drop,q,steps=217,charge=None,slope=None,cap=8.9,level=.0036):
    def bnd(lo,hi):
        lo[:m.n]=q['lo']
        hi[:m.n]=q['hi']
        j=m.keys[1,1,2]
        lo[j]=q['minimum'];hi[j]=max(9.,cap+1.)
    wt0={'1111':1.,'1112':3.3,'1122':1.26,'1212':8.7,'1222':3.3,'2222':1.}
    base=np.array([(wt0[key(w)] if q['reweight'] else 1.) for w in m.words])
    wt=base[:,None]*np.exp(-(q['slope'] if slope is None else slope)*np.arange(m.L))
    f=Fit(m,x,freeze=drop,pri=priors(cap=cap,level=level,coeffweight=2.e-8),
          weights=wt,bounds=bnd,eps=1.5e-6,cbounds=charge)
    try:
        opt=gauss(f.fun,f.x0(True),f.jac,max_nfev=steps,shift=1.e-3,base=2.e-5)
        f.unpack(opt.x);v=f.v.copy();c=f.c
    finally:f.reset()
    return v,c,dict(nfev=opt.nfev,cost=opt.cost)
def summarize(q,m,v,K=2,precise=False):
    if precise:r=precise_fit(m,v,K=K,N=57)
    else:r=extract_stats(m,v,K=m.K+K,N=max(m.N+2,37),rule=.18)
    C=m.array(v);X=m.array(m.pack(v))
    E=np.linalg.norm(X[:m.k,:,1:],axis=(0,1))
    h=v[:m.n]
    show=np.array([i for i in np.argsort(h) if E[i]>.21])
    s=h[show]
    sep=min(h[1]-h[0],s[2]-h[1] if len(s)>2 else 0.)
    jj=m.keys[1,1,2]
    near=min(np.min(h[:2]-q['lo'][:2]),np.min(q['hi'][:2]-h[:2]),m.pack(v)[jj]-q['minimum'])
    return dict(**r,energy=E.tolist(),hactive=s.tolist(),sep=float(sep),minmargin=float(near),
            bound=bool(near<1e-3),C111=float(C[0,0,1].real),C112=float(C[0,0,2].real),C122=float(C[0,1,2].real),
            Xmax=float(abs(m.pack(v)[m.n:]).max()),window=diagnostics(m,v,7.3,20.2),X112=float(X[0,0,2].real))
def solve(c,num,batch=0,reps=10,steps=209,k=None):
    st=perf_counter()
    q,m,x,drop=make(c,num,batch,reps,k=k)
    v,cfit,info=optimize(m,x,drop,q,steps)
    ex=summarize(q,m,v)
    return dict(**q,**info,**ex,sec=perf_counter()-st,**m.export(v))
def quality(q):
    G=np.clip(q['sep'],.05,3.8)
    return (q['fit']+.10*q['extra'])/G**1.5
def logline(q):
    return '%s  %.7f k%d %s %.2g/%.2g %.2g  X %.2f G %.3f b%d t%.1f'%(q['id'],q['c'],q['k'],
      np.round(q['hactive'][:6],4),q['fit'],q['extra'],quality(q),q['X112'],q['window']['countg'],q['bound'],q['sec'])
def dest(batch=0,w=0):
    return root/('calibration' if not batch else 'search')/'largegap'/f'l{batch:03d}_{w}.jsonl'
def read(batch=0):
    return [json.loads(v) for f in sorted(dest(batch).parent.glob(f'l{batch:03d}_*.jsonl')) for v in open(f)]
def survey(w=0,ns=1,batch=0,reps=10,steps=209,last=0,k=0):
    w,ns,batch,reps,steps,last,k=map(int,[w,ns,batch,reps,steps,last,k])
    t0=perf_counter()
    path=dest(batch,w);path.parent.mkdir(exist_ok=True,parents=True)
    Q=read(batch);done={r['tid'] for r in Q}
    c=8/7 if not batch else float(grid()[batch-1])
    for i in range(w,last or 2**reps,ns):
        if i in done:continue
        row=solve(c,i,batch,reps,steps,k or None)
        record(path,row);Q.append(row)
        if len(Q)<6 or len(Q)%20==0:print('%.1fs'%(perf_counter()-t0),logline(row),flush=True)
        if len(Q)%32==0:
            for j in [1,2]:
                keep=[q for q in Q if q['k']==j]
                if keep:print('best',logline(min(keep,key=quality)),flush=True)
if __name__=='__main__':survey(*sys.argv[1:])
