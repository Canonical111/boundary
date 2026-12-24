"""Follow-up to parity starts selected after opening the scores.
All positions move. The Z2 and, in some trials, an antiunitary parity
encode selection rules. No reference weights are used to initialize levels.
"""
from refine import *
def eliminate(m,x,sign,reflection):
    sign=np.array(sign)
    rem=np.prod(sign[m.indices],axis=1)<0
    if reflection is not None:
        r=np.prod(np.array(reflection)[m.indices],axis=1)
        real=np.array([len(k)==3 for k in m.keys])
        rem|=(r>0)!=real
    drop=np.flatnonzero(rem)+m.n
    x[drop]=0.
    return drop
def active_syms(m,v,sign,first=2):
    C=m.array(m.pack(v))[:first,:first,1:]
    return np.where(np.sum(abs(C.real)**2,axis=(0,1))>=np.sum(abs(C.imag)**2,axis=(0,1)),1,-1)
def partial(q,idx,steps=495):
    rng=np.random.default_rng([981143,587,idx,int(q['id'][5:])])
    a,v=Natural.load(q)
    v=clean(a,v)
    # Retain low-energy part of the unseeded run. Restart the upper end.
    sel=[i+1 for i in range(a.n) if v[i]<[5.7,4.8,6.6][idx%3] or i<2]
    h=v[np.array(sel)-1]
    add=[10,13,16,19][idx//2%4]
    n=len(h)+add
    K=[9,10,11,12][idx//2%4]
    H=18.6+rng.random()*3.
    m=Natural(a.c,2,2,n,K,34,imag=True,dd=True,H=H)
    low=max(1.38,float(max(h))-[1.4,.8,2.4,.34][idx%4])
    y=rng.normal(size=m.nx)*rng.uniform(.09,.61)
    y[:len(h)]=h
    newh=np.sort(rng.uniform(low,H,add))
    if idx%2:newh=low+(H-low)*((np.arange(add)+.5+rng.uniform(-.45,.45,add))/add)**1.4
    y[len(h):n]=newh
    x=m.from_model(a,v,sel+[0]*add,defaults=m.unpack(y))
    old=np.array(q['colors'])[np.array(sel)-1]
    sign=np.r_[old,rng.choice([-1,1],p=[.58,.42],size=add)]
    sign[len(h):len(h)+2]=-1
    anti=np.ones(n,dtype=int)
    if idx%5:
        anti[len(h):]=rng.choice([-1,1],p=[.37,.63],size=add)
        anti[sign>0]=1
        anti[len(h):len(h)+2]=rng.permutation([1,-1])
    else:anti=None
    drop=eliminate(m,x,sign,anti)
    def bnd(lo,hi):
        lo[:2]=[.06,.53];hi[:2]=[1.65,2.7]
        lo[2:n]=[.4,1.3,1.9,.7][idx%4]
    slope=[.06,.111,.16][idx%3]
    u,opt=optimize(m,x,steps=steps,slope=slope,cap=6.2,pri=.002,freeze=drop,bound=bnd,full=True)
    stats=measure(m,u,K=K+3,N=40)
    return dict(id=q['id']+'P'+str(idx),base=q['id'],sign=sign.tolist(),anti=None if anti is None else anti.tolist(),perm=sel,init=x[:n].tolist(),**m.export(u),
        **lowinfo(m,u),stats=stats,slope=slope,nfev=opt.nfev,cost=opt.cost,fit=m.stats(u)['rms'],nfree=m.nx-len(drop))
def runpart(w,ns,reps,steps):
    t0=perf_counter()
    orig={q['id']:q for q in loadset('calibration/joint')}
    src=['light211','light911','light208','light955']
    loc=root/'calibration'/'partial'/f'r{w}.jsonl'
    done={q['id'] for q in map(json.loads,open(loc))} if loc.exists() else set()
    for j in range(w,len(src)*reps,ns):
        q=orig[src[j%len(src)]]
        idx=j//len(src)
        if q['id']+'P'+str(idx) in done:continue
        r=partial(q,idx,steps=steps)
        with open(loc,'a') as f:print(json.dumps(r,allow_nan=False),file=f)
        print(r['id'],'%.2fs'%(perf_counter()-t0),np.round(r['hactive'][:9],6),r['fit'],r['stats']['1212'][1],r['Xmax'],flush=True)
if __name__=='__main__':runpart(*map(int,sys.argv[1:]))

