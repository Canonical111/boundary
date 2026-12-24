"""Layer of larger generator tests. One more input and output sector,
all generator legs retained. First freeze existing entries and add rows.
Then jointly refit, still holding out an entire commutator orbit.
"""
from refine import *
from scipy.optimize import least_squares
def score2(q):
    stats=q['stats']
    fit=np.linalg.norm([v[0] for v in stats.values()])/np.sqrt(len(stats))
    high=np.linalg.norm([v[1] for v in stats.values()])/np.sqrt(len(stats))
    return (fit+.082*high)*(1+max(q['Xmax']-8.,0)**2*.08)
def candidates(Q):
    elig=[q for q in Q if (not q['edge']) and min(q['v'][:q['n']])>.024 and q['minsep']>.001 and q['nactive']>=5 and
        q['Xmax']<13. and q['Cmax']<44. and score2(q)<.041]
    if not elig:return []
    ordered=sorted(elig,key=score2)
    if Q[0]['id'].startswith('v'):
        tests=[lambda q:min(q['v'][:2])>1.3,lambda q:min(q['v'][:2])<.9,lambda q:q['nactive']<=10]
    else:tests=[lambda q:q['g']<.35,lambda q:min(q['v'][:2])<.9,lambda q:min(q['v'][:2])>1.25]
    out=ordered[:2]
    for tst in tests:
        a=next((q for q in ordered if tst(q)),None)
        if a and a not in out:out.append(a)
    return out
def pick3(q,idx=0):
    m,u=Natural.load(q)
    h=u[:m.n]
    vw=np.array(q['vis'])
    scores=vw**.75/(1+h**2)**.66
    # Prefer physically visible poles. Avoid promoting heavy ambiguous directions.
    valid=np.flatnonzero((vw>.002)&(h<4.4)&(np.arange(m.n)>=m.k))
    if not len(valid):
        valid=np.flatnonzero((vw>.0001)&(h<4.7)&(np.arange(m.n)>=m.k))
    if not len(valid):return None
    ids=valid[np.argsort(-scores[valid])]
    return int(ids[idx%len(ids)]+1)
def peaktot(stats,metric=0,exclude=('1323',),activeonly=False):
    a=[t[metric] for k,t in stats.items() if k not in exclude and (not activeonly or t[2]>.005)]
    return max(a,default=0.)
def start3(q,sel=None,idx=0,steps=124):
    sel=pick3(q,idx) if sel is None else sel
    if sel is None:return
    c=q['c'];high=max(q['v'][sel-1],*q['v'][:2])
    N=28 if c<1.014 else 32 if c<1.04 else 34 if high<3 else 36
    K=8 if high<3 else 9
    a,x,new,perm,vis=promoted(q,sel,K=K,N=N,dd=True,mode=True)
    b,z=Natural.load(a.export(x),omit=['1323'])
    assert len(b.words)==14
    y=b.pack(z)
    rng=np.random.default_rng([SEED+931,idx,q['gid'],q['tid']])
    F,sc=fixedblocks(b,z)
    r,J=b.ev(z,True,[])
    J=b.applyjac(y,J)
    rows=np.array([w.count(3)==1 for w in b.words])[b.mask//(2*b.L)]
    B=J[rows][:,new]
    p=np.linalg.lstsq(B,-r[rows],rcond=2.e-4)[0]
    y[new]=np.clip(p,-3.,3.)+.09*rng.normal(size=len(new))
    freeze=np.setdiff1d(np.arange(b.nx),new)
    u,opt=b.ls(b.unpack(y),maxeval=steps,freeze=freeze,priors=priors(cap=6.9,level=.003),full=True)
    assert np.max(abs(z[freeze]-u[freeze]))<1.e-7
    st=measure(b,u,K=K+2,N=N)
    return dict(id=q['id']+'F'+str(idx),parent=q['id'],perm=perm,vis=vis.tolist(),**b.export(u),fit=b.stats(u)['rms'],gid=q['gid'],tid=q['tid'],g=q.get('g'),
           stats=st,cost=opt.cost,nfev=opt.nfev,cond0=np.linalg.norm(B@p+r[rows])/max(1e-14,np.linalg.norm(r[rows])))
def next3(f,idx=0,steps=350,learn=False,stage='T',guard=.55):
    rng=np.random.default_rng([SEED+941,idx,f['gid'],f['tid'],ord(stage)])
    old,v=Natural.load(f)
    c=old.c
    high=max(v[:3])
    N=(28 if c<1.014 else 32 if c<1.04 else 34 if high<3 else 36)
    skip=() if learn else ('1323',)
    if stage=='T':
        H=max(21.3,min(25.3,old.H))
        K=9+int(high>3.)
        add=max(4,21-old.n)+idx%2
    else:
        H=max(23.6,min(29.,old.H+2.))
        K=11+(idx%3)
        N+=2 if c>.035+1 else 0
        add=[6,7,5,8][idx%4]
    mode=['hole','high','broad','split'][(idx+f['tid'])%4]
    b,x=enrich(old,v,add,H,K,N,rng,skip=skip,mode=mode,amp=.32,perturb=0. if idx==0 else .015)
    floor=max(b.d+.012,min(max(.022,.60*min(v[:old.n])),1.89))
    def bnd(lo,hi):
        lo[:b.n]=floor;hi[:b.e]=[max(2.84,xx+.74) for xx in v[:b.e]]
    slope=[.076,.103,.124][(idx+f['gid'])%3]
    _,lim=hold(b,x,guard)
    u,opt=optimize(b,x,steps=steps,slope=slope,cap=6.7,guard=guard,pri=.002,bound=bnd,full=True)
    st=measure(b,u,K=K+2,N=N+2 if c>1.014 else N)
    return dict(id=f['id']+stage+str(idx),parent=f['id'],**b.export(u),fit=b.stats(u)['rms'],mode=mode,
         guard=guard,lower=lim,coeffnorm=np.linalg.norm([u[p] for r,p in b.keys.items() if r[2]==3 and r[1]<=2]),
         floor=floor,slope=slope,cost=opt.cost,init=x[:b.n].tolist(),gid=f['gid'],tid=f['tid'],g=f.get('g'),
         stats=st,nfev=opt.nfev,**lowinfo(b,u))
def summarize(q):
    a=q['stats']
    return [q['id'],np.round(q['v'][:3],5),*[f"{t:.2g}" for t in (peaktot(a),peaktot(a,1),*a['1323'][:3],q.get('coeffnorm',0),q.get('Xmax',0))]]
def jobs3(typ,w,ns,steps=354,lo=0,hi=64):
    t0=perf_counter()
    for i in range(lo,hi):
        if i%ns!=w:continue
        src=root/'search'/'refined'/f'{typ}{i:03d}.jsonl'
        if not src.exists():continue
        Q=list(map(json.loads,open(src)))
        if not Q:continue
        orig=list(map(json.loads,open(root/'search'/typ/f'c{i:03d}.jsonl')))
        if len(Q)<len(e2_pick(orig,typ)):continue
        sel=candidates(Q)
        loc=root/'search'/'promote'/f'{typ}{i:03d}.jsonl'
        loc2=root/'search'/'joint'/f'{typ}{i:03d}.jsonl'
        frozen={q['id']:q for q in map(json.loads,open(loc))} if loc.exists() else {}
        done={q['id'] for q in map(json.loads,open(loc2))} if loc2.exists() else set()
        for q in sel:
            id=q['id']+'F0'
            if id+'T0' in done:continue
            if id in frozen:f=frozen[id]
            else:
                f=start3(q)
                if f is None:continue
                with open(loc,'a') as file:print(json.dumps(f,allow_nan=False),file=file)
            r=next3(f,steps=steps)
            with open(loc2,'a') as file:print(json.dumps(r,allow_nan=False),file=file)
            print('%.1fs'%(perf_counter()-t0),*summarize(r),flush=True)
if __name__=='__main__':jobs3(sys.argv[1],*map(int,sys.argv[2:]))

