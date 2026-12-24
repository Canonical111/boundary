"""Follow-up to small-g candidates. Resolve a common third row against
a fresh measured product with the two old rows frozen. Keep the candidate
labels first, and try expansion and refitting only as a subsequent test.
"""
from branch import *
from scipy.linalg import lstsq
def candidate(q,ratio=False):
    a=not q['edge'] and q['minsep']>.004 and q['onedge']<2 and .35<q['power_ratio']<2.8
    if ratio:a=a and q['g']<=.5 and q['countg']<.62 and .10<q['ampg']<.72
    return a
def winscore(q):
    return q['measured']+.15*q['higher']
def winpick(Q):
    sel={}
    for i in sorted(set(q['gid'] for q in Q if q['gid']<64)):
        group=sorted((q for q in Q if q['gid']==i and candidate(q)),key=winscore)
        for t in (lambda q:True,lambda q:candidate(q,True),lambda q:q['g']<.3):
            a=next((x for x in group if t(x)),None)
            if a and winscore(a)<.022:sel.setdefault(a['id'],a)
    return list(sel.values())
def choose(q,maxh=5.8):
    m,u=Natural.load(q)
    vis=visibility(m,u,N=30).max(axis=0)
    good=np.flatnonzero((np.arange(m.n)>=m.k)&(u[:m.n]<maxh)&(vis>.004))
    if not len(good):return None
    return int(good[np.argmax(vis[good]/(u[good]+.45)**.85)]+1)
def frozen3(q,K=9,N=52,seed=71902,sel=None,steps=152,mp=True):
    sel=choose(q) if sel is None else sel
    if sel is None:return
    t0=perf_counter()
    a,x,new,perm,vis=promoted(q,sel,K=K+2,N=N,dd=True,mode=True)
    b,z=Natural.load(a.export(x))
    F,sc=fixedblocks(b,z,mp,280)
    y=b.pack(z)
    r,J=b.ev(z,True,[])
    J=b.applyjac(y,J)
    rows=b.mask//(2*b.L)
    js=b.mask//2%b.L
    lin=np.array([w.count(3)==1 for w in b.words])[rows]
    active=np.array([w.count(3)>=1 and key(w)!='1323' for w in b.words])[rows]
    train=active&(js<2*K)
    w=np.exp(-.068*js)
    matrix=(J*w[:,None])[train&lin][:,new]
    rhs=-(r*w)[train&lin]
    p,_,rank,_=lstsq(matrix,rhs,cond=2.e-5,lapack_driver='gelsy')
    rng=np.random.default_rng([seed,q['gid'],q['tid']])
    y[new]=np.clip(p,-3.,3.)+.08*rng.normal(size=len(new))
    pars=priors(cap=6.9,level=.002)
    prev=None;out=None
    def objective(t,i):
        nonlocal prev,out
        if prev is None or not np.array_equal(prev,t):
            prev=t.copy()
            y[new]=t
            v=b.unpack(y)
            r,J=b.ev(v,True,[])
            err,P=pars(b,v)
            out=np.r_[w[train]*r[train],err[new-b.n]],np.vstack([w[train,None]*b.applyjac(y,J)[train][:,new],b.applyjac(y,P)[new-b.n][:,new]])
        return out[i]
    opt=least_squares(lambda t:objective(t,0),y[new],jac=lambda t:objective(t,1),x_scale='jac',max_nfev=steps,method='lm',
              ftol=2e-10,xtol=2e-10,gtol=1.e-13)
    y[new]=opt.x
    v=b.unpack(y)
    rms=lambda t:float(np.mean(abs(t)**2)**.5)
    X,Y=b.amps(b.array(v))
    R=b.ev(v)
    Z=(abs(X[:,:,None]*F[b.fs]).sum(axis=1)+abs(Y[:,:,None]*F[b.ft]).sum(axis=1))/sc
    stats={key(w):[rms(t[:2*K]),rms(t[2*K:]),np.max(s),np.linalg.norm(t)/max(1e-14,np.linalg.norm(s))] for t,s,w in zip(R,Z,b.words)}
    fixed=np.setdiff1d(np.arange(b.nx),new)
    assert np.max(abs(v[fixed]-z[fixed]))<1.e-7
    return dict(id=q['id']+'Z',parent=q['id'],perm=perm,vis=vis.tolist(),**b.export(v),trainK=K,fit=rms(R[:,:2*K]),
           gid=q['gid'],tid=q['tid'],g=q.get('g'),stats=stats,cost=opt.cost,nfev=opt.nfev,linrank=int(rank),nnew=len(new),
           maxnew=float(max(abs(opt.x))),cond0=np.linalg.norm(matrix@p-rhs)/max(1e-14,np.linalg.norm(rhs)),sec=perf_counter()-t0)
def freeze_batch(source,w,ns,mp=1):
    if source=='selected':
        B=loadset('search/window')
        src={q['id']:q for q in B}
        ids=['w012_045','w012_040','w006_036','w018_026','w014_043','w006_042','w022_039','w022_019','w026_025','w028_048']
        Q=[src[id] for id in ids]
    elif source=='branch':Q=loadset('search/branch')
    elif source=='window':Q=winpick(loadset('search/window'))
    elif source=='refined':Q=[q for q in loadset('search/refined') if q['id'].startswith('v') and score2(q)<.0035 and min(q['v'][:2])>q['floor']+.002 and q['minsep']>.003]
    else:raise ValueError(source)
    t0=perf_counter()
    path=root/'search'/'frozen'/f'{source}_{w}.jsonl'
    done={q['id'] for q in map(json.loads,open(path))} if path.exists() else set()
    for q in Q:
        if q['gid']%ns!=w or q['id']+'Z' in done:continue
        row=frozen3(q,mp=bool(mp),N=50)
        if row is None:continue
        with open(path,'a') as f:print(json.dumps(row,allow_nan=False),file=f)
        print('%.1fs'%(perf_counter()-t0),*summarize(row),'lin',row['cond0'],flush=True)
if __name__=='__main__':freeze_batch(sys.argv[1],*map(int,sys.argv[2:]))

