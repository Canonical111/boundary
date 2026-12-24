"""Second round with increased rank and stronger quadrature, selected
independently at every central charge. No labels imported from controls.
"""
from grow import *
from find import grid, SEED, theta_tail
from collections import defaultdict
def e2_score(q):
    if 'measured' in q:
        s=q['measured']+.15*q['higher']
        if '1212' not in q['words']:s+=.24*q['held']
    else:s=q['train']+.12*q['higher']
    return s*(1.15 if not q['imag'] else 1.)
def e2_pick(Q,typ):
    elig=[q for q in Q if (not q['edge']) and q['minsep']>.001 and min(q['v'][:q['n']])>.02 and q.get('maxC',1.)<65]
    keep={}
    def add(key,crit,count):
        for q in sorted([q for q in elig if crit(q)],key=e2_score)[:count]:
            keep.setdefault(q['id'],[q,[]])[1].append(key)
    add('best',lambda q:True,4)
    add('large',lambda q:min(q['v'][:q['n']])>1.17,2)
    add('low',lambda q:min(q['v'][:2])<.77,2)
    add('sparse',lambda q:q['n']<=10,1)
    if typ=='wide':
        add('smallg',lambda q:q['g']<.25 and not q['clipped'],2)
        add('nominal',lambda q:q['source']=='poisson' and not q['clipped'] and q['g']<.6,2)
    else:
        add('upper',lambda q:min(q['v'][:q['n']])>1.7,2)
        add('complex',lambda q:q['imag'],1)
        add('odd',lambda q:q['typ']=='color',1)
    return list(keep.values())
def lowinfo(m,u,guard=.05):
    h=u[:m.n]
    vis=visibility(m,u,N=min(m.N,32)).max(axis=0)
    y=m.pack(u);C=m.array(y)[:m.k,:,1:]
    S=np.linalg.norm(C,axis=(0,1))
    sel=np.where((S>guard)&(vis>1.e-7))[0]
    seq=sorted(sel,key=lambda i:h[i])
    if len(seq)>1:
        sep=min(np.diff(h[seq]))
    else:sep=0.
    return dict(nactive=len(sel),hactive=h[seq].tolist(),vis=vis.tolist(),energy=S.tolist(),
             minsep=float(sep),Xmax=float(max(abs(y[m.n:]))),Cmax=float(max(abs(u[m.n:]))))
def more2(q,tag,steps=400,index=0):
    orig,v=Natural.load(q)
    rng=np.random.default_rng([SEED+22,q['gid'],q['tid'],index+int(q['id'].startswith('v'))*77])
    c=orig.c
    high=max(v[:2])
    K=10+int(high>2.42)+index%2
    N=(28 if c<1.014 else 32 if c<1.055 else 34)+int(high>3.1 and c>1.02)*2
    H=max(21.33,min(28.3,np.percentile(v[:orig.n],95)+3.6))
    add=max(4,16-orig.n) if index==0 else max(6,19-orig.n)
    mode=['hole','high','broad','split'][(q['tid']+index)%4]
    b,x=enrich(orig,v,add,H,K,N,rng,mode=mode,amp=.21,perturb=0. if index==0 else .015)
    floor=max(b.d+.016,min(max(.026,.65*min(v[:orig.n])),2.1))
    def bnd(lo,hi):
        lo[:b.n]=floor;hi[:b.e]=max(2.84,high+.61)
    tic=perf_counter()
    slope=[.069,.113,.087][(q['tid']+index)%3]
    u,opt=optimize(b,x,steps,slope=slope,cap=7.,pri=.004,bound=bnd,full=True)
    stats=measure(b,u,K=K+3,N=(30 if c<1.014 else N+2))
    t=theta_tail(b,u[:2],N=min(N,32))/b.scale(u[:2])
    return dict(id=q['id']+'R'+str(index),base=q['id'],gid=q['gid'],tid=q['tid'],g=q.get('g'),tag=tag,mode=mode,floor=floor,
        init=x[:b.n].tolist(),**b.export(u),**lowinfo(b,u),cost=opt.cost,fit=b.stats(u)['rms'],nfev=opt.nfev,
        edge=bool(min(u[:2])<floor+.001 or max(u[:2])>max(2.84,high+.61)-.001),
        sec=perf_counter()-tic,stats=stats,slope=slope,peakmean=float(abs(t).max()))
def e2_run(typ,w,ns,steps=400,reps=1):
    t0=perf_counter()
    for i,c in enumerate(grid()):
        if i%ns!=w:continue
        src=root/'search'/typ/f'c{i:03d}.jsonl'
        Q=list(map(json.loads,open(src)));assert len(Q)==128
        sel=e2_pick(Q,typ)
        loc=root/'search'/'refined'/f'{typ}{i:03d}.jsonl'
        done={q['id'] for q in map(json.loads,open(loc))} if loc.exists() else set()
        for index in range(reps):
            for q,tag in sel:
                if q['id']+'R'+str(index) in done:continue
                r=more2(q,tag,steps,index)
                with open(loc,'a') as f:print(json.dumps(r,allow_nan=False),file=f,flush=True)
                print(r['id'],'%.2fs'%(perf_counter()-t0),np.round(r['v'][:2],6),r['n'],r['fit'],r['stats']['1212'][1],r['Xmax'],flush=True)
if __name__=='__main__':e2_run(sys.argv[1],*map(int,sys.argv[2:]))

