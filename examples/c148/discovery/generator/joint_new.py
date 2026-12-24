"""Non-arithmetic searches with two generators and a third probe.
Keep 1323 out throughout the Z to M stage. Track guards and edge hits.
"""
from nexus import *
def grow3(q,i,stage='M',steps=360,charge=False,only=None,guard=.6,boost=0,rule=2.8,learn=False,seed=48509):
    a,v=Natural.load(q)
    rng=np.random.default_rng([seed,q['gid'],q['tid'],i,ord(stage)])
    peak=max(v[:a.e]);c=a.c
    startc=np.clip(c+(c-1)*([.0,.045,-.065,.01][i%4] if charge else 0.),1.0021,1.1999)
    K=(9 if stage=='M' else 11)+int(i%3==2)+boost
    N=nmax(c)+min(3,round(max(0.,peak-2.95)))+int(K>10)
    if peak>4.45:N=max(32,N)
    if stage!='M':N+=1
    H=max(21.3,min(a.H+6.,27.)) if stage=='M' else max(23.6,min(a.H+3.4,28.))
    add=max(6,19-a.n)+i%4 if stage=='M' else [7,8,6,9][i%4]
    mode=['high','hole','broad','split'][(q['tid']+i)%4]
    b,x=enrich(a,v,add,H,K,N,rng,mode=mode,amp=.24,perturb=.006 if i%4==3 else 0.,imag=True)
    b,x=Natural.load(b.export(x),c=startc)
    subspace=only or ('rev' if i%3==1 else 'free')
    sign,anti=orient(q,b,x,subspace,rng)
    if anti is not None:anti[a.n:]=rng.choice([-1,1],p=[.31,.69],size=add)
    m,x,drop=gauged(b,x,sign,anti,rule,omit=() if learn else ('1323',))
    gr,lim=hold(m,x,guard)
    floor=max(.024,min(.56,.60*min(v[:a.n])))
    gap=max(floor,.8*min(v[:m.e])) if i%3!=2 else floor
    def bnd(lo,hi):
        lo[:m.e]=floor;lo[m.e:m.n]=gap;hi[:m.e]=np.maximum(x[:m.e]+.8,3.6)
    span=(max(1.002,1+.38*(c-1)),min(1.2,1.05+1.65*(c-1)))
    slope=[.077,.098,.127][i%3]
    clip=[6.7,7.3,6.1][i%3]
    lm=i%4 not in (0,)
    ps=priors(gr,cap=clip,level=.0022)
    u,cfit,info=runfit(m,x,steps=steps,lm=lm,cbounds=span if charge else None,freeze=drop,pri=ps,
                          eps=9.e-7,slope=slope,bounds=bnd)
    saved=m.export(u);saved['c']=cfit
    p,_=Natural.load(saved)
    r=extract_stats(p,u,K=K+2,N=N+2,rule=min(1.95,rule))
    return dict(id=q['id']+stage+str(i),parent=q['id'],startc=startc,floating=charge,span=span,g=q.get('g'),gid=q['gid'],tid=q['tid'],
                mode=mode,add=add,init=x[:b.n].tolist(),lm=lm,rule=rule,slope=slope,clip=clip,anchor=gap,floor=floor,
                subspace=subspace,anti=anti.tolist() if anti is not None else None,learn=learn,lower=lim,
                coeffnorm=np.linalg.norm([u[pos] for key,pos in p.keys.items() if key[2]==3 and key[1]<=2]),
                **saved,**info,**lowinfo(p,u),**r,window=diagnostics(p,u,4.55,15.65))
def pilot(w,ns,reps=4,steps=332):
    path=root/'search'/'new3'/f't{w}.jsonl'
    src=list(map(json.loads,open(root/'search'/'frozen'/'selected_0.jsonl')))
    t0=perf_counter()
    done={q['id'] for q in map(json.loads,open(path))} if path.exists() else set()
    for j in range(w,reps*len(src),ns):
        q=src[j%len(src)]
        i=j//len(src)
        if q['id']+'M'+str(i) in done:continue
        row=grow3(q,i,steps=steps)
        with open(path,'a') as f:print(json.dumps(row,allow_nan=False),file=f)
        print('%.1fs'%(perf_counter()-t0),*summarize(row),'separation %.4g'%row['minsep'],flush=True)
if __name__=='__main__':pilot(*map(int,sys.argv[1:]))

