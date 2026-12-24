"""Positive rank expansion and a controlled fixed/free charge comparison."""
from atoms import *
from joint_new import *
def expand_adapt(q,i,*,stage='D',steps=348,add=5,learn=True,charge=False,only=None,guard=.63,lo=None,extraK=0,rule=2.3):
    t0=perf_counter()
    a,v=Natural.load(q)
    c=a.c
    K=min(13,max(10,a.K+1)+int(i%4==2))+extraK
    N=nmax(c)+min(3,round(max(0.,max(v[:a.e])-2.95)))+int(K>10)
    if c>=1.127 and max(v[:a.e])>2.62:N=max(N,34)
    if max(v[:a.e])>4.1:N=max(N,33)
    N=min(38,N)
    skip=() if learn else ('1323',)
    H=min(30.,max(a.H+2.,22.))
    b,x=Natural.load(a.export(v),K=K,N=N,dd=True,H=H,omit=skip)
    x[:b.n]=np.minimum(x[:b.n],H-.001)
    bolster(b,rule)
    low=max(.024,min(.6,.55*min(v[:a.n]))) if lo is None else lo
    start=max(low,.83*min(v[:b.e])) if i%3==0 else low
    bottom=max(start,min(v[:b.e])*.9) if i%3==2 else start
    rng=np.random.default_rng([845700,q['gid'],q['tid'],i,ord(stage)])
    grid=np.linspace(bottom,H,411)+rng.uniform(-.02,.02,411)
    grid=np.clip(grid,bottom,H)
    slope=[.062,.087,.113][i%3]
    damping=[.0006,.002,0.][i%3]
    ca,choices=infer(b,x,grid,add,slope=slope,rule=rule,damping=damping,clip=3.45,sep=.04)
    p,u=insert(ca,choices)
    sy=only or ('rev' if i%4==1 else 'free')
    sign,anti=orient(q,p,u,sy,rng)
    m,x,drop=gauged(p,u,sign,anti,rule,omit=skip)
    gr,lim=hold(m,x,guard)
    def bnd(lo,hi):
        lo[:m.e]=low;lo[m.e:m.n]=min(start,min(v[:a.n]));hi[:m.e]=np.maximum(x[:m.e]+.8,3.8)
    span=(max(1.002,1+.33*(c-1)),min(1.2,1.05+1.6*(c-1)))
    cap=[7.25,6.6,7.85][i%3]
    lm=i%4 not in (2,)
    ps=priors(gr,cap=cap,level=.0022)
    u,cfit,info=runfit(m,x,steps=steps,lm=lm,cbounds=span if charge else None,freeze=drop,pri=ps,
                          eps=9.e-7,slope=slope,bounds=bnd)
    saved=m.export(u);saved['c']=cfit
    p,_=Natural.load(saved)
    r=extract_stats(p,u,K=K+2,N=N+2,rule=min(1.62,rule))
    return dict(id=q['id']+stage+str(i),parent=q['id'],startc=c,floating=charge,span=span,g=q.get('g'),gid=q['gid'],tid=q['tid'],
                mode=sy,added=choices,init=x[:p.n].tolist(),lm=lm,rule=rule,slope=slope,clip=cap,anchor=start,floor=low,
                anti=anti.tolist() if anti is not None else None,learn=learn,lower=lim,damping=damping,
                coeffnorm=np.linalg.norm([u[pos] for key,pos in p.keys.items() if key[2]==3 and key[1]<=2]),
                **saved,**info,**lowinfo(p,u),**r,window=diagnostics(p,u,4.55,15.65),wall=perf_counter()-t0)
def pilot(w,ns,reps=4,steps=348,group='base'):
    allq={q['id']:q for q in loadset('search/joint')+loadset('search/new3')}
    src=[q+'R0F0T0' for q in ['050_105','006_081','045_104','018_034','004_007','029_038','012_110','037_095','055_059','062_007']]
    if group=='win':src=[q+'ZM0' for q in ['w012_045','w022_039','w006_036','w012_040','w018_026','w006_042']]
    path=root/'search'/'adaptive'/f'{group}{w}.jsonl'
    t0=perf_counter()
    done={q['id'] for q in map(json.loads,open(path))} if path.exists() else set()
    for j in range(w,reps*len(src),ns):
        q=allq[src[j%len(src)]]
        i=j//len(src)
        if q['id']+'D'+str(i) in done:continue
        row=expand_adapt(q,i,steps=steps,add=6+i%3,learn=i%4!=0,charge=i%4 in (1,3))
        with open(path,'a') as f:print(json.dumps(row,allow_nan=False),file=f)
        printrow(row,t0);print('  validation',*summarize(row)[2:],flush=True)
if __name__=='__main__':pilot(*map(int,sys.argv[1:5]),group=sys.argv[5])

