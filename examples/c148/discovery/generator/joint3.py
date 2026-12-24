from promote import *
from packetmodel import *
def pick(Q,per=5):
    rows=[]
    for group in ('light','gap'):
        S=[q for q in Q if q['id'].startswith(group) and q['maxcoeff']<150 and q['newfit']<.18]
        for gap0 in ([.02,.37,.72,1.07,1.42] if group=='light' else [1.,1.4,1.8,2.2,2.6,3.,3.4]):
            s=[q for q in S if gap0<min(q['v'][:q['n']])<=gap0+(.35 if group=='light' else .4)]
            for im in [0,1]:
                r=[q for q in s if q['imag']==im]
                rows.extend(sorted(r,key=lambda q:q['newfit'])[:per])
                rows.extend(sorted(r,key=lambda q:q['initlin'])[:max(1,per//2)])
    return list({q['id']:q for q in rows}.values())
def augment(m,v,add,imag=None,K=7,N=32,dd=True,rng=None,omit=('1323',),amp=.015,**kwargs):
    n=m.n+add
    new=Model(m.c,m.k,m.e,n,K,N,imag=m.imag if imag is None else imag,dd=dd,H=m.H,omit=omit,**kwargs)
    y=rng.normal(size=new.nx)*amp
    y[:m.n]=v[:m.n]
    lo=max(.12,y[:m.e].max()*.94)
    hi=max(lo+.5,min(.82*new.H,1.4*max(y[:m.n])))
    y[m.n:new.n]=np.sort(rng.uniform(lo,hi,add))
    w=new.from_model(m,v,defaults=new.unpack(y))
    return new,w
def refine(q,rng,i,add=3,K=8,steps=175):
    old,v=Model.load(q)
    mx=max(v[:3]);c=old.c
    N=30 if mx<=3.7 else 34 if mx<=5.4 else 36
    fix=np.exp(-(i%4)*.03*np.arange(2*K))
    m,x=augment(old,v,add,K=K,N=N,dd=True,rng=rng,amp=.004)
    # Release the original trial bounds. Avoid collapse below the principal threshold.
    def bnd(lo,hi):
        lo[:m.n]=max(.022,min(.51*min(v[:old.n]),1.75))
        hi[:3]=[5.,5.9,max(6.6,mx+.1)]
        if i%2:lo[3:m.n]=max(lo[0],.78*min(v[:3]))
    u,opt=m.ls(x,maxeval=steps,full=True,setbounds=bnd,weight=fix,eps=1.e-6)
    st=measure(m,u,K=K+2,N=N+4)
    return dict(id=q['id']+'_'+str(add),init=v[:old.n].tolist(),base=q['id'],new=add,**m.export(u),stats=st,fit=m.stats(u)['rms'],nfev=opt.nfev,
                maxcoeff=float(np.max(abs(u[m.n:]))))
def worker3(w,workers,count,mode):
    Q=pick(loadset('calibration/promoted'),count)
    p=root/'calibration'/'third'/f'prop{mode}_{w}.jsonl'
    done=set(json.loads(line)['base'] for line in open(p)) if p.exists() else set()
    t=perf_counter()
    with open(p,'a') as f:
        for i in range(w,len(Q),workers):
            q=Q[i]
            if q['id'] in done:continue
            add=1 if mode==0 else 5
            k=7 if mode==0 else 9
            r=refine(q,np.random.default_rng([i,855610,mode]),i,add,k,steps=190 if not mode else 300)
            print(json.dumps(r,allow_nan=False),file=f,flush=True)
            print(i,len(Q),r['id'],'%.2fs'%(perf_counter()-t),np.round(r['v'][:3],5),r['fit'],r['stats']['1323'],flush=True)
if __name__=='__main__':worker3(*map(int,sys.argv[1:]))
