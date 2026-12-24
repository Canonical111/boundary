"""Cyclicity guard during simultaneous refits of the generator matrices.
Weights remain independent. Demand a fraction of the promoted column's initial
norm. Check the actual projected word span separately. Do not equate this
coefficient bound with analytic cyclicity."""
from joint3 import *
def hold(m,x,fraction=.55):
    ids=np.array([p for r,p in m.keys.items() if r[2]==3 and r[1]<=2])
    initial=np.linalg.norm(x[ids])
    limit=max(.035,initial*fraction)
    def guard(m,v):
        h=np.linalg.norm(v[ids])
        err=max(0.,1-h/limit)
        r=np.array([err])
        J=np.zeros((1,m.nx))
        if err>0:J[0,ids]=-v[ids]/max(h*limit,1e-14)
        return r,J
    return guard,limit
def refine3(q,rng,i,add=3,K=8,steps=175,guarded=True,mode=0):
    old,v=Model.load(q)
    mx=max(v[:3]);c=old.c
    N=30 if mx<=3.35 else 34 if mx<=5.4 else 36
    fix=np.exp(-(.055+.035*(i%3))*np.arange(2*K))
    m,x=augment(old,v,add,K=K,N=N,dd=True,rng=rng,amp=.005)
    def bnd(lo,hi):
        lo[:m.n]=max(.022,min(.51*min(v[:old.n]),1.75))
        hi[:3]=[5.,5.9,max(6.6,mx+.1)]
        if i%2:lo[3:m.n]=max(lo[0],.78*min(v[:3]))
    guard,lower=hold(m,x,.34 if mode%2==0 else .7)
    u,opt=m.ls(x,maxeval=steps,full=True,setbounds=bnd,weight=fix,eps=1.e-6,priors=guard if guarded else None)
    st=measure(m,u,K=K+2,N=N+4)
    vis=visibility(m,u,N=34)[:2,2]
    reach=np.linalg.norm(m.array(u)[:2,:2,3])
    return dict(id=q['id']+'g'+str(mode),init=v[:old.n].tolist(),base=q['id'],new=add,**m.export(u),stats=st,fit=m.stats(u)['rms'],nfev=opt.nfev,
                maxcoeff=float(np.max(abs(u[m.n:]))),reach=reach,vis=vis.tolist(),lower=lower,mode=mode)
def worker4(w,workers,count,mode):
    Q=pick(loadset('calibration/promoted'),count)
    p=root/'calibration'/'covered'/f'prop{mode}_{w}.jsonl'
    done=set(json.loads(line)['base'] for line in open(p)) if p.exists() else set()
    t=perf_counter()
    for i in range(w,len(Q),workers):
        q=Q[i]
        if q['id'] in done:continue
        add=[3,6,9][mode]
        k=[8,9,10][mode]
        r=refine3(q,np.random.default_rng([i,855610,mode]),i,add,k,steps=245 if not mode else 330,mode=mode)
        with open(p,'a') as f:print(json.dumps(r,allow_nan=False),file=f,flush=True)
        print(i,len(Q),r['id'],'%.2fs'%(perf_counter()-t),np.round(r['v'][:3],5),r['fit'],r['stats']['1323'],flush=True)
if __name__=='__main__':worker4(*map(int,sys.argv[1:]))
