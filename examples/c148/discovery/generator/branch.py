"""Follow-up to low-g starts. The charge, all levels and every allowed
tensor entry can move. A gap guard and the size of the high buffer are
varied, not exact equality constraints. Keep a separate fixed-c control.
"""
from flight import *
from budget import diagnostics
def nmax(c):return 27 if c<1.012 else 30 if c<1.04 else 33 if c<1.10 else 35
def higher2(q,i,steps=367,stage='H',allow=None):
    old,v=Natural.load(q)
    rng=np.random.default_rng([838211,q['gid'],q['tid'],i,ord(stage)])
    c0=old.c
    floatc=i%4 in (1,2) if allow is None else allow
    delta=[0.,.052,-.057,0.][i%4]*(c0-1)
    c=np.clip(c0+delta,1.0021,1.1999)
    K=9+i%3+(2 if stage!='H' else 0)
    N=min(36,nmax(c)+int(K>10))
    H=([21.3,22.4,23.1,21.5][i%4] if stage=='H' else min(old.H+2.,27.))
    add=max(4,17-old.n)+i%3 if stage=='H' else (5+i%4)
    mode=['high','hole','broad','split'][(i+int(stage!='H'))%4]
    b,x=enrich(old,v,add,H,K,N,rng,mode=mode,perturb=[0.,.003,.009,.012][i%4],
                  amp=.38,imag=True)
    b,x=Natural.load(b.export(x),c=c)
    X=b.pack(x)
    X[b.n:]=np.clip(X[b.n:],-6.,6.)
    x=b.unpack(X)
    floor=max(.028,min(.60,.54*min(v[:old.n])))
    extcap=max(3.66,max(x[:2])+.6)
    anchor=max(floor,min(v[:2])*.87) if i%3!=2 else floor
    def bnd(lo,hi):
        lo[:2]=floor;lo[2:b.n]=anchor;hi[:2]=extcap
    interval=(max(1.002,1+.38*(c0-1)),min(1.2,1.05+1.65*(c0-1)))
    rule=2.7 if c>=1.08 else 1.74
    bolster(b,rule)
    slope=[.067,.095,.134][i%3]
    cap=[6.7,7.8,5.6][i%3]
    lm=i%4!=3
    pars=priors(cap=cap,level=.0022)
    u,cfit,info=runfit(b,x,steps=steps,lm=lm,cbounds=interval if floatc else None,pri=pars,
                          eps=5.9e-7,slope=slope,bounds=bnd)
    saved=b.export(u);saved['c']=cfit
    p,_=Natural.load(saved)
    r=extract_stats(p,u,K=K+3,N=min(38,N+2),rule=1.28)
    return dict(id=q['id']+stage+str(i),parent=q['id'],startc=c,floating=floatc,span=interval,g=q.get('g'),gid=q['gid'],tid=q['tid'],
                mode=mode,add=add,init=x[:b.n].tolist(),lm=lm,rule=rule,slope=slope,clip=cap,anchor=anchor,floor=floor,
                **saved,**info,**lowinfo(p,u),**r,window=diagnostics(p,u,4.55,15.65))
def pilot(w,ns,reps=10,steps=400):
    src={q['id']:q for q in loadset('search/window')}
    ids=['w012_045','w012_040','w006_036','w018_026','w014_043','w006_042']
    t0=perf_counter()
    path=root/'search'/'branch'/f'H{w}.jsonl'
    done={q['id'] for q in map(json.loads,open(path))} if path.exists() else set()
    for j in range(w,reps*len(ids),ns):
        q=src[ids[j%len(ids)]]
        i=j//len(ids)
        if q['id']+'H'+str(i) in done:continue
        row=higher2(q,i,steps)
        with open(path,'a') as f:print(json.dumps(row,allow_nan=False),file=f)
        printrow(row,t0)
if __name__=='__main__':pilot(*map(int,sys.argv[1:]))

