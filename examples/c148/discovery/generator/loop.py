"""Moving-box refinements and refitted displacement tests. Physical
parameters are saved every cycle. Approximate residuals are kept separate
from the exact finite series recalculation and optional GMP evaluation.
"""
from chart import *
from stride import *
from audit import sources
def optimize_box(m,x,*,speed=1.,steps=240,radius=.009,delta=.0018,degree=2,rule=2.,
        cbounds=None,mp=False,bits=286,mpN=52,freeze=(),lm=True,verbose=False,**options):
    a=perf_counter()
    if not cbounds:delta=0.
    if min(x[:m.e])<.43:radius*=.72
    delta=min(.08*(m.c-1.),delta)
    B=Chart(m,x,rad=radius,crad=delta,degree=degree,rule=rule)
    corr=None
    if mp:
        F,sc=gmpkernel(m,x[:m.n],N=mpN,bits=bits)
        t=m.sums(*m.amps(m.array(x)),F)/sc
        corr=realimag(t-B.ev(x))[m.mask]
    engine=ChartFit(B,x,cbounds=cbounds,freeze=freeze,correct=corr,**options)
    start=engine.x0(lm)
    before=np.linalg.norm(engine.fun(start))
    u,c,opt=engine.run(steps,lm)
    saved=m.export(u);saved['c']=c
    p,_=Natural.load(saved,only=saved['words']);bolster(p,rule)
    r=realimag(p.ev(u))[p.mask]
    diff=abs(r-realimag(B.ev(u,c))[p.mask])
    weighted=np.linalg.norm((r if corr is None else r+corr)*engine.w)
    after=np.linalg.norm(opt.fun[:len(r)])
    ratio=max(max(abs(x[:m.e]-u[:m.e]))/radius,abs(m.c-c)/max(delta,1.e-14))
    if verbose:
        print('  %.2f sec'% (perf_counter()-a),*['%.3g'%z for z in [before,after,weighted,diff.max(),ratio]],'%.10f'%c,np.round(u[:m.e],7),flush=True)
    info=engine.summary(opt)
    info.update(dict(rad=radius,delta=delta,degree=degree,rule=rule,before=before,after=after,exact=weighted,change=ratio,
            peakerr=diff.max(),rms=weighted/np.sqrt(len(r)),maxcorr=0. if corr is None else max(abs(corr)),mp=mp,mpN=mpN))
    return p,u,info
def rotate(q,*,K=12,N=37,ext=6,lowcut=None,high=None,mode='rev',seed=8239,jitter=0.,rule=1.9,
           steps=232,iters=3,charge=True,shift=0.,slope=.078,clip=7.8,move=None,omit=(),guard=.65,mp=False,
           ident='X',verbose=False,heavy='high',degree=2):
    orig,v=Natural.load(q)
    t0=perf_counter()
    if high is None:high=max(orig.H+2.,25.7)
    high=min(high,49.5)
    low=max(.024,min(.56,.6*min(v[:orig.n])))
    if lowcut is None:lowcut=low
    keep=list(range(1,orig.e+1))+list(np.flatnonzero(v[orig.e:orig.n]>=lowcut-1.e-6)+orig.e+1)
    p=Natural(orig.c,orig.k,orig.e,len(keep),K,N,imag=True,dd=True,H=high)
    x=p.from_model(orig,v,keep)
    rng=np.random.default_rng(seed)
    b,y=enrich(p,x,ext,high,K,N,rng,mode=heavy,amp=.34,perturb=jitter,imag=True)
    if ext:
        s=np.arange(p.n,b.n)
        j=s[y[s]<lowcut]
        if len(j):y[j]=rng.uniform(lowcut+.001,high,len(j))
    # Preserve the physical starting entries after changing c.
    startc=np.clip(orig.c+shift,1.0021,1.19999)
    b,y=Natural.load(b.export(y),c=startc)
    sign,anti=orient(q,b,y,mode,rng)
    if anti is not None and ext>0:anti[p.n:]=rng.choice([-1,1],p=[.27,.73],size=ext)
    if sign is not None and mode in ['orb','parity'] and ext>0:sign[p.n:]=rng.choice([-1,1],size=ext)
    m,x,drop=gauged(b,y,sign,anti,rule,omit=omit)
    if move:
        for i,d in move.items():x[i]=v[i]+d
        drop=np.r_[drop,list(move)].astype(int)
    if m.e==3:gr,lim=hold(m,x,guard)
    else:gr,lim=None,0.
    ps=priors(gr,cap=clip,level=.0015)
    def bnd(lo,hi):
        lo[:m.e]=low;lo[m.e:m.n]=lowcut;hi[:m.e]=np.maximum(v[:m.e]+.8,4.1)
    span=(max(1.002,1+.33*(m.c-1)),min(1.2,1.05+1.6*(m.c-1)))
    start=x[:m.n].tolist()
    history=[]
    rad=.011 if not shift and not jitter else .026
    for i in range(iters):
        last=i==iters-1
        g=degree+int(last and degree<3 and charge)
        if i and last:rad=min(.0027,rad)
        delta=rad*(.26 if abs(shift)>.003 and i<2 else .16)
        m,x,stats=optimize_box(m,x,steps=steps,radius=rad,delta=delta,degree=g,rule=rule,
            cbounds=span if charge else None,freeze=drop,mp=last and mp,mpN=max(50,N+12),pri=ps,bounds=bnd,slope=slope,verbose=verbose)
        history.append(dict(**stats,**m.export(x)))
        if stats['peakerr']>stats['exact']*.24:rad*=.34
        elif stats['change']<.35:rad*=.49
    r=extract_stats(m,x,K=K+3,N=min(40,N+1),rule=min(1.45,rule))
    return dict(id=q['id']+ident,parent=q['id'],startc=startc,shift=shift,floating=charge,span=span,mode=mode,
          g=q.get('g'),gid=q.get('gid',815),tid=q.get('tid',621),init=start,keep=list(map(int,keep)),rule=rule,slope=slope,clip=clip,anchor=lowcut,
          floor=low,anti=None if anti is None else anti.tolist(),sign=None if sign is None else sign.tolist(),
          learn='1323' not in omit,move=move,lower=lim,method=heavy,add=ext,seed=seed,
          **m.export(x),**lowinfo(m,x),**r,window=diagnostics(m,x,4.55,15.65),wall=perf_counter()-t0,path=history)
def showrot(q,t0):
    print('%.1fs'%(perf_counter()-t0),q['id'],'%.9f'%q['c'],np.round(q['v'][:3],7),np.round(q['hactive'][3:7],4),
      '%.3g %.3g x%.2f map %.2g'%(q['fit'],q['extra'],q['Xmax'],q['path'][-1]['peakerr']),flush=True)
TRIO=['gap275g0A4B0C7','w022_039ZM0D1','050_105R0F0T0D1']
MANY=TRIO+['w006_036ZM0D1','light584g0A4B0','w012_045ZM0D1','006_081R0F0T0D1','045_104R0F0T0D1']
def scan(w,ns,reps=6,steps=238):
    Q=sources();src=MANY
    out=root/'search'/'loop'/f'initial{w}.jsonl'
    out.parent.mkdir(exist_ok=True)
    done={q['id'] for q in map(json.loads,open(out))} if out.exists() else set()
    t0=perf_counter()
    for j in range(w,reps*len(src),ns):
        q=Q[src[j%len(src)]]
        a=j//len(src)
        if q['id']+'X'+str(a) in done:continue
        cut=None if a%6 in (3,5) else q['v'][2]+(.20 if a%6==1 else .5)
        K=[11,11,12,12,13,13][a%6]
        y=rotate(q,K=K,N=36+int(K>11),ext=5+a%3,mode=['rev','free','rev','free','rev','free'][a%6],
            seed=73923+j,jitter=[0.,0.,.002,.004,.0002,.002][a%6],steps=steps,iters=3+(a%6 in (2,4,5)),
            charge=a%6 in (0,2,3,5),shift=[0.,0.,.004,-.003,0.,-.0018][a%6],lowcut=cut,ident='X'+str(a),
            heavy=['high','hole','high','broad','hole','broad'][a%6],verbose=True)
        with open(out,'a') as f:print(json.dumps(y,allow_nan=False),file=f)
        showrot(y,t0)
if __name__=='__main__':scan(*map(int,sys.argv[1:]))

