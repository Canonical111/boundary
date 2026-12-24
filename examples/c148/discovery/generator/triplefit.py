"""Simultaneous moving-label solution of all three generating rows.
A local polynomial approximation in the external data is renewed after each
pass. Final scores are obtained by fresh recursion without interpolation.
The proximity of weak same-charge directions is left unconstrained.
"""
from bridges import *
import traceback
def startmodel(q,K,N,H,add,mode,seed,amp=.16,method='high',cut=None,dropweak=None,jitter=0.,charge=None,
               omit=(),guard=.56,cap=8.5,pen=.0015,clamp=9.0,reg=1.e-10,rule=1.6,slope=.078,fix=(),qfix=None,force_even=None):
    a,v=Natural.load(q)
    rng=np.random.default_rng(seed)
    if H is None:H=a.H
    low=max(.021,min(.57,.48*min(v[:a.n])))
    if cut is None:cut=low
    keep=np.ones(a.n,bool)
    keep[a.e:]=(v[a.e:a.n]>cut-1.e-7)&(v[a.e:a.n]<=H+.00001)
    if dropweak:
        amp0=np.linalg.norm(a.array(a.pack(v))[:,:,1:],axis=(0,1))
        keep[a.e:]&=amp0[a.e:]>dropweak
    sel=np.flatnonzero(keep)+1
    n0=len(sel)
    m=Natural(charge if charge is not None else a.c,a.k,a.e,n0+add,K,N,imag=True,dd=True,H=H)
    y=rng.normal(size=m.nx)*amp
    y[:n0]=v[sel-1]
    if add:
        lo=max(cut,np.percentile(y[:n0],63))
        if method=='hole':
            left=max(cut,max(y[:a.e])+.1)
            for i in range(n0,m.n):
                edges=np.sort(np.r_[left,y[:i][y[:i]>left],H])
                w=np.diff(edges)
                t=rng.choice(len(w),p=w*w/(w@w))
                y[i]=rng.uniform(.8*edges[t]+.2*edges[t+1],.2*edges[t]+.8*edges[t+1])
        elif method=='split':y[n0:m.n]=np.clip(rng.choice(y[a.e:n0],add)+rng.normal(size=add)*.14,cut+.003,H-.003)
        elif method=='high':y[n0:m.n]=np.sort(rng.uniform(lo,H,add))
        else:y[n0:m.n]=np.sort(rng.uniform(cut,H,add))
    x=m.from_model(a,v,sel.tolist()+[0]*add,defaults=m.unpack(y))
    y=m.pack(x)
    y[m.n:]=np.clip(y[m.n:],-clamp,clamp)
    if jitter:
        y[:m.n]+=rng.normal(size=m.n)*jitter
        y[m.n:]+=rng.normal(size=m.nx-m.n)*jitter*.28
        y[m.e:m.n]=np.clip(y[m.e:m.n],cut+.005,H-.005)
    x=m.unpack(y)
    if mode=='free':sign=anti=None
    elif mode=='colors':
        sign=np.ones(m.n,dtype=int);anti=sign.copy()
        sign[:n0]=np.array(q['sign'])[sel-1]
        anti[:n0]=np.array(q['anti'])[sel-1]
        if add:
            sign[n0:]=rng.choice([-1,1],p=[.44,.56],size=add)
            if add>=3:sign[n0:n0+3]=[1,-1,1]
    elif m.e==3:sign,anti=orient(q,m,x,mode,rng)
    else:
        extanti=np.ones(m.e,dtype=int) if isinstance(mode,str) else np.array(mode)
        sign,anti=learned(m,x,None,extanti)
    if add and anti is not None:anti[n0:]=rng.choice([-1,1],p=[.31,.69],size=add)
    if mode=='colors' and add:
        # For opposite-parity generators and e=2 the even products are AA
        # and BB, hence all newly created even columns can be real. With
        # more probes an independent reflection-odd even column is allowed.
        if force_even is None:force_even=(m.e==2)
        if force_even:anti[sign>0]=1
    if add and sign is not None and mode in ['orb','parity']:sign[n0:]=rng.choice([-1,1],size=add)
    m,x,drop=gauged(m,x,sign,anti,rule,omit=omit)
    if qfix is not None:
        p,z=Natural.load(qfix)
        x[:p.e]=z[:p.e]
        extra=list(range(p.e))
        for t,i in m.keys.items():
            if t[2]<=p.e and t in p.keys:
                x[i]=z[p.keys[t]]
                extra.append(i)
        drop=np.unique(np.r_[drop,extra]).astype(int)
    drop=np.unique(np.r_[drop,np.asarray(fix,dtype=int)]).astype(int)
    if guard and a.e>=3:g,lim=hold(m,x,guard)
    else:g=None;lim=None
    prior=priors(g,cap=cap,level=pen)
    def bnd(lo,hi):
        lo[:m.e]=low;lo[m.e:m.n]=cut;hi[:m.e]=np.maximum(x[:m.e]+.8,4.2)
        if cut>v[m.e-1]+.09:hi[m.e-1]=min(hi[m.e-1],cut-.025)
    options=dict(freeze=drop,pri=prior,slope=slope,bounds=bnd,regularizer=reg)
    settings=dict(sign=None if sign is None else sign.tolist(),anti=None if anti is None else anti.tolist(),guard=guard,force_even=force_even,
                  floor=low,lower=lim,cut=cut,sel=sel.tolist(),mode=mode,seed=seed,cap=cap,pen=pen,reg=reg,rule=rule,
                  jitter=jitter,omit=list(omit),slope=slope,add=add,amp=amp,method=method,drop=drop.tolist())
    return m,x,settings,options
def move(m,x,rad,steps,options,degree=2,rule=1.65,deltac=0.,mpN=None,bits=280,errscale=0.,engine=Fast):
    tic=perf_counter()
    T=Chart(m,x,rad=rad,crad=deltac,degree=degree,rule=rule)
    corr=None
    if mpN:
        F,sc=gmpkernel(m,x[:m.n],N=mpN,bits=bits)
        truth=m.sums(*m.amps(m.array(x)),F)/sc
        corr=realimag(truth-T.ev(x))[m.mask]
    E=engine(T,x,**options,correct=corr)
    st=E.x0(True)
    begin=np.linalg.norm(E.fun(st))
    u,c,opt=E.run(steps)
    p,_=Natural.load(m.export(u),only=[key(w) for w in m.words],c=c)
    bolster(p,rule)
    approx=realimag(T.ev(u,c))[p.mask]
    ref=realimag(p.ev(u))[p.mask]
    d=abs(ref-approx)
    ratio=np.max(abs(x[:m.e]-u[:m.e])/np.array(rad))
    if deltac:ratio=max(ratio,abs(c-m.c)/deltac)
    info=E.summary(opt)
    stat=lambda w:float(np.linalg.norm(w)/np.sqrt(len(w)))
    info.update(dict(rad=np.asarray(rad).tolist(),degree=degree,delta=deltac,ratio=ratio,approx=max(abs(approx)),
               peak=max(abs(ref)),worst=max(d),rms=stat(ref),before=begin,after=np.linalg.norm(opt.fun),
               err=stat(d*E.w),weighted=stat(ref*E.w),mpN=mpN,maxcorr=max(abs(corr)) if corr is not None else 0.,
               sec_total=perf_counter()-tic,status=int(opt.status)))
    return p,u,info
def polish(q,tag,*,steps=300,cycles=4,K=11,N=36,H=None,add=5,mode='rev',seed=285014,rule=1.65,floatc=False,
            degree=2,radius=.014,mp=0,validateMP=False,bits=286,refresh=1.,verbose=True,**kw):
    t0=perf_counter()
    m,x,settings,opt=startmodel(q,K,N,H,add,mode,seed,rule=rule,**kw)
    init=m.export(x)
    span=(max(1.002,1+.28*(m.c-1)),min(1.20,1.05+1.6*(m.c-1)))
    if floatc:opt['cbounds']=span
    history=[];rad=radius
    for i in range(cycles):
        if i and i==cycles-1:rad=min(.0019,rad)
        dc=min(.19*rad,.08*(m.c-1)) if floatc else 0.
        deg=degree+int(rad>.022 and degree<3)
        mpN=max(51,m.N+13) if i>=cycles-mp else None
        m,x,d=move(m,x,rad,steps,opt,degree=deg,rule=rule,deltac=dc,mpN=mpN,bits=bits)
        history.append(dict(**d,**m.export(x)))
        if verbose:print(' cycle',i,'%.1fs'%(perf_counter()-t0),'%.3g > %.3g change %.3g err %.2g + %.2g'%(d['before'],d['after'],d['ratio'],d['worst'],d['maxcorr']),f'{m.c:.10f}',np.round(x[:m.e],7),flush=True)
        if d['worst']>.32*d['peak']:rad*=.28
        elif d['ratio']<.18:rad*=.38
        elif d['ratio']<.44:rad*=.7
        rad=np.clip(rad*refresh,.00004,max(radius,.0028))
    R=extract_stats(m,x,K=K+3,N=max(54,N+15) if validateMP else min(N+1,39),mp=validateMP,bits=bits,rule=min(1.55,rule))
    return dict(id=q['id']+tag,parent=q['id'],startc=q['c'],floating=floatc,**settings,init=init,**m.export(x),**R,
        **lowinfo(m,x),window=diagnostics(m,x,4.55,15.65),elapsed=perf_counter()-t0,path=history,validationMP=validateMP)
def logfit(z,t0):
    a,u=Natural.load(z)
    print('%.1fs'%(perf_counter()-t0),z['id'],'n',a.n,'c %.9f'%a.c,'h',np.round(np.sort(u[:a.n])[:7],6),
        'fit %.3g next %.3g x%.2f C333 %.6g'%(z['fit'],z['extra'],z['Xmax'],a.array(u)[2,2,3].real),flush=True)
def record(path,z):
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open('a') as f:print(json.dumps(z,allow_nan=False),file=f)
def run(w=0,ns=1,steps=246,cycle=3,n=4,base='pilot',count=4):
    w,ns,steps,cycle,n,count=map(int,[w,ns,steps,cycle,n,count])
    Q=sources()
    t0=perf_counter()
    path=root/'search'/'triple'/(base+str(w)+'.jsonl')
    done={q['id'] for q in loadset('search/triple')} if path.parent.exists() else set()
    for j in range(w,n*count,ns):
        idx=j%count
        i=j//count
        name=PARENTS[idx]+'V'+str([1,0,1,1,2,0][i%6])
        q=Q.get(name)
        if q is None:continue
        tag=base+str(i)
        if name+tag in done:continue
        print('begin',name+tag,flush=True)
        try:
            u=produce(q,i=0,K=q['K'],N=35,nodes=80,price=1.e-6,verbose=True)
            st=dict(add=[3,7,5,8,7,6][i%6],mode=['free','rev','rev','free','rev','free'][i%6],
                    method=['high','hole','high','split','hole','high'][i%6],guard=.6,
                    cut=q['v'][2]+(.20 if i%6!=3 else -.28),cap=8.25,pen=.0015,jitter=.0004*int(i%6==2),
                    seed=330011+91*j,rule=1.75,reg=1e-10)
            shift=i%6 in (1,2,3,4)
            z=polish(u,tag,K=[10,11,11,11,12,12][i%6],N=37,H=29.2,steps=steps,cycles=cycle,
                          floatc=shift,mp=0,validateMP=False,radius=.009,**st)
            z.update(id=name+tag,parent=name,cone=u)
            record(path,z);logfit(z,t0)
        except Exception:
            traceback.print_exc()
if __name__=='__main__':run(*sys.argv[1:])

