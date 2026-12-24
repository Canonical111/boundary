"""Matched stability diagnostics.

At a fixed charge, remove the first visible upper-buffer pole with a gap
above its position. Separately hold each low weight at a displaced position,
or scan the charge with all low levels free. Every trial reoptimizes the
common tensor and the remaining levels. A selectable buffer gap avoids
substitution by a second, nearly identical, promoted level. The search
remains local. Accurate non-chart validation is stored for each fit.
"""
from loop import *
from gauss import gauss
class Fast(ChartFit):
    def run(self,steps=400,lm=True,tol=4e-11):
        t=perf_counter()
        x=self.x0(True)
        opt=gauss(self.fun,x,self.jac,max_nfev=steps,ftol=tol,xtol=tol,gtol=5.e-15,shift=1.e-7,base=2.e-7)
        self.unpack(opt.x)
        self.setc(self.c)
        self.elapsed=perf_counter()-t
        return self.v.copy(),float(self.c),opt
def box(m,x,rad,steps,options,degree=2,rule=1.85,deltac=0.,correct=None,engine_type=Fast):
    B=Chart(m,x,rad=rad,crad=deltac,degree=degree,rule=rule)
    E=engine_type(B,x,**options,correct=correct)
    u,c,opt=E.run(steps)
    p,_=Natural.load(m.export(u),only=[key(w) for w in m.words],c=c)
    bolster(p,rule)
    approx=B.ev(u,c)
    ref=p.ev(u)
    ratio=np.max(abs(x[:m.e]-u[:m.e])/rad)
    if deltac:ratio=max(ratio,abs(c-m.c)/deltac)
    info=E.summary(opt)
    info.update(dict(rad=rad,degree=degree,delta=deltac,ratio=ratio,approx=float(abs(approx).max()),
                      peak=float(abs(ref).max()),worst=float(abs(approx-ref).max()),rms=np.mean(abs(ref)**2)**.5))
    return p,u,info
def profile(q,tag,*,shift=0.,index=-1,offset=0.,delete=False,extra=2,threshold=.26,seed=1332452,mode='rev',
         nstep=187,cycles=4,K=11,N=36,rule=1.85,mp=False,boost=0,verbose=False):
    a,v=Natural.load(q)
    assert a.e==3
    c=np.clip(a.c+shift,1.0021,1.19999)
    t0=perf_counter()
    rng=np.random.default_rng(seed)
    guard=max(.022,min(.56,.54*min(v[:a.n])))
    base=v[2]+threshold if threshold is not None else guard
    first=min(v[3:a.n][v[3:a.n]>=base])
    cut=max(base,first+.145 if delete else base)
    select=[1,2,3]+list(map(int,np.flatnonzero(v[3:a.n]>=cut)+4))
    target=a.n+extra
    add=target-len(select)
    H=max(a.H,24.5)+boost
    b=Natural(c,a.k,a.e,target,K,N,imag=True,dd=True,H=H)
    y=rng.normal(size=b.nx)*.31
    y[:len(select)]=v[np.array(select)-1]
    y[len(select):target]=np.sort(rng.uniform(max(cut+.001,H-5.2),H,add))
    x=b.from_model(a,v,select+[0]*add,defaults=b.unpack(y))
    if index>=0:x[index]=v[index]+offset
    sign,anti=orient(q,b,x,mode,rng)
    if anti is not None:anti[len(select):]=rng.choice([-1,1],p=[.35,.65],size=add)
    m,x,drop=gauged(b,x,sign,anti,rule)
    if index>=0:drop=np.r_[drop,index].astype(int)
    gr,lim=hold(m,x,.60)
    p=priors(gr,cap=7.65,level=.0015)
    def bnd(lo,hi):
        lo[:m.n]=guard;lo[3:m.n]=cut;hi[:3]=np.maximum(4.,v[:3]+.8)
    options=dict(freeze=drop,pri=p,slope=.078,bounds=bnd)
    init=x[:m.n].tolist()
    path=[]
    r=max(.008,2.2*abs(offset),min(.052,15.*abs(shift)))
    if delete:r=.075
    for i in range(cycles):
        if i==cycles-1:r=min(r,.004)
        m,x,d=box(m,x,r,nstep,options,degree=3 if r>.022 else 2,rule=rule)
        path.append(dict(**d,**m.export(x)))
        if verbose:print(i,'%.1fs'%(perf_counter()-t0),'%.3g %.3g %.3g'%(d['rms'],d['worst'],d['ratio']),m.c,x[:3],flush=True)
        if d['worst']>.2*d['peak']:r*=.35
        elif d['ratio']<.31:r*=.55
    r=extract_stats(m,x,K=K+3,N=54 if mp else 37,rule=1.50,mp=mp)
    return dict(id=q['id']+tag,parent=q['id'],startc=a.c,shift=shift,index=index,displacement=offset,deleted=delete,
          old4=first,cut=cut,threshold=threshold,mode=mode,seed=seed,extra_n=extra,lower=lim,init=init,select=select,
          **m.export(x),**lowinfo(m,x),**r,window=diagnostics(m,x,4.55,15.65),elapsed=perf_counter()-t0,path=path)
def runs(group='local',w=0,ns=1,steps=166):
    Q=sources()
    t0=perf_counter()
    if group=='local':
        src=TRIO
        ids=[{},dict(index=0,offset=.018),dict(index=1,offset=-.026),dict(index=2,offset=.042),dict(delete=True),
                     dict(index=2,offset=-.042),dict(index=1,offset=.026),dict(index=0,offset=-.018)]
    elif group=='charge':
        src=TRIO+['w006_036ZM0D1']
        ids=[dict(shift=s) for s in [0.,-.00018,.00018,-.00066,.00066,-.0025,.0025,-.006,.006]]
    elif group=='loose':
        src=TRIO
        ids=[dict(threshold=None,mode='free',extra=4,**k) for k in [{},dict(index=0,offset=.018),dict(index=1,offset=-.026),dict(index=2,offset=.042)]]
    else:raise ValueError(group)
    path=root/'search'/'profile'/f'{group}{w}.jsonl'
    path.parent.mkdir(exist_ok=True)
    done=set(q['id'] for q in loadset('search/profile'))
    for i in range(int(w),len(ids)*len(src),int(ns)):
        q=Q[src[i%len(src)]]
        j=i//len(src)
        tag='P'+group+str(j)
        if q['id']+tag in done:continue
        row=profile(q,tag,nstep=int(steps),**ids[j])
        with open(path,'a') as f:print(json.dumps(row,allow_nan=False),file=f)
        print('%.1fs'%(perf_counter()-t0),row['id'],'%.9f'%row['c'],np.round(row['v'][:3],6),np.round(row['hactive'][3:6],5),
          *['%.2g'%z for z in [row['fit'],row['extra'],row['path'][-1]['worst'],row['Xmax'],row['minsep']]],flush=True)
if __name__=='__main__':runs(*sys.argv[1:])

