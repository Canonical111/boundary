"""Follow the high-gap starts with stable interpolation for data with
widely separated external weights. The initial boxes are removed.
"""
from largegap import read,quality
from triplefit import *
from safechart import SafeChart,precise_fit
from resolve import ranks
def translate(m,x,options,rad,K,N,mpN,steps=270,degree=2,variables=None,branch=False,high=5.,bits=352,delta=0.):
    if variables is None:variables=list(range(m.e))
    T=SafeChart(m,x,rad,variables,degree=degree,high=high,mpN=mpN,bits=bits,crad=delta,rule=.18)
    E=Fast(T,x,**options)
    u,c,opt=E.run(steps)
    info=E.summary(opt)
    approx=T.ev(u,c)
    q,v=Natural.load(m.export(u),only=[key(w) for w in m.words],c=c)
    info.update(rad=float(rad),degr=degree,delta=delta,ratio=float(np.max(abs(x[:m.e]-u[:m.e]))/rad),
                fast_rms=float(np.mean(abs(approx)**2)**.5),mpN=mpN,mpidx=T.need.tolist())
    return q,v,info
def polish_a(seed0,tag,*,steps=358,cycles=4,K=11,N=39,mpN=48,degree=2,add=4,H=32.,mode='rev',seed=981032,
      gap=None,radius=.064,slope=.078,jitter=0.,fixed=(),maxx=9.6,level=.001,reg=1e-10,verbose=False,weights=None,
      free_c=False,mp_high=5.,charge=None,guard=.25):
    t0=perf_counter()
    if gap is None:gap=seed0['v'][1]+guard
    m,x,meta,opt=startmodel(seed0,K,N,H,add,mode,seed,rule=.18,jitter=jitter,cut=gap,
          slope=slope,fix=fixed,cap=maxx,clamp=maxx+.8,pen=level,reg=reg,dropweak=.003,charge=charge)
    first=m.export(x)
    variables=sorted(set(range(m.e))-set(fixed))
    if weights:
        w=np.array([weights.get(key(t),1.) for t in m.words])
        opt['weights']=w[:,None]*np.exp(-slope*np.arange(2*K))
    if free_c:opt['cbounds']=(1.01,1.20)
    history=[]
    rad=radius
    for j in range(cycles):
        if j==cycles-1:rad=min(.0011,rad)
        d=degree+int(rad>.038 and degree==2)
        delta=.14*rad if free_c else 0.
        m,x,d0=translate(m,x,opt,rad,K,N,mpN,steps,d,variables,high=mp_high,delta=delta)
        history.append(dict(**d0,**m.export(x)))
        if verbose:print('step',j,'%.1fs'%(perf_counter()-t0),'fit %.3g change%.3g'%(d0['fast_rms'],d0['ratio']),m.c,np.round(x[:m.e],7),flush=True)
        if d0['ratio']<.07:rad*=.28
        elif d0['ratio']<.52:rad*=.55
        else:rad*=.84
        rad=np.clip(rad,8e-6,max(radius,.0028))
    R=precise_fit(m,x,K=3,N=max(56,mpN+6))
    v=m.array(x);H0=x[:m.n]
    wt=np.linalg.norm(m.array(m.pack(x))[:m.k,:,1:],axis=(0,1))
    seen=sorted(H0[wt>.35])
    q=dict(id=seed0['id']+tag,parent=seed0['id'],startc=seed0['c'],floating=free_c,**meta,**m.export(x),
           **R,init=first,weights=weights,path=history,sec=perf_counter()-t0,visible=seen,energy=wt.tolist(),
           C1=[float(v[0,0,i].real) for i in [1,2]],Crest=[float(v[1,0,2].real),float(v[1,1,2].real)],
           counts=ranks(m,x,lo=4.55,hi=15.65),Xmax=float(max(abs(m.pack(x)[m.n:]))))
    print(q['id'],'%.1fs'%q['sec'],'K',K,'n',m.n,'%.8f'%m.c,np.round(q['visible'][:6],6),
          '%.2g %.2g X%.3g'%(q['fit'],q['extra'],q['Xmax']),np.round(q['C1'],7),flush=True)
    return q
def path(t,tag,batch=0):
    f=root/('calibration' if not batch else 'search')/'largefollow';f.mkdir(exist_ok=True,parents=True)
    return f/f'l{batch:03d}_{t:04d}_{tag}.jsonl'
def readrows(t,tag='A',batch=0):
    f=path(t,tag,batch)
    if f.exists():return list(map(json.loads,open(f)))
    return []
def sequence(q,tag='A',steps=373,cycles=4,last=3,verbose=False):
    t=q['tid'];batch=q['gid']
    series=[(10,38,47,31.9,5,.103,.086,9.3),(12,42,51,34.,5,.049,.092,10.5),
            (14,45,56,37.,6,.019,.106,12.4),(16,47,60,41.,8,.009,.112,14.6),
            (18,51,65,46.,9,.005,.12,16.3)]
    p=q
    done=readrows(t,tag,batch)
    for j,(K,N,mpN,H,add,r,s,cap) in enumerate(series[:last+1]):
        if j<len(done):p=done[j];continue
        w=None
        if tag in ('A','C','F'):
            w={'1111':1.,'1112':4.2,'1122':1.38,'1212':6.3,'1222':4.2,'2222':1.}
        mode='rev' if tag not in ('F','U') else 'free'
        seed=401498+47*ord(tag)+71*t+13*j
        u=polish_a(p,tag+str(j),steps=steps,cycles=cycles,K=K,N=N,mpN=mpN,H=max(H,p['H']),add=add,
                  radius=r,mode=mode,seed=seed,weights=w,slope=s,maxx=cap,verbose=verbose,
                  free_c=tag=='C',gap=max(.55,q['v'][1]+.045) if tag!='L' else None,
                  jitter=.021 if tag in ('F','C') and j==0 else .0)
        u.update(id=q['id']+tag+str(j),origin=q['id'],trial=t,batch=batch,scheme=tag,phase=j)
        record(path(t,tag,batch),u)
        p=u
        if p['fit']>.08:break
    return p
def run(sel='182,264,8',tag='A',last=2,steps=353,cycles=4,batch=0,verbose=1):
    last,steps,cycles,batch,verbose=map(int,[last,steps,cycles,batch,verbose])
    Q={r['tid']:r for r in read(batch)}
    for j in map(int,sel.split(',')):
        q=Q[j]
        print('begin',q['id'],'k',q['k'],np.round(q['start'][:4],5),np.round(q['hactive'][:6],5),flush=True)
        try:sequence(q,tag,steps,cycles,last,verbose)
        except Exception:traceback.print_exc()
if __name__=='__main__':run(*sys.argv[1:])
