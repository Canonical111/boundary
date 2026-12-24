"""Use the 33 amplitude obtained from the two generating rows. Test on
1333, 2333, 3333. Then allow a refit on the mixed tests (or all products).
A fixed gap above the third species is a configurable sparsity assumption.
"""
from adaptive import *
def lift(q,K,N,cut=.0002,slope=.08,mp=False,bits=280,rule=2.1):
    m,u=Natural.load(q)
    M=Natural(m.c,3,3,m.n,K,N,imag=True,dd=True,H=m.H,only=['1133','1233','2233','1333','2333','3333'])
    x=M.from_model(m,u)
    new=np.array([pos for z,pos in M.keys.items() if z[:2]==(3,3)])
    x[new]=0.
    y=M.pack(x)
    bolster(M,rule)
    F,sc=fixedblocks(M,x,mp,bits)
    r,J=M.ev(x,True,[])
    J=M.applyjac(y,J)
    train=np.array([w.count(3)==2 for w in M.words])[M.mask//(2*M.L)]
    wt=np.exp(-slope*(M.mask//2%M.L))*train
    a=J[:,new]*wt[:,None]
    b=-r*wt
    U,s,V=np.linalg.svd(a,full_matrices=False)
    mu=(cut*s[0])**2
    t=s/(s*s+mu)
    z=V.T@(t*(U.T@b))
    y[new]=z
    v=M.unpack(y)
    trainres=np.linalg.norm(a@z-b)/max(1e-14,np.linalg.norm(b))
    resid=M.ev(v)
    X,Y=M.amps(M.array(v))
    size=abs(X[:,:,None]*F[M.fs]).sum(axis=1)+abs(Y[:,:,None]*F[M.ft]).sum(axis=1)
    strength=np.max(size/sc,axis=1)
    stats={}
    for i,w in enumerate(M.words):
        r=resid[i];ri=np.linalg.norm(r)/np.maximum(1e-15,np.linalg.norm(size[i]/sc[i]))
        stats[key(w)]=[float(np.mean(abs(r)**2)**.5),float(strength[i]),float(ri)]
    return dict(id=q['id']+'U',parent=q['id'],stats=stats,trainres=trainres,rank=float(t@s),**M.export(v),
        bits=bits,mp=mp,cut=cut,slope=slope,C333=v[new[0]],Xmax=np.max(abs(z)),C33=M.array(v)[2,2,:].real.tolist(),
        X33=M.array(y)[2,2,:].real.tolist(),singular=s.tolist(),leverage=np.sum((t*s)*V[:,0]**2))
def sparse(q,threshold):
    b,v=Natural.load(q)
    keep=list(range(1,4))+list(np.flatnonzero(v[3:b.n]>threshold+.00001)+4)
    m=Natural(b.c,b.k,3,len(keep),b.K,b.N,imag=True,dd=True,H=b.H)
    x=m.from_model(b,v,keep)
    return dict(id=q['id'],**m.export(x))
def stride(q,i,*,stage='V',steps=390,learn='mix',charge=False,only=None,guard=.6,buffer=.28,extraK=0,rule=2.0,extra=5,dc=0.,seed=883810):
    t0=perf_counter()
    a,v=Natural.load(q)
    low=max(.024,min(.56,.57*min(v[:a.n])))
    gap=((v[2]+buffer) if buffer is not None else low)
    z=sparse(q,gap)
    c=np.clip(a.c+dc,1.0021,1.1999)
    K=(10 if i%4!=3 else 11)+extraK
    N=min(39,nmax(c)+int(K>10)+int(max(v[:3])>3.1)+int(max(v[:3])>4.1))
    omit={'mix':('3333',),'pair':('3333','1333','2333'),'all':()}[learn]
    pred=lift(z,K,N,cut=[.00001,.0001,.00004][i%3],rule=rule)
    p,u=Natural.load(pred)
    H=max(23.4,min(29.5,p.H+2.6))
    rng=np.random.default_rng([seed,q.get('gid',815),q.get('tid',621),i,ord(stage)])
    mode=['high','hole','broad','split'][i%4]
    b,x=enrich(p,u,extra,H,K,N,rng,mode=mode,amp=.32,perturb=.002*int(i%4==3),imag=True)
    b,x=Natural.load(b.export(x),c=c)
    subspace=only or ('rev' if i%4 in [0,2] else 'free')
    sign,anti=orient(q,b,x,subspace,rng)
    if anti is not None:anti[p.n:]=rng.choice([-1,1],p=[.30,.70],size=extra)
    if extra:
        newH=np.maximum(x[p.n:b.n],gap+.02)
        x[p.n:b.n]=np.where(newH==gap+.02,rng.uniform(gap,H,extra),newH)
    m,x,drop=gauged(b,x,sign,anti,rule,omit=omit)
    gr,lim=hold(m,x,guard)
    def bnd(lo,hi):
        lo[:m.e]=low;lo[m.e:m.n]=gap;hi[:m.e]=np.maximum(x[:m.e]+.8,3.8)
        if buffer is not None:hi[2]=min(hi[2],max(v[2]+.16,gap-.04))
    span=(max(1.002,1+.32*(c-1)),min(1.2,1.05+1.6*(c-1)))
    slope=[.061,.088,.109,.081][i%4]
    clip=[7.55,7.05,6.45,7.85][i%4]
    lm=i%4 not in (2,)
    ps=priors(gr,cap=clip,level=.0022)
    u,cfit,info=runfit(m,x,steps=steps,lm=lm,cbounds=span if charge else None,freeze=drop,pri=ps,
                          eps=8.e-7,slope=slope,bounds=bnd)
    saved=m.export(u);saved['c']=cfit
    p,_=Natural.load(saved)
    r=extract_stats(p,u,K=K+2,N=min(N+2,39),rule=min(1.7,rule))
    return dict(id=q['id']+stage+str(i),parent=q['id'],startc=c,floating=charge,span=span,g=q.get('g'),gid=q.get('gid',815),tid=q.get('tid',621),
                mode=subspace,init=x[:p.n].tolist(),lm=lm,rule=rule,slope=slope,clip=clip,anchor=gap,floor=low,extra_n=extra,dc=dc,
                anti=anti.tolist() if anti is not None else None,learn=learn,lower=lim,pred=pred,C333=u[p.keys[(3,3,3)]],
                coeffnorm=np.linalg.norm([u[pos] for key,pos in p.keys.items() if key[2]==3 and key[1]<=2]),
                **saved,**info,**lowinfo(p,u),**r,window=diagnostics(p,u,4.55,15.65),wall=perf_counter()-t0)
def display(q,begin):
    A=q['stats'];na=[k for k in q['words'] if k!='3333']
    b=q['pred']
    print('%.1fs'%(perf_counter()-begin),q['id'],'%.9f'%q['c'],np.round(q['v'][:3],6),
          *[f"{a:.3g}" for a in (max(A[t][0] for t in na),max(A[t][1] for t in na),A['3333'][0],A['3333'][1],A['3333'][3],
                b['C333'],q['C333'],q['Xmax'],q['minsep'])],flush=True)
def pilots(w,ns,reps=4,steps=410):
    t0=perf_counter()
    Q={q['id']:q for base in ['calibration/flight','search/adaptive','search/new3','calibration/growthB','search/joint'] for q in loadset(base)}
    src=['gap275g0A4B0C7','w022_039ZM0D0','w012_045ZM0D0','050_105R0F0T0D1','w006_036ZM0','light584g0A4B0','w006_042ZM2','006_081R0F0T0D1']
    path=root/'search'/'stride'/f'initial{w}.jsonl'
    path.parent.mkdir(exist_ok=True)
    done={q['id'] for q in map(json.loads,open(path))} if path.exists() else set()
    for j in range(w,reps*len(src),ns):
        q=Q[src[j%len(src)]]
        i=j//len(src)
        if q['id']+'V'+str(i) in done:continue
        row=stride(q,i,steps=steps,extra=[4,6,6,5][i%4],learn=['mix','mix','all','all'][i%4],
              charge=i%4 in (2,3),buffer=[.23,.57,.53,None][i%4],dc=[0.,0.,.004,-.003][i%4])
        with open(path,'a') as f:print(json.dumps(row,allow_nan=False),file=f)
        display(row,t0)
if __name__=='__main__':pilots(*map(int,sys.argv[1:]))

