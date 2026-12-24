"""Profile and optimize the charge, sharing every coupling across rows.
Optional Z2 and reflection constraints are inferred from the fitted
normalized entries. Use unrestricted fits as separate controls.
"""
from strong import *
from parity import eliminate
def learned(m,v,ext_sign,ext_anti):
    C=m.array(m.pack(v))[:m.k,:,1:]
    def parity_vote(s,w):
        t=np.outer(s[:m.k],s[:m.e])
        score=(w*t[:,:,None]).sum(axis=(0,1))
        out=np.where(score<0.,-1,1)
        out[:m.e]=s
        return out
    sign=parity_vote(ext_sign,abs(C)**2) if ext_sign is not None else np.ones(m.n,dtype=int)
    rev=parity_vote(ext_anti,C.real**2-C.imag**2) if ext_anti is not None else None
    return sign,rev
def evenwords(k,e,s):
    return [key(w) for w in words(k,e) if np.prod(np.array(s)[np.array(w)-1])==1]
def gauged(m,v,sign,anti,rule=2.6,omit=()):
    if sign is None:sign=np.ones(m.n,dtype=int)
    drop=eliminate(m,v,sign,anti)
    keep=evenwords(m.k,m.e,sign)
    m,x=Natural.load(m.export(v),only=keep,omit=omit)
    if rule!='dd':bolster(m,rule)
    return m,x,drop
def extract_stats(a,u,K=None,N=None,rule=2.6,mp=False,bits=280):
    K=a.K+2 if K is None else K
    if N is None:N=a.N
    m,_=Natural.load(a.export(u),K=K,N=N)
    if rule!='dd':bolster(m,rule)
    F,sc=fixedblocks(m,u,mp=mp,bits=bits)
    X,Y=m.amps(m.array(u))
    r=m.ev(u)
    size=abs(X[:,:,None]*F[m.fs]).sum(axis=1)+abs(Y[:,:,None]*F[m.ft]).sum(axis=1)
    strength=np.max(size/sc,axis=1)
    rms=lambda t:float(np.mean(abs(t)**2)**.5)
    stats={}
    for i,w in enumerate(m.words):
        ri=np.linalg.norm(r[i])/max(1e-14,np.linalg.norm(size[i]/sc[i]))
        stats[key(w)]=[rms(r[i,:a.L]),rms(r[i,a.L:]),float(strength[i]),float(ri)]
    return dict(stats=stats,fit=rms(r[:,:a.L]),extra=rms(r[:,a.L:]),nextK=K,nextN=N)
def orient(q,b,x,mode,rng):
    if mode=='free':return None,None
    if mode=='orb':
        s,t=learned(b,x,[-1,1,-1],[1,1,1])
    elif mode=='rev':
        s,t=learned(b,x,None,[1,1,1])
    elif mode=='parity':
        s,t=learned(b,x,[-1,1,-1],None)
    elif mode=='odd':
        s,t=learned(b,x,[-1,1,-1],[1,1,1])
        s[:q['n']]=np.array(q['sign'])
        if q.get('anti') is not None:t[:q['n']]=np.array(q['anti'])
    else:raise ValueError(mode)
    return s,t
def orbitfit(q,i,dc=0.,floating=False,mode='free',steps=260,K=11,N=34,add=0,jitter=0.,lm=True,rule=2.8,
          slope=.079,span=(1.03,1.20),clip=6.9,guard=.58):
    t0=perf_counter()
    a,v=Natural.load(q)
    rng=np.random.default_rng([537911,i,ord(q['id'][0])])
    c=a.c+dc
    cap=max(22.5,a.H)
    b,x=enrich(a,v,add,cap,K,N,rng,mode=['hole','high','broad','split'][i%4],perturb=jitter)
    b,x=Natural.load(b.export(x),c=c)
    sign,anti=orient(q,b,x,mode,rng)
    m,x,drop=gauged(b,x,sign,anti,rule)
    gr,lim=hold(m,x,guard)
    pars=priors(gr,cap=clip,level=.0015)
    floor=max(.026,min(.63,.5*min(v[:a.n])))
    def bnd(lo,hi):
        lo[:m.n]=floor;hi[:m.e]=np.maximum(x[:m.e]+.8,3.8)
    u,cfit,info=runfit(m,x,steps=steps,lm=lm,cbounds=span if floating else None,freeze=drop,pri=pars,
                          eps=4.8e-7,slope=slope,bounds=bnd)
    saved=m.export(u);saved['c']=cfit
    p,_=Natural.load(saved)
    return dict(id=q['id']+'C'+str(i),parent=q['id'],startc=c,floating=floating,span=span,mode=mode,add=add,
        sign=None if sign is None else sign.tolist(),anti=None if anti is None else anti.tolist(),jitter=jitter,init=x[:m.n].tolist(),
        lm=lm,rule=rule,slope=slope,clip=clip,lower=lim,**saved,**info,**lowinfo(p,u),**extract_stats(p,u,rule=rule),wall=perf_counter()-t0)
def printrow(q,t0):
    print('%.1fs'%(perf_counter()-t0),q['id'],'%.7f => %.8f'%(q['startc'],q['c']),q['mode'],np.round(q['v'][:3],6),
          np.round(q['hactive'][:9],6),'%.3g %.3g x%.2f'%(q['fit'],q['extra'],q['Xmax']),flush=True)
def flights(w,ns,reps=10,steps=258):
    P={q['id']:q for q in loadset('calibration/growthB')}
    src=['gap275g0A4B0','light584g0A4B0','gap395g0A4B0','light73g0A10B0']
    path=root/'calibration'/'flight'/f'exp{w}.jsonl'
    done={q['id'] for q in map(json.loads,open(path))} if path.exists() else set()
    t0=perf_counter()
    for j in range(w,reps*len(src),ns):
        q=P[src[j%len(src)]]
        i=j//len(src)
        if q['id']+'C'+str(i) in done:continue
        slope=[.08,.105,.065][i%3]
        mode=('orb' if q['id'].startswith('gap275') else 'rev') if i%4!=3 else 'free'
        dc=[0.,.008,-.013,.0035,.025,-.03,-.006,.012,-.045,.0][i%10]
        ok=i!=0 and (i%10!=9)
        r=orbitfit(q,i,dc=dc,floating=ok,mode=mode,steps=steps,K=11+(i%3==2),N=33 if i%3!=2 else 35,
            add=[2,4,5,0][i%4],jitter=[0.,.002,.004,.0][i%4],lm=i%5!=4,rule=2.9,slope=slope)
        with open(path,'a') as f:print(json.dumps(r,allow_nan=False),file=f)
        printrow(r,t0)
if __name__=='__main__':flights(*map(int,sys.argv[1:]))

