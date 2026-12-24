"""Fixed count windows for proposals informed by Cardy asymptotics.
Weights move independently inside each window. No fixed high grid or
quantile centers. Apply soft constraints to the size of squared X only
after grouping the entire upper window. Only diagonal mean contractions
continue above the cutoff. These are selection hypotheses at finite h.
"""
from tier3 import *
G=[.085,.146,.213,.286,.368,.485,.643,.835]
def density(m,g,L,H):
    a=np.sqrt(L-m.d);b=np.sqrt(H-m.d)
    return float(cardy.count(m.c,g,a,b))
def diagnostics(m,v,low,H,selected=None):
    """Estimate count and amplitude scales with explicitly specified
    selections. Missing copies spoil the separate scale interpretations."""
    X=m.array(m.pack(v))[:m.k,:m.k,1:]
    S=np.linalg.norm(X,axis=(0,1))
    w=(v[:m.n]>=low-1e-8)&(v[:m.n]<=H+1.e-8)
    if selected is not None:w&=np.array(selected,dtype=bool)
    I=density(m,1,low,H)
    n=int(w.sum())
    xx=(abs(X[:,:,w])**2).sum(axis=-1)
    k=m.k
    norm=xx.mean()
    amp=None if not norm or n==0 else float(np.sqrt(n/norm))
    return dict(nwin=n,I=I,countg=float(np.sqrt(n/I)),ampg=amp,powers=xx.tolist(),power_ratio=norm/I,
          perpair=(xx/I).tolist(),neff=float((S[w]@S[w])**2/max(1e-150,(S[w]**4).sum())),onedge=int(sum(w&((v[:m.n]<low+.002)|(v[:m.n]>H-.002)))))
def cost_win(m,nlo,g,H0,smooth=.006,capscale=3.5):
    """Mean-square deviations are softened to allow large fluctuations.
    For 0 upper states the window furnishes no amplitude information.
    """
    top=density(m,1.,H0,m.H)
    expected=top*g*g
    pairs=list(it.combinations_with_replacement(range(1,m.k+1),2))
    loc=[np.array([j-m.n for key,j in m.keys.items() if key[:2]==ab and key[2]>nlo],dtype=int) for ab in pairs]
    high=(m.indices[:,-1]+1)>nlo
    cap=np.where(high,max(5.,capscale/g),max(9.,2.8/g))
    if m.n==nlo:loc=[]
    def pen(m,v):
        x=m.pack(v)[m.n:]
        vals,d=m.kinematics(v[:m.n])
        t=np.maximum(0.,abs(x)-cap)
        r=list(.5*.003*(t/cap)**2)
        jac=list(np.diag(np.sign(x)*.003*t/cap**2))
        for ids in loc:
            w=np.linalg.norm(x[ids])/np.sqrt(top)
            # Compare a whole bin, including fluctuations in the count.
            a=1.-min(.96,1.35/np.sqrt(max(1.,expected)))
            b=1.+min(1.75,2.1/np.sqrt(max(1.,expected)))
            diff=w-np.clip(w,a,b)
            r.append(.5*smooth*diff**2)
            grad=np.zeros_like(x)
            grad[ids]=smooth*diff*x[ids]/max(1e-12,w*top)
            jac.append(grad)
        J=np.array(jac)
        return np.array(r),np.hstack([-(J*x)@d,J/vals])
    return pen
def random_win(c,i,j,reps=8,seed=SEED+789):
    rng=np.random.default_rng([seed,i,j])
    u=qmc.Sobol(11,scramble=True,seed=seed+193*i).random_base2(int(np.ceil(np.log2(len(G)*reps))))[j]
    g=G[j//reps]
    L=[4.55,5.75,6.6][j%3];H=[15.65,17.35][j%2]
    d=(c-1)/24
    I=cardy.count(c,1.,np.sqrt(L-d),np.sqrt(H-d))
    mu=g*g*I
    if mu>21:return None
    if j%4==0:nh=int(round(mu))
    elif j%4==1:nh=int(rng.poisson(mu))
    else:nh=max(1,int(round(mu+(u[0]-.5)*2.65*np.sqrt(mu+1.))))
    if nh>23:return None
    nl=2+int(u[1]*5)
    n=nl+nh
    h1=.042+u[2]*1.73 if u[3]<.59 else .87+u[2]*1.37
    h2=h1+.065+(2.88-h1)*u[4]
    new=np.sort(rng.uniform(h2,L,nl-2))
    pp=np.linspace(np.sqrt(L-d),np.sqrt(H-d),601)
    pheavy=np.interp(np.sort(rng.random(nh))*I,cardy.count(c,1.,pp[0],pp),pp)
    h=np.r_[h1,h2,new,d+pheavy**2]
    slope=.018+.126*u[5]
    m=Natural(c,2,2,n,7,26 if c<1.014 else 28,imag=True,dd=True,H=H)
    y=rng.normal(size=m.nx)*(.2+.85*u[6])/max(.26,g)
    y[:n]=h
    v=m.unpack(y)
    if u[7]<.48 and n>2:
        v=nnseed(m,v,rng)
        v=clean(m,v)
    floor=max(d+.012,.52*h1 if u[8]<.64 else .045)
    cfg=dict(id=f'w{i:03d}_{j:03d}',gid=i,tid=j,g=g,expected=mu,nlo=nl,L=L,slope=slope,floor=floor,
         start=h.tolist(),nh=nh,penalty=.006,init_nn=bool(u[7]<.48 and n>2))
    return m,v,cfg
def window_bounds(m,q,radius=None,center=None):
    def bnd(lo,hi):
        nl=q['nlo']
        lo[:nl]=q['floor'];hi[:nl]=q['L']
        lo[nl:m.n]=q['L'];hi[nl:m.n]=m.H
        hi[:m.e]=np.minimum(hi[:m.e],3.24)
        if radius is not None:
            lo[:m.e]=np.maximum(lo[:m.e],center-radius)
            hi[:m.e]=np.minimum(hi[:m.e],center+radius)
    return bnd
def tailcenter(m,center,maxN=20,quality=.65,top=37.):
    # Re-expand a slowly varying correction about the current external
    # pair. All final scores use independent full-tail quadrature.
    def calc(e):
        return theta_tail(m,e,N=min(maxN,m.N),quality=quality,top=top)
    eps=.00015
    a=calc(center);b=np.array([(calc(center+d*eps)-a)/eps for d in np.eye(m.e)])
    def approx(x):return a+np.tensordot(x-center,b,axes=1)
    return approx
def solve_window(m,v,q,steps=156,cycles=2,tc=36):
    pars=cost_win(m,q['nlo'],q['g'],q['L'],smooth=q['penalty'])
    w=np.exp(-q['slope']*np.arange(m.L))
    u,opt=m.ls(v,maxeval=steps,setbounds=window_bounds(m,q),weight=w,eps=1.2e-6,priors=pars,full=True)
    total=opt.nfev;raw=m.stats(u)['rms'];moves=[]
    for rep in range(cycles):
        ctr=u[:m.e].copy()
        m.tail=tailcenter(m,ctr)
        u,opt=m.ls(u,maxeval=tc,setbounds=window_bounds(m,q,radius=.052/(1+rep),center=ctr),weight=w,eps=1.e-6,priors=pars,full=True)
        total+=opt.nfev
        moves.append(float(max(abs(ctr-u[:m.e]))))
    return u,dict(nfev=total,initial=raw,moves=moves,fit=m.stats(u)['rms'],cost=opt.cost)
def score_win(m,u,cfg,detail=True):
    K=m.K+2;N=28 if m.c<1.01 else 32
    n=m.n
    a=Natural(m.c,m.k,m.e,n,K,N,imag=True,dd=True,H=m.H)
    f=a.ev(u);extra=theta_tail(a,u[:m.e],N=min(N,24),quality=1.,top=44.)/a.scale(u[:m.e])
    r=f+extra
    rms=lambda t:np.mean(abs(t)**2)**.5
    info=dict(measured=rms(r[:,:m.L]),higher=rms(r[:,m.L:]),full=rms(r),noavg=rms(f[:,:m.L]),upper_rms=rms(extra[:,:m.L]),
         edge=bool(min(u[:2])<cfg['floor']+.002 or max(u[:2])>3.238),**diagnostics(m,u,cfg['L'],m.H))
    if m.tail is not None:
        approx=m.tail(u[:m.e])/m.scale(u[:m.e]);info['tailerr']=rms(approx-extra[:,:m.L])
    return info
def runwin(w,ns,reps=8,steps=144,cycles=2,tc=32,lo=0,hi=64):
    t0=perf_counter()
    for i,c in enumerate(list(grid())+[8/7]):
        if not lo<=i<hi or i%ns!=w:continue
        loc=root/'search'/'window'/f'c{i:03d}.jsonl'
        done={q['tid'] for q in map(json.loads,open(loc))} if loc.exists() else set()
        for j in range(len(G)*reps):
            if j in done:continue
            val=random_win(c,i,j,reps)
            if val is None:continue
            m,v,cfg=val
            try:
                u,score=solve_window(m,v,cfg,steps,cycles,tc)
            except np.linalg.LinAlgError:
                # The divide-and-conquer SVD can fail on a near-null update.
                # Retry the same start with the traditional LAPACK driver.
                from unittest.mock import patch
                from functools import partial
                from scipy.linalg import svd
                m.tail=None
                with patch('scipy.optimize._lsq.trf.svd',partial(svd,lapack_driver='gesvd')):
                    u,score=solve_window(m,v,cfg,steps,cycles,tc)
                score['fallback']='gesvd' 
            q=dict(**cfg,**m.export(u),**score,**score_win(m,u,cfg),**lowinfo(m,u))
            with open(loc,'a') as f:print(json.dumps(q,allow_nan=False),file=f)
            print('%.1fs'%(perf_counter()-t0),q['id'],'%.4g %.3g'%(c,q['g']),m.n,np.round(u[:2],4),
                 *[f"{q[i]:.2g}" for i in ['measured','higher','noavg','tailerr','power_ratio']],flush=True)
if __name__=='__main__':runwin(*map(int,sys.argv[1:]))

