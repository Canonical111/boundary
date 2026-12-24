"""Independent two-generator Cardy scans, with no imported fits.
Config per (charge id,start id) independent of progress in other trials.
"""
from natural import *
from tails import theta_tail
from scipy.stats import qmc
import itertools as it
import sys
SEED=2249641
def grid(power=6,seed=SEED):
    w=qmc.Sobol(2,scramble=True,seed=seed).random_base2(power)
    return 1+np.where(w[:,1]<.5,.002*100.**w[:,0],.002+.198*w[:,0])
def starts(i,powe=7,seed=SEED):
    return qmc.Sobol(13,scramble=True,seed=seed+501*i+2).random_base2(powe)
def generate(c,u,i,j,seed=SEED,H=None):
    rng=np.random.default_rng([seed,i,j])
    d=(c-1)/24
    g=.05*20**u[0]
    H=H or (20.2+4.4*u[1])
    Pstar=np.sqrt(H-d)
    P0=1.85
    mu=cardy.count(c,g,P0,Pstar)
    cnt=int(rng.poisson(mu)) if u[2]<.67 else int(4+10*u[3])
    lo=2+int(u[4]*4)
    act=min(cnt,18-lo)
    n=lo+act
    a=np.exp(np.log(.03)+u[5]*np.log(1.93/.03)) if u[6]<.5 else .22+u[5]*1.8
    b=a+.02+u[7]*(2.46-a)
    low=rng.uniform(b,P0**2+d,lo-2)
    if u[8]<.7:
        xx=np.linspace(P0,Pstar,1500)
        high=d+np.interp(np.sort(rng.random(act))*mu,cardy.count(c,g,P0,xx),xx)**2
    else:high=np.sort(rng.uniform(P0**2+d,H,act))
    h=np.r_[a,b,np.sort(low),high]
    imag=bool(u[9]>.32)
    K=6+int(u[10]*3)
    N=26 if K<=7 else 28
    omit=['1212'] if u[11]<.18 else []
    m=Natural(c,2,2,n,K,N,imag=imag,dd=True,H=H,omit=omit)
    y=rng.normal(size=m.nx)*rng.uniform(.32,1.22)/max(.26,g)
    y[:n]=h
    slope=.14*u[12]
    low0= d+.004 if u[6]<.38 else .55*a
    gap=max(low0,a*.75) if u[11]>.68 else low0
    return m,y,dict(id=f'{i:03d}_{j:03d}',gid=i,tid=j,g=g,source='poisson' if u[2]<.67 else 'independent',
            P0=P0,Pstar=Pstar,mu=mu,nlo=lo,cnt=cnt,init=h.tolist(),low=low0,gap=gap,clipped=cnt!=act,slope=slope,
            meanstart=bool(u[8]<.7))
def fit(c,z,i,j,steps=125):
    m,y,cfg=generate(c,z,i,j)
    def bnd(lo,hi):
        lo[:2]=cfg['low'];lo[2:m.n]=cfg['gap'];hi[:2]=2.65
    t=perf_counter()
    # Use an order-one ceiling only on large deviations in C/sqrt(C0).
    # All labels are independent continuous variables.
    soft=priors(cap=max(6.,min(24.,3./cfg['g'])),level=.004)
    w=np.exp(-cfg['slope']*np.arange(m.L))
    u,opt=m.ls(m.unpack(y),maxeval=steps,setbounds=bnd,priors=soft,weight=w,full=True,eps=1.5e-6)
    return dict(**m.export(u),**cfg,nfev=opt.nfev,fit=m.stats(u)['rms'],sec=perf_counter()-t),m,u
def assess(q,m,u,tail=False):
    K=m.K+2
    M=Natural(m.c,2,2,m.n,K,28 if m.c<1.014 else 32,imag=m.imag,dd=True,H=m.H)
    h=u[:m.n]
    Z=m.pack(u);C=m.array(Z)
    r=M.ev(u)
    extra=np.zeros_like(r)
    if tail:extra=theta_tail(M,h[:2])/M.scale(h[:2])
    ids=[i for i,w in enumerate(M.words) if w in m.words]
    size=np.linalg.norm(C[:,:,1:],axis=(0,1))
    mean=np.asarray(h>q['P0']**2+m.d)
    y=abs(C[:,:,1:])**2
    def si(v):return float(np.sqrt(np.mean(abs(v)**2)))
    floor=max(q['low'],m.d+.004)
    edge=bool(min(u[0],u[1])<floor+.002 or max(u[:2])>2.648)
    x1,x2=u[:2]
    gen=np.r_[abs(C[0,1,1:]),abs(C[0,0,1:]*C[1,1,1:])]
    return dict(measured=si((r+extra)[ids,:m.L]),higher=si((r+extra)[ids,m.L:]),
            held=si((r+extra)[3,:m.L]),heldhi=si((r+extra)[3,m.L:]),full=si(r+extra),
            tailpeak=float(abs(extra).max()),maxtailraw=si(r[ids,:m.L]),edge=edge,maxX=max(abs(Z[m.n:])),Cmax=max(abs(u[m.n:])),
            counts=[int(sum(mean)),int(sum(mean&(size>.15)))],
            highpower=(np.mean(y[:,:,mean],axis=-1).tolist() if np.any(mean) else None),
            gen=float(np.linalg.norm(gen)),offdiag=float(np.linalg.norm(C[0,1,1:])),
            minsep=float(abs(np.subtract.outer(h,h)+np.eye(m.n)).min()))
def worker(w,ns,powe,poq,steps):
    t0=perf_counter()
    for i,c in enumerate(grid(poq)):
        if i%ns!=w:continue
        path=root/'search'/'wide'/f'c{i:03d}.jsonl'
        done=set(json.loads(line)['tid'] for line in open(path)) if path.exists() else set()
        for j,z in enumerate(starts(i,powe)):
            if j in done:continue
            q,m,u=fit(c,z,i,j,steps)
            q.update(assess(q,m,u,tail=False))
            with open(path,'a') as f:print(json.dumps(q,allow_nan=False),file=f)
            if j%10==0 or j+1==2**powe:print(q['id'],'%.1f'%(perf_counter()-t0),'%.6f %.3f'%(c,q['g']),m.n,np.round(u[:2],4),
                     *(f"{q[y]:.2g}" for y in ['fit','measured','higher','held','maxX']),flush=True)
if __name__=='__main__':worker(*map(int,sys.argv[1:]))
