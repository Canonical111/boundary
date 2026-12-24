"""Independent gap-biased restarts. Two generators carry opposite Z2
charges, plus an order-reversing involution. No positions from any fit,
character or polynomial are read. The ranges and the symmetry sector
are design choices made after comparison with the calibration spectra.
"""
from profiles import *
from scipy.stats import qmc
SSEED=910128
def fresh(i,c=8/7,reps=10,batch=0):
    seed=SSEED+133*batch
    g=np.random.default_rng([seed,i])
    z=qmc.Sobol(19,scramble=True,seed=seed).random_base2(reps)[i]
    h1=.215+4.15*z[0] if z[1]<.28 else 1.77+2.6*z[0]
    h2=h1+.08+(min(2.87,5.81-h1)-.08)*z[2]
    h3=h2+.10+2.33*z[3]
    H=18.4+5.25*z[4]
    K=7+int(4*z[5])
    n=K+4+int(9*z[6])
    N=28+int(h2>3.7)*2+int(K>8)
    m=Natural(c,2,2,n,K,N,imag=True,dd=True,H=H)
    sign=np.ones(n,dtype=int);anti=sign.copy()
    sign[0]=-1;sign[2]=-1 if z[7]>.27 else 1
    sign[3:]=g.choice([-1,1],p=[.48,.52],size=n-3)
    if z[8]>.1:
        anti[3:]=g.choice([-1,1],p=[.38,.62],size=n-3)
        anti[sign>0]=1
    floor=max(.04,h1*(.75+.17*z[9]))
    lb=h2+.08+(h3-h2)*.3*z[10]
    extra=lb+z[11]*min(3.2,.6*h2)
    extra_odd=extra+z[12]*min(4.4,h2)
    if z[13]<.28:extra_odd=extra
    if z[13]>.81:extra=lb
    lo=np.where(sign>0,extra,extra_odd)
    lo[:3]=floor,max(floor,h2-1.6),lb
    if z[14]<.18:lo[2:]=max(.077,floor)
    y=g.normal(size=m.nx)*(1.15+1.91*z[15])
    y[:3]=h1,h2,h3
    y[3:n]=np.sort(extra+(H-extra)*((np.arange(n-3)+g.uniform(.06,.94,n-3))/(n-3))**(1.05+z[16]*.66))
    y[:n]=np.minimum(H-.01,np.maximum(y[:n],lo+g.uniform(.01,1.25,n)))
    y[:3]=h1,h2,h3
    if z[17]>.35:
        y[m.keys[(1,1,2)]]=g.uniform(1.,4.7)
        y[m.keys[(2,2,2)]]=g.uniform(-2.51,2.51)
        if sign[2]==-1:y[m.keys[(1,2,3)]]=g.uniform(.7,5.1)
    v=m.unpack(y)
    if z[18]<.32:
        v=seedcolor(m,v,g,sign)
        v=clean(m,v)
    b,x,drop=gauged(m,v,sign,anti,rule=2.3)
    slope=[.045,.084,.14][i%3]
    q=dict(id=f's{batch:03d}_{i:04d}',gid=batch,tid=i,seed=seed,floor=floor,lo=lo.tolist(),
           init=x[:m.n].tolist(),sign=sign.tolist(),anti=anti.tolist(),slope=slope,nn=bool(z[18]<.32))
    return q,b,x,drop
def solve(i,c=8/7,steps=214,reps=10,batch=0):
    t0=perf_counter()
    q,m,x,drop=fresh(i,c,reps,batch)
    def bnd(lo,hi):
        lo[:m.n]=q['lo']
        hi[:2]=[4.97,6.15]
    f=Fit(m,x,freeze=drop,pri=priors(cap=6.9,level=.0041),slope=q['slope'],bounds=bnd,eps=1.e-6)
    try:
        opt=gauss(f.fun,f.x0(True),f.jac,max_nfev=steps,shift=8.e-4,base=3e-5)
        f.unpack(opt.x);v=f.v.copy()
    finally:f.reset()
    a=extract_stats(m,v,K=m.K+2,N=34,rule=1.75)
    d=lowinfo(m,v)
    h=v[:m.n]
    sep=np.sort(h[2:])-max(h[:2])
    E=m.array(v)
    return dict(**q,**m.export(v),**a,**d,sec=perf_counter()-t0,nfev=opt.nfev,cost=opt.cost,dgap=min(sep),
           bound=bool(min(h[:2]-q['lo'][:2])<.001 or h[0]>4.969 or h[1]>6.149),
           p=float(E[0,0,2].real),t=float(E[1,1,2].real))
def work(w=0,ns=1,steps=214,reps=10,batch=0,limit=0):
    start=perf_counter()
    path=root/'calibration'/'sparse'/f's{batch:03d}-{w}.jsonl'
    path.parent.mkdir(exist_ok=True)
    done=set(q['id'] for q in loadset('calibration/sparse'))
    c=8/7 if not batch else grid()[batch-1]
    for i in range(w,limit or 2**reps,ns):
        if f's{batch:03d}_{i:04d}' in done:continue
        row=solve(i,c,steps,reps,batch)
        with open(path,'a') as f:print(json.dumps(row,allow_nan=False),file=f)
        print('%.1fs'%(perf_counter()-start),row['id'],np.round(row['v'][:3],5),np.round(row['hactive'][:6],4),
              *['%.2g'%row[k] for k in ['fit','extra','p','t','Xmax']],row['bound'],flush=True)
if __name__=='__main__':work(*map(int,sys.argv[1:]))

