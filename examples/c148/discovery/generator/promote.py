"""Conditional test on an extra sector. Freeze ALL previous parameters.
Construct C_{ia3} via remaining commutators; predict the unused 1323.
All indices one based. Equations with no generator in a reduced product
are excluded from the fit."""
from monitor import *
from accurate import Accurate
def visibility(m,v,N=36):
    h=np.r_[0.,v[:m.n]]
    U=m.array(v)
    val=[]
    for i,j in it.combinations_with_replacement(range(m.e),2):
        if min(i,j)>=m.k:continue
        f=Kernel(m.c,N,1,[[i,j,j,i]],True)(h[1:],h)[0][0,:,0]
        t=np.abs(f*abs(U[i,j])**2)
        val.append(t[1:]/max(1e-14,t.sum()))
    return np.array(val)
def promoted(q,sel=None,K=7,N=36,dd=True,extra=0,mode=None):
    old,v=Model.load(q)
    assert old.e==2
    vis=visibility(old,v,N=34).max(axis=0)
    if sel is None:
        valid=np.flatnonzero((vis[2:]>.02)&(v[2:old.n]<v[1]+3.2))+2
        sel=int(valid[np.argmax(vis[valid])]+1) if len(valid) else int(3+np.argmax(vis[2:]))
    m=Model(old.c,2,3,old.n+extra,K,N,imag=old.imag if mode is None else mode,dd=dd,H=old.H,omit=['1323'])
    perm=[1,2,sel]+[i for i in range(3,old.n+1) if i!=sel]+extra*[0]
    x=m.from_model(old,v,perm)
    new=[pos for r,pos in m.keys.items() if r[1]>=3 or r[2]>old.n]
    return m,x,np.array(new),perm,vis
def gmpkernel(m,h,N=48,bits=240):
    h=np.array(h)
    F=[]
    for w in m.recs:
        a=h[np.array(w)-1]
        b=Accurate(m.c,a,N,bits)
        # use m's choice of Laguerre normalization, even for A<1
        val=b.jets(np.r_[0.,h],m.L-1,scaled=False,unit=False)
        fac=np.sqrt(np.cumprod(np.r_[1.,np.arange(1,m.L)/(np.arange(m.L-1)+max(1.,b.A))]))
        F.append(val*fac)
    scale=[]
    for r in m.refx:
        b=Accurate(m.c,np.full(4,h[r].mean()),N,bits)
        val=b.jets(np.array([0.]),m.L-1,scaled=False,unit=False)[0]
        fac=np.sqrt(np.cumprod(np.r_[1.,np.arange(1,m.L)/(np.arange(m.L-1)+max(1.,b.A))]))
        scale.append(np.hypot(1.,val*fac))
    return f64(F),f64(np.array(scale)[m.refsel])
def fixedblocks(m,x,mp=False,bits=224):
    h=x[:m.n]
    if mp:F,sc=gmpkernel(m,h,N=m.N,bits=bits)
    else:F=m.ker(h,np.r_[0.,h])[0];sc=m.scale(h)
    m.ker=lambda ext,h:(F,np.zeros_like(F))
    m.scale=lambda h:sc
    return F,sc
def solve_conditional(m,x,new,steps=140,mp=False,seed=0):
    F,sc=fixedblocks(m,x,mp=mp)
    r,J=m.ev(x,True,[])
    ids=(m.mask//(2*m.L))
    linear=np.array([w.count(3)==1 for w in m.words])[ids]
    A=J[linear][:,new];b=-r[linear]
    # damp high-condition-number directions, then refine once on all training words
    sc0=np.linalg.norm(A,axis=0)
    low=sc0<np.max(sc0)*1e-13
    sc0[low]=np.inf
    z=np.linalg.lstsq(A/sc0,b,rcond=3e-5)[0]/sc0
    base=m.pack(x);w=x.copy()
    w[new]=z
    start=m.pack(w)[new];out=base.copy()
    out[new]=np.clip(start,-2.,2.)
    w=m.unpack(out)
    if seed:
        # Handles a zero column in training, for example a parity sector
        out[new]+=.002*np.random.default_rng(seed).standard_normal(len(new))
        w=m.unpack(out)
    frozen=np.setdiff1d(np.arange(m.nx),new)
    u,opt=m.ls(w,maxeval=steps,freeze=frozen,full=True)
    assert np.max(abs(u[frozen]-x[frozen]))<1e-8
    add=np.array([w.count(3)>0 for w in m.words])
    fit=np.mean(abs(m.ev(u)[add])**2)**.5
    info=dict(initlin=np.linalg.norm(A@z-b)/max(1e-15,np.linalg.norm(b)),newfit=fit,neval=opt.nfev)
    return u,info
def measure(m,u,K=9,N=38,mp=False):
    a=Model(m.c,m.k,m.e,m.n,K,N,imag=m.imag,dd=True,H=m.H)
    F,sc=fixedblocks(a,u,mp=mp)
    r=a.ev(u);U=a.array(u);X,Y=a.amps(U)
    size=abs(X[:,:,None]*F[a.fs]).sum(axis=1)+abs(Y[:,:,None]*F[a.ft]).sum(axis=1)
    strength=np.max(size/sc,axis=1)
    stats={}
    for i,w in enumerate(a.words):
        t=r[i]
        ri=np.linalg.norm(t)/np.maximum(1e-15,np.linalg.norm(size[i]/sc[i]))
        stats[key(w)]=[float(np.mean(abs(t[:m.L])**2)**.5),float(np.mean(abs(t[m.L:])**2)**.5),float(strength[i]),float(ri)]
    return stats
def testq(q,sel=None,K=7,N=None,mp=False,seed=0):
    if N is None:N=37 if q['batch']=='gap' else 32
    m,x,new,perm,vis=promoted(q,sel,K=K,N=N,dd=True)
    u,info=solve_conditional(m,x,new,mp=mp,seed=seed)
    st=measure(m,u,K=K+2,N=N+2,mp=mp)
    return dict(id=q['id'],**m.export(u),**info,mp=mp,stats=st,perm=perm,vis=vis.tolist(),
                maxcoeff=float(np.max(abs(u[m.n:]))))
def select(Q,top=10):
    rows=[]
    for group in ['light','gap']:
        for ty in ['color','real','complex']:
            s=[q for q in Q if q['batch']==group and q['typ']==ty and eligible(q)]
            s=sorted(s,key=rank)
            rows.extend(s[:top])
            rows.extend(sorted(s,key=lambda q:q['train'])[:top//2])
            for gap0 in ([.05,.35,.7,1.05,1.35] if group=='light' else [1.4,1.8,2.2,2.6,3.,3.4]):
                rows.extend([q for q in s if gap0<min(q['v'][:q['n']])<=gap0+.4][:top//3])
    return list({q['id']:q for q in rows}.values())
def worker(w,workers,count):
    Q=select(loadset('calibration/joint'),top=count)
    f=root/'calibration'/'promoted'/f'new{w}.jsonl'
    done=set(json.loads(line)['id'] for line in open(f)) if f.exists() else set()
    t=perf_counter()
    with open(f,'a') as p:
        for i in range(w,len(Q),workers):
            q=Q[i]
            if q['id'] in done:continue
            u=testq(q,seed=i+981)
            print(json.dumps(u,allow_nan=False),file=p,flush=True)
            print(i,u['id'],'%.2fs'%(perf_counter()-t),np.round(u['v'][:3],4),np.round(u['stats']['1323'],5),u['newfit'],flush=True)
if __name__=='__main__':worker(*map(int,sys.argv[1:]))
