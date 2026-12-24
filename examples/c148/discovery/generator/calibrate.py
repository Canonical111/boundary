"""Independent starts for c=8/7. No reference data. See PROTOCOL.md."""
from model import *
from scipy.stats import qmc
import sys
def nnseed(m,v,rng):
    # Positive diagonal solves only initialize the simultaneous Hermitian fit
    h=np.r_[0.,v[:m.n]]
    U=m.array(v)
    F=m.ker(h[1:],h)[0]
    for i in [1,2]:
        A=F[m.recs.index((i,)*4),:,1::2]
        M=A/np.hypot(A[0],1)
        norm=np.maximum(np.linalg.norm(M[1:],axis=1),1.e-32)
        try:
            p=nnls((M[1:]/norm[:,None]).T,-M[0],maxiter=500)[0]/norm
        except RuntimeError:continue
        signs=rng.choice([-1.,1.],size=m.n)
        for j in range(1,m.n+1):
            t=m.keys[tuple(sorted([i,i,j]))]
            v[t]=.10*v[t]+signs[j-1]*np.sqrt(max(p[j-1],0))
    U=m.array(v)
    A=F[m.recs.index((1,1,2,2))]
    B=F[m.recs.index((1,2,2,1))]*m.sg
    scale=np.hypot(A[0],1)
    target=(((U[0,0]*U[1,1])@A).real-(abs(U[0,1,:3])**2)@B[:3])/scale
    M=B[3:]/scale
    norm=np.maximum(np.linalg.norm(M,axis=1),1.e-32)
    try:p=nnls((M/norm[:,None]).T,target,maxiter=500)[0]/norm
    except RuntimeError:return v
    for j in range(3,m.n+1):
        angle=rng.choice([-1.,1.])*np.sqrt(max(p[j-3],0))
        if m.imag:angle=angle*np.exp(1j*rng.uniform(-np.pi,np.pi))
        t=m.keys[(1,2,j)]
        v[t]=.10*v[t]+angle.real
        if m.imag:
            t=m.keys[(1,2,j,'i')];v[t]=.10*v[t]+angle.imag
    return v
def random_init(m,h,rng,nn=True):
    y=rng.normal(size=m.nx)
    y[:m.n]=h
    a,b=h[:2]
    amp=np.maximum(.12,(.5+.1*(h[m.indices[:,0]]+h[m.indices[:,1]]))**2.5)
    y[m.n:]*=amp*rng.uniform(.25,1.1)
    v=m.unpack(y)
    if nn:v=nnseed(m,v,rng)
    return v
def bounds(n,e,al,ah,bl,bh,gap=0):
    def f(lo,hi):
        lo[:2]=[al,bl];hi[:2]=[ah,bh];lo[2:n]=np.maximum(lo[2:n],gap)
    return f
def record(m,v,add=3,N=34,dd=True):
    m0=Model(m.c,m.k,m.e,m.n,m.K+add,N,imag=m.imag,dd=dd,H=m.H)
    r=abs(m0.ev(v))
    train=[i for i,w in enumerate(m0.words) if w in m.words]
    rest=[i for i,w in enumerate(m0.words) if w not in m.words]
    norm=lambda z:float(np.mean(z**2)**.5) if z.size else None
    U=m.array(v)
    score=dict(train=norm(r[train,:m.L]),higher=norm(r[train,m.L:]),held=norm(r[rest,:m.L]),heldhi=norm(r[rest,m.L:]),
               per=[norm(t) for t in r],maxC=float(abs(U).max()),density=np.linalg.norm(U[:,:,1:],axis=(0,1)).tolist())
    return score
def start(i,z,batch='lo'):
    c=8/7
    rng=np.random.default_rng([855610,i,int(batch!='lo')])
    a,b,d,f,r,s,t,x,y,l=z
    if batch=='lo':
        al=.012
        h1=.025*(1.68/.025)**a
        h2=h1+.022+(2.2-h1)*b
        hmax=2.53; ah=2.4
        gap=al if l<.6 else max(al,h1*.82)
        bl=gap;K=5+int(f*4)
        n=K+int(r*4)-1
        H=16+.8*K;N=20 if h2<1.6 else 24
    else:
        al=.36 if l<.36 else 1.2
        h1=1.27+2.55*a
        h2=h1+.08+(5.2-h1)*b
        ah=4.4;hmax=5.75
        gap=al if l<.65 else max(al,h1*.79)
        bl=gap;K=5+int(f*4)
        n=K+int(r*5)
        H=22+1.6*K;N=26 if h2<3.6 else 30
    cut={'al':al,'ah':ah,'bl':bl,'bh':hmax,'gap':gap}
    im=bool(s>.5)
    m=Model(c,2,2,n,K,N,imag=im,omit=('1212',),H=H)
    base=h2 if t<.7 else gap
    h=np.r_[h1,h2,np.sort(base+(H*(.46+.47*d)-base)*rng.random(n-2)**(1.05+1.1*y))]
    v=random_init(m,h,rng,nn=x<.7)
    return m,cut,v
def fit(i,z,batch,steps):
    m,cut,v=start(i,z,batch)
    tic=perf_counter()
    x,opt=m.ls(v,maxeval=steps,setbounds=bounds(m.n,m.e,**cut),full=True)
    stats=record(m,x,add=2,N=34 if batch=='lo' else 38)
    return dict(id=batch+str(i),init=v[:m.n].tolist(),batch=batch,cut=cut,**m.export(x),**stats,
                fit=m.stats(x)['rms'],nfev=opt.nfev,sec=perf_counter()-tic)
def run(batch,w,workers,power,steps):
    path=root/'calibration'/f'{batch}_{w}.jsonl'
    z=qmc.Sobol(10,scramble=True,seed=855610).random_base2(power)
    done=set(json.loads(line)['id'] for line in open(path)) if path.exists() else set()
    t=perf_counter()
    with open(path,'a') as f:
        for i in range(w,len(z),workers):
            if batch+str(i) in done:continue
            u=fit(i,z[i],batch,steps)
            print(json.dumps(u,allow_nan=False),file=f,flush=True)
            print(u['id'],'%.2fs'%(perf_counter()-t),*(f"{u[j]:.2g}" for j in ['fit','train','higher','held']),np.round(u['v'][:3],5),flush=True)
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))
