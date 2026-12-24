"""Two-generator joint fits. Every word including the original validation
word is now in the fit. Use new external levels and packets for testing."""
from calibrate import *
def loadset(where):
    return [json.loads(l) for p in sorted((root/where).glob('*.jsonl')) for l in open(p)]
def oddmask(m,colors):
    return np.flatnonzero(np.prod(colors[m.indices],axis=1)<0)+m.n
def seedcolor(m,v,rng,colors):
    # sign -1 is odd. Used only in labeled auxiliary calibrations.
    h=np.r_[0.,v[:m.n]]
    F=m.ker(h[1:],h)[0]
    active=np.flatnonzero(colors==1)+1
    for i in [1,2]:
        A=F[m.recs.index((i,)*4),:,1::2]
        M=A/np.hypot(A[0],1)
        norm=np.maximum(np.linalg.norm(M[active],axis=1),1.e-32)
        try:
            p=nnls((M[active]/norm[:,None]).T,-M[0],maxiter=500)[0]/norm
        except RuntimeError:continue
        signs=rng.choice([-1.,1.],size=len(p))
        for j,y in zip(active,signs*np.sqrt(p)):
            t=m.keys[tuple(sorted([i,i,j]))];v[t]=.10*v[t]+y
    U=m.array(v)
    A=F[m.recs.index((1,1,2,2))]
    B=F[m.recs.index((1,2,2,1))]*m.sg
    scale=np.hypot(A[0],1)
    target=(((U[0,0]*U[1,1])@A).real-(abs(U[0,1,:3])**2)@B[:3])/scale
    active=np.flatnonzero(colors[2:]==-1)+3
    M=B[active]/scale
    norm=np.maximum(np.linalg.norm(M,axis=1),1.e-32)
    try:p=nnls((M/norm[:,None]).T,target,maxiter=500)[0]/norm
    except RuntimeError:return v
    for j,y in zip(active,rng.choice([-1.,1.],size=len(p))*np.sqrt(p)):
        t=m.keys[(1,2,j)];v[t]=.12*v[t]+y
    return v
def trial(i,z,batch,steps):
    t0=perf_counter()
    c=8/7
    rng=np.random.default_rng([49131,i,int(batch!='light')])
    a,b,d,f,r,s,t,x,y,l=z
    light=batch=='light'
    if light:
        a0=.05+1.29*a
        b0=a0+.08+(2.2-a0)*b
        K=7+int(4*d)
        H=17+1.2*K
        N=24+2*(K-7)
        g1=.075 if r<.55 else max(.07,a0-.38)
        upper=2.65
    else:
        a0=1.35+2.4*a
        b0=a0+.08+(5.2-a0)*b
        K=7+int(5*d)
        H=23+1.3*K
        N=32+2*(K-7)
        g1=max(.21,a0-.55) if r<.62 else .3
        upper=5.8
    typ='real' if s<.3 else 'complex' if s<.57 else 'color'
    im=bool(typ=='complex')
    n=K+int(f*4)+int(typ=='color')*2
    m=Model(c,2,2,n,K,N,imag=im,dd=not light,H=H)
    h=np.r_[a0,b0,np.sort(b0+(H*(.51+.27*y)-b0)*rng.random(n-2)**(1.05+1.25*t))]
    colors=np.ones(n,dtype=int);freeze=[]
    v=random_init(m,h,rng,nn=x<.7 and typ!='color')
    if typ=='color':
        colors[0]=-1
        colors[2:]=rng.choice([-1,1],p=[.44,.56],size=n-2)
        colors[2:4]=rng.permutation([-1,1])
        freeze=oddmask(m,colors)
        v[freeze]=0.
        if x<.85:v=seedcolor(m,v,rng,colors)
    # Some starts free to move the light ordering, others search for a sparse gap
    anchor=0. if l<.5 else max(g1,b0-.51)
    bnd=bounds(n,2,g1,upper,max(g1,anchor-.2),upper,max(g1,anchor))
    slope=[0.,.065,.14][int((3*l)%3)]
    weight=np.exp(-slope*np.arange(2*K))
    u,opt=m.ls(v,maxeval=steps,setbounds=bnd,freeze=freeze,full=True,weight=weight,eps=1.8e-6)
    stats=record(m,u,add=3,N=36 if light else 44)
    return dict(id=batch+str(i),init=v[:n].tolist(),batch=batch,typ=typ,colors=colors.tolist(),
                gap=g1,anchor=anchor,upper=upper,slope=slope,**m.export(u),**stats,
                fit=m.stats(u)['rms'],nfev=opt.nfev,sec=perf_counter()-t0)
def worker(batch,w,workers,power,steps):
    path=root/'calibration'/'joint'/f'{batch}_{w}.jsonl'
    z=qmc.Sobol(10,scramble=True,seed=49131).random_base2(power)
    done=set(json.loads(line)['id'] for line in open(path)) if path.exists() else set()
    t=perf_counter()
    with open(path,'a') as f:
        for i in range(w,len(z),workers):
            if batch+str(i) in done:continue
            u=trial(i,z[i],batch,steps)
            print(json.dumps(u,allow_nan=False),file=f,flush=True)
            print(u['id'],u['typ'],'%.2fs'%(perf_counter()-t),*(f"{u[j]:.2g}" for j in ['fit','train','higher']),np.round(u['v'][:3],5),flush=True)
if __name__=='__main__':worker(sys.argv[1],*map(int,sys.argv[2:]))
