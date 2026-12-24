"""Tabulation of generator matrix contractions for moving heavy states.

The returned arrays multiply X_ijm X_klm where C_ijm = sqrt(C0_ijm) X_ijm.
The orientation is the actual operator order W reported by PacketModel.
Set the vacuum scale to 1. No boundary entropy enters these arrays.
"""
from audit import *
from scipy.interpolate import make_interp_spline
from packetmodel import TRAIN
def fitting(seed=716557,n=12):
    rng=np.random.default_rng(seed)
    P=list(TRAIN)
    for i in range(len(P),n):
        z=rng.uniform(-.88,.88,4)
        wt=rng.uniform(.78,1.3,4)
        if i%2:wt=wt+1j*rng.uniform(-.76,.76,4)
        P.append((z,wt))
    return np.array(P,dtype=complex)
def scale_wave(m,v,W,s,t):
    P=np.sqrt(v[:m.n]-m.d)
    vals={}
    for i,j in it.combinations_with_replacement(range(m.e),2):
        u=np.r_[1.,scale01(m.c,P[i],P[j],P)]
        vals[i,j]=vals[j,i]=u
    x=np.array([vals[i,j]*vals[k,l] for i,j,k,l in W-1])
    y=np.array([vals[l,i]*vals[j,k] for i,j,k,l in W-1])
    return s*x[:,:,None],t*y[:,:,None]
def wave(q,P,H,options,check=False):
    a,u=Natural.load(q)
    m=Natural(a.c,a.k,a.e,a.e+len(H),a.K,a.N,imag=True,dd=True,H=max(max(H),a.H))
    v=np.zeros(m.nx);v[:m.e]=u[:m.e];v[m.e:m.n]=H
    v=m.from_model(a,u,list(range(1,a.e+1))+[0]*len(H),defaults=v)
    p=PacketModel(m,v,**options)
    W,s,t=p.terms(m.words,P,save=True)
    S,T=scale_wave(m,v,W,s,t)
    if check:
        U=m.array(m.pack(v))
        i,j,k,l=(W-1).T
        A,B=U[i,j]*U[k,l],U[l,i]*U[j,k]
        x,y=p.weighted(W,s,t)
        assert np.max(abs(x-S*A[:,:,None]))<1.e-10
        assert np.max(abs(y-T*B[:,:,None]))<1.e-10
    return W,S,T
def tabulate(q,lo,hi=118.,steps=501,n=12,mode='trial',mesh=None,chunks=50):
    base=root/'diagnostic'/'wave'
    base.mkdir(exist_ok=True)
    path=base/(q['id']+'_'+mode+'.npz')
    if path.exists():return path
    m,v=Natural.load(q);t0=perf_counter()
    if mesh is None:mesh=dict(box=5.8,dxq=.095,pmax=2.04)
    P=np.concatenate([fitting(n=n),np.array(packets(),complex)])
    R=np.linspace(np.sqrt(lo-m.d),np.sqrt(hi-m.d),steps)
    h=m.d+R*R
    xt=1+m.e
    parts=[]
    for i in range(0,len(h),chunks):
        part=path.with_name(path.stem+f'-part{i}.npz')
        if not part.exists():
            W,s,t=wave(q,P,h[i:i+chunks],mesh,check=i==0)
            np.savez_compressed(part,W=W,s=s,t=t,P=P,h=h[i:i+chunks],mesh=json.dumps(mesh))
        with np.load(part) as f:
            assert np.array_equal(f['P'],P) and np.array_equal(f['h'],h[i:i+chunks])
            W,s,t=f['W'],f['s'],f['t']
            assert json.loads(str(f['mesh']))==mesh
        if not i:ss=s;tt=t
        else:ss=np.concatenate([ss,s[:,xt:]],axis=1);tt=np.concatenate([tt,t[:,xt:]],axis=1)
        parts.append(part)
        print('%.1fs'%(perf_counter()-t0),q['id'],min(len(h),i+chunks),'/',len(h),'%.3g'%abs(ss[:,-1]).max(),flush=True)
        gc.collect()
    np.savez_compressed(path,W=W,S=ss,T=tt,P=P,H=h,n=n,mesh=json.dumps(mesh),params=json.dumps(m.export(v)))
    for part in parts:part.unlink()
    return path
class Waves:
    def __init__(self,path,step=1,order=7):
        a=np.load(path)
        self.ntrain=int(a['n']);self.P=a['P']
        self.m,self.v=Natural.load(json.loads(str(a['params'])))
        self.options=json.loads(str(a['mesh']))
        self.W=a['W'];self.S=a['S'];self.T=a['T']; self.h=a['H']
        self.R=np.sqrt(self.h-self.m.d)
        self.pts=np.stack([self.S[:,self.m.e+1:],self.T[:,self.m.e+1:]]).transpose(2,0,1,3)
        self.start=np.stack([self.S[:,:self.m.e+1],self.T[:,:self.m.e+1]]).transpose(2,0,1,3)
        self.spl=make_interp_spline(self.R[::step],self.pts[::step],k=order)
        self.ds=self.spl.derivative()
    def table(self,h,grad=False):
        R=np.sqrt(h-self.m.d)
        t=self.spl(R)
        if grad:return t,self.ds(R)/np.reshape(2*R,(-1,1,1,1))
        return t
    def test(self,stride=2,order=7):
        a=self.R
        spl=make_interp_spline(a[::stride],self.pts[::stride],k=order)
        e=abs(spl(a)-self.pts)
        ratio=e/np.maximum(1e-16,abs(self.pts).max(axis=-1,keepdims=True))
        return np.array([e.max(),ratio.max(), np.max(e[4:-4]), np.max(ratio[4:-4])])
    def result(self,m,v):
        assert np.array_equal(v[:m.e],self.v[:m.e])
        U=m.array(m.pack(v))
        i,j,k,l=(self.W-1).T
        A,B=U[i,j]*U[k,l],U[l,i]*U[j,k]
        vals=np.concatenate([self.start,self.table(v[m.e:m.n])])
        s,t=vals.transpose(1,2,0,3)
        return s*A[:,:,None],t*B[:,:,None]
    def average(self,start,end,real=False,n=400):
        m=self.m
        i,j,k,l=(self.W-1).T
        s=(i==l)&(j==k); t=(i==j)&(l==k)
        if real:
            u=(i==k)&(j==l)
            s|=u;t|=u
        x,w=cardy.nodes(np.sqrt(start-m.d),np.sqrt(end-m.d),max(1,n//10),10)
        wt=w*cardy.rho0(m.c,x)
        v=self.spl(x)
        return v[:,0].transpose(1,0,2)*(s[:,None]*wt)[:,:,None],v[:,1].transpose(1,0,2)*(t[:,None]*wt)[:,:,None]
def run(name,lo=5.,hi=118.,steps=501,n=12,mode='trial'):
    Q=sources();q=Q[name]
    path=tabulate(q,float(lo),float(hi),int(steps),int(n),mode)
    w=Waves(path)
    print('interpolation',w.test(),w.test(2,11),flush=True)
    m,v=Natural.load(q)
    keep=np.where((v[3:m.n]>float(lo))&(v[3:m.n]<float(hi)))[0]+4
    a=Natural(m.c,m.k,m.e,len(keep)+3,m.K,m.N,imag=True,dd=True)
    x=a.from_model(m,v,[1,2,3]+keep.tolist())
    S,T=w.result(a,x)
    for cut in [14.,17.,20.,23.,26.]:
        inc=np.r_[True,x[:a.n]<cut]
        for real in [None,False,True]:
            s,t=S[:,inc],T[:,inc]
            if real is not None:
                u,z=w.average(cut,float(hi),real=real)
                s=np.concatenate([s,u],axis=1);t=np.concatenate([t,z],axis=1)
            d,g,r=score(s,t)
            print(cut,real,*[f'{key(word)}={t:.2g}' for word,t,h in zip(a.words,r.max(axis=1),g.max(axis=1)) if h>1.e-5],flush=True)
if __name__=='__main__':run(*sys.argv[1:])

