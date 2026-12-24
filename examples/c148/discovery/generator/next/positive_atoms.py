"""Compress the high tail into real simple fields with freely moving
positions and a common factored Hermitian tensor across external pairs.
Use whitened moments and variable projection onto the low Jacobian. Every
final model is exported in physical coordinates for independent checks.
"""
from psdtail import *
from fused import highmodel
from base import ptr
import ctypes as ct
import subprocess
from scipy.optimize import minimize
@lru_cache(maxsize=1)
def addon():
    src=work/'atoms.cpp';target=work/'qbs_atom_impl.so'
    if not target.exists() or src.stat().st_mtime>target.stat().st_mtime:
        temp=target.with_name('atoms.'+str(os.getpid()))
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-ffp-contract=off','-fPIC','-shared','-std=c++17',
                      str(src),'-o',str(temp)],check=True)
        temp.replace(target)
    call=ct.CDLL(str(target)).accumulate_atoms
    call.restype=None
    return call
def compress(centers,h,merge=.19,minmass=.0003,overlap=.94):
    """Round PSD node weights to nearby simple rank-one fields. Combine
    close, aligned directions and keep both otherwise."""
    eig,V=np.linalg.eigh(centers)
    atoms=[]
    for i,j in zip(*np.where(eig>=minmass)):
        x=V[i,:,j]*np.sqrt(eig[i,j])
        prev=None;best=overlap
        if not atoms or h[i]-atoms[-1][0]>merge:
            atoms.append((h[i],x))
            continue
        for k in range(len(atoms)-1,max(-1,len(atoms)-9),-1):
            t,v=atoms[k]
            if h[i]-t>merge:continue
            val=(x@v)/np.sqrt((x@x)*(v@v))
            if abs(val)>=best:prev=k;coef=val;best=abs(val)
        if prev is None:atoms.append((h[i],x))
        else:
            t,v=atoms[prev];p=x@x;u=v@v
            y=v*np.sqrt(u)+np.sign(coef)*x*np.sqrt(p);y*=np.sqrt(p+u)/la.norm(y)
            atoms[prev]=((t*u+h[i]*p)/(p+u),y)
    return np.array([np.r_[p,x] for p,x in atoms])
def packed_from_mesh(S,F,**kw):
    return [compress(X*np.sqrt(2*S.P.w)[:,None,None],S.h,**kw) for X in S.tomat(F)]
def packed_from_model(S,q):
    m,u=Natural.load(q)
    X=m.array(m.pack(u));p=np.asarray(q['anti'])
    out=[]
    for im,labs in enumerate(S.labels):
        ids=np.flatnonzero((np.arange(m.n)>=S.n)&(p==1-2*im))
        arr=X.real if not im else X.imag
        a=np.array([arr[i-1,j-1,ids+1]*(1 if i==j else np.sqrt(2)) for i,j in labs])
        out.append(np.column_stack([u[ids],a.T]))
    return out
def store_solution(S,X,zlow=None):
    if zlow is None:zlow=S.D.y
    D=S.D;m=D.m
    q=dict(**m.export(m.unpack(zlow)),anti=D.anti.tolist(),sign=D.sign.tolist(),base=S.q['base'])
    extra=[]
    for im,(labels,Y) in enumerate(zip(S.labels,X)):
        f=np.array([1 if i==j else 1./np.sqrt(2.) for i,j in labels])
        for z in Y:extra.append((z[0],1-2*im,labels,z[1:]*f))
    return highmodel(q,sorted(extra,key=lambda x:x[0]))
class Packed:
    def pair_scale(self,i,j,p,u):
        return scale01(self.m.c,p[i-1],p[j-1],u)
    def __init__(self,S,spacing=.05,**kw):
        self.S=S
        self.call=addon()
        self.m=S.b.m
        self.low=S.cut
        self.high=S.b.basis.hi
        self.prepare(spacing,**kw)
    def prepare(self,spacing=.05,sub=48,ext=None):
        S=self.S;P=S.P;m=self.m;b=S.b
        if ext is None:ext=S.D.y[:S.e]
        self.ext=ext.copy()
        p=np.sqrt(ext-m.d)
        self.ng=g=int(np.ceil((self.high-self.low)/spacing))+1
        self.dx=(self.high-self.low)/(g-1)
        h=np.linspace(self.low,self.high,g)
        kernel=np.empty((g,len(m.recs),m.L))
        for i in range(0,g,sub):
            hh=h[i:i+sub];u=np.sqrt(hh-m.d)
            products={(t,v):self.pair_scale(t,v,p,u) for t in range(1,m.e+1) for v in range(1,m.e+1)}
            sc=np.stack([products[t,v]*products[w,z] for t,v,w,z in m.recs],axis=1)
            kernel[i:i+sub]=b.tensors(ext,hh,m.c)[0][:,1:,:].transpose(1,0,2)*sc[:,:,None]
        tables=[[],[]];maps=[[],[]]
        pairs=highgrams(m)
        for (I,A),group in zip(P.blocks,P.labels):
            Wt=S.W[np.ix_(I,I)].T
            for key1 in group:
                p1,p2,im=key1
                u=S.labels[im].index(p1)+1;v=S.labels[im].index(p2)+1
                D=np.zeros((len(h),len(I)))
                for a,i,z in pairs[key1]:
                    ids=np.flatnonzero(P.iw[I]==a)
                    if not len(ids):continue
                    o=P.jj[I[ids]]
                    mult=z/b.scale[a,o]
                    if i:mult*=-m.sg[o]
                    rec=(m.ft if i else m.fs)[a]
                    D[:,ids]+=kernel[:,rec,:][:,o]*mult
                tables[im].append(D@Wt)
                maps[im].extend([(u,v,j) for j in I])
        self.tabs=list(map(lambda a:f64(np.hstack(a)),tables))
        self.ix=[list(map(i32,np.array(t).T)) for t in maps]
    def forward(self,X,grad=False):
        nr=len(self.S.W)
        r=np.zeros(nr);d=[]
        for im,q in enumerate(X):
            if not len(q):continue
            n,stride=q.shape;tab=self.tabs[im];z=f64(q)
            J=np.zeros((z.size,nr)) if grad else np.zeros(1)
            self.call(nr,self.ng,tab.shape[1],stride,n,0,ct.c_double(self.low),ct.c_double(self.dx),
                      ptr(z),*map(ptr,self.ix[im]),ptr(tab),ptr(r),ptr(J),int(grad))
            if grad:d.append(J)
        if not grad:return r
        return r,np.concatenate(d).T
    def conditional(self,X,refit=True):
        S=self.S;raw=S.right+self.forward(X)
        dy=-S.inv@raw if refit else np.zeros(len(S.use))
        z=S.D.y.copy();z[S.D.active[S.use]]+=dy
        return store_solution(S,X,z),dy,raw+S.J@dy
    def evaluate(self,q):
        S=self.S
        m,v=Natural.load(q)
        ch=S.b.restrict(m)
        r=ch.ev(v).real.ravel()[S.P.mask]
        return r,S.W@r
    def jac_check(self,X,eps=1.e-6):
        rng=np.random.default_rng(358995)
        dx=[rng.normal(size=x.shape) for x in X]
        r,J=self.forward(X,True)
        y=self.forward([x+eps*v for x,v in zip(X,dx)])
        z=self.forward([x-eps*v for x,v in zip(X,dx)])
        d=J@np.concatenate([x.ravel() for x in dx])
        return la.norm(.5*(y-z)/eps-d)/la.norm(d)
    def polish(self,X,steps=80,lam=8.e-4,goal=1.e-7,verbose=True,scale_h=.175,maxdh=.14,trust=5.,minlam=2.e-13,fast_gram=False,coord_coeff=None):
        S=self.S;Q=S.Q
        sizes=[v.size for v in X];shapes=[v.shape for v in X]
        z=np.concatenate([x.ravel() for x in X])
        def unpack(a):return [p.reshape(k) for p,k in zip(np.split(a,np.cumsum(sizes)[:-1]),shapes)]
        hw=np.concatenate([np.tile(np.arange(u.shape[1])==0,len(u)) for u in X])
        coeff=np.where(hw,scale_h,1.)
        if coord_coeff is not None:
            coeff*=coord_coeff
        width=len(z);dim=len(S.right)
        fast_gram=fast_gram and width>dim
        if fast_gram:
            import block_gram
            groups=block_gram.spans(self,X)
        t0=perf_counter();X=unpack(z);init=la.norm(S.proj(S.right+self.forward(X)))
        log=[];g=0.
        for j in range(steps):
            raw,D=self.forward(X,True)
            f=S.proj(S.right+raw)
            J=D if fast_gram else D-Q@(Q.T@D)
            J*=coeff[None]
            grad=J.T@f
            g=la.norm(grad)
            sq=f@f
            if sq<goal*goal:break
            if fast_gram:M=block_gram.gram(D,Q,groups)
            else:M=J.T@J if width<=dim else J@J.T
            h=lam
            ok=False
            for tr in range(20):
                if not fast_gram:
                    A=M.copy()
                    A.flat[::len(M)+1]+=h
                try:
                    if fast_gram:p=block_gram.step(M,D,f,h,Q)
                    elif width<=dim:p=la.solve(A,-grad,assume_a='pos',check_finite=False)
                    else:p=J.T@la.solve(A,-f,assume_a='pos',check_finite=False)
                except la.LinAlgError:h*=10.;continue
                fac=min(1.,trust/max(1e-22,la.norm(p)),maxdh/(scale_h*max(1.e-22,max(abs(p[hw])))))
                d=p*fac
                w=z+coeff*d
                w[hw]=np.clip(w[hw],self.low,self.high)
                d=(w-z)/coeff
                pred=f+(S.proj(J@d) if fast_gram else J@d)
                delta=sq-pred@pred
                if delta<=1.e-17*sq:h*=4.;continue
                u=unpack(w);y=S.proj(S.right+self.forward(u))
                actual=sq-y@y
                frac=actual/delta
                if frac>.004:
                    ok=True;z=w;X=u;lam=max(minlam,h*(.35 if frac>.88 else (1 if frac>.34 else 1.65)));break
                h*=3.7
            if not ok:break
            if verbose and (j<3 or j%20==19):print('gn',j,width,'norm%.4g g%.3g damp%.2g frac%.3g step%.3g sec%.3g'%(la.norm(y),g,h,frac,la.norm(d),perf_counter()-t0),flush=True)
            log.append([j,float(la.norm(y)),float(g),float(h),float(la.norm(d)),tr])
            if actual<1.e-12*sq:break
        return X,dict(init=init,width=width,final=la.norm(S.proj(S.right+self.forward(X))),log=log,seconds=perf_counter()-t0)
def polish(name,out='atoms',e=3,K=24,n=10,reg=1.e-10,base='near3',spacing=.061,steps=80,merge=.16,thresh=.0001):
    fn=work/'psd'/f'{base}_{Path(name).stem}_e{e}_k{K}_n{n}.npz'
    a=np.load(fn)
    q=json.loads(str(a['q']));h=a['h']
    # The new metric can be finer than that used to obtain the seed.
    if name.startswith('G1'):lower=10.60
    elif n==10:lower=min(12.80,h[0]-.01)
    else:lower=h[0]-.018
    # Never place the heavy edge below the last retained level.
    lower=max(lower,q['v'][n-1]+.01)
    S=PSD(Bank(name),q,n,K,e,reg=reg,step=.86,order=8,cut=lower)
    X=[compress(a[t]*np.sqrt(2*a['w'])[:,None,None],h,merge=merge,minmass=thresh) for t in ['Re','Im']]
    p=Packed(S,spacing)
    print(name,out,len(h),[len(z) for z in X],'jac',p.jac_check(X),'cut',lower,flush=True)
    opt,info=p.polish(X,steps,verbose=True)
    z,dy,r=p.conditional(opt)
    raw,whitened=p.evaluate(z)
    z.update(K=K,reg=reg,low=n,cut=lower,conditional=info,step=dy.tolist(),actual=float(la.norm(whitened)),rms=float(np.mean(raw**2)**.5))
    print(name,e,n,'cost%.8g -> %.8g actual%.8g move%.4g rms%.3g'%(info['init'],info['final'],z['actual'],max(abs(dy)),z['rms']),
              't%.2f'%info['seconds'],flush=True)
    saverec(out,z)
if __name__=='__main__':
    for name in sys.argv[1].split(','):polish(name,*[t(s) for t,s in zip([str,int,int,int,float,str,float,int,float,float],sys.argv[2:])])

