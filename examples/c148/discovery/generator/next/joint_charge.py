"""Joint continuous c, freely moving light data and positive factorized
higher data. Interpolate the kernels in a moving system of coordinates.
The coordinate origin follows the branch. Every retained slot still
has an independent displacement. No penalty for c or light-label motion.

At each nonlinear trial solve the light tangent least squares problem by
variable projection, including the derivative of the projector. The high
spectrum and its real/imaginary vertex vectors are free, with the same
positive factorization as in positive_atoms.py. Recenter, check and polish
with the actual kernels at the final c before interpreting a result.
"""
from rebalance import *
from types import SimpleNamespace
import copy
from scipy.interpolate import BarycentricInterpolator
from natural import weight as logscale
def align(q,ref):
    m,u=Natural.load(q);a,v=Natural.load(ref)
    assert a.n==m.n and a.e==m.e
    X=m.array(m.pack(u));Y=a.array(a.pack(v))
    dot=(X*Y.conj()).real.sum(axis=(0,1))[1:]
    phase=np.where(dot>=0,1.,-1.)
    assert np.all(phase[:m.e]==1)
    u[m.n:]*=np.prod(phase[m.indices],axis=1)
    return dict(q,v=u.tolist())
def highder(S,X):
    """External derivatives of the high response at fixed normalized X.
    Variation of the overall row scaling is not included in this chart."""
    z=store_solution(S,X)
    m,v=Natural.load(z)
    # Retain exactly the heavy terms in the derivative.
    U=m.array(v);U[:,:,:S.n+1]=0.
    A,T=m.amps(U)
    b=S.b.restrict(m)
    po,D=b.poly(v[:m.e],True)
    h=v[S.n:m.n]
    kin=m.kinematics(v[:m.n])[1]
    d=b.tensors(v[:m.e],v[:m.n],m.c,True)
    F,sc,G,V,R=d
    out=[]
    for i,ext in enumerate(V):
        der=v.copy()
        der[m.n:]*=kin[:,i]
        Z=m.array(der);Z[:,:,:S.n+1]=0.
        s,t,r,w=m.word.T
        DA=U[s,t]*Z[r,w]+Z[s,t]*U[r,w]
        DT=U[w,s]*Z[t,r]+Z[w,s]*U[t,r]
        g=(m.sums(A,T,ext)+m.sums(DA,DT,F))/sc
        out.append(S.W@g.real.ravel()[S.P.mask])
    return np.array(out).T
def whiten_sym(S):
    # Singular-vector signs and near-degeneracies are arbitrary. A
    # symmetric square root gives consistent output coordinates across c.
    for I,A in S.P.blocks:
        L=S.W[np.ix_(I,I)]
        V=L/la.norm(L,axis=1)[:,None]
        S.W[np.ix_(I,I)]=V.T@L
    S.setdata()
def origin(name,ref,K,n,cut,reg,e=3,base='a',power=1.,spacing=.062,high=None,mode=None):
    bank=anchor_bank(name,sub=base)
    q0=baseline('starts/'+base+Path(name).stem+'.json')
    q=align(q0,ref)
    S=PSD(bank,q,n,K,e,reg=reg,step=1.14,order=7,cut=cut,mode=mode)
    d=S.D
    P=S.P;sv=P.spectral()
    # Solve the origin at the new c first, with the labels free.
    for eps in [max(reg,1.e-8),reg]:
        a=d.solve(P.projector(K,eps,s0=sv),P.T,gap=cut,steps=52,bound=.00015)
    if power!=1.:
        norm=la.norm(S.W,axis=1)
        S.W*=norm[:,None]**(power-1)
    whiten_sym(S)
    pa=Packed(S,spacing)
    if high is not None:S.J[:,:e]+=highder(S,high)
    pa.S=SimpleNamespace(W=range(len(S.W)))
    return SimpleNamespace(name=name,c=bank.c,kernel=pa,b=S.right,A=S.J,
        anchor=d.y.copy(),idx=d.active.copy(),anti=d.anti.copy(),sign=d.sign.copy(),
        e=e,n=n,K=K,reg=reg,cut=cut,origin=a,labels=S.labels)
def emit(frame,C,x,X,dims):
    K,N,top=dims
    m=Natural(float(C),frame.e,frame.e,frame.n,K,N,True,True,H=top)
    q=dict(**m.export(m.unpack(x)),anti=frame.anti.tolist(),sign=frame.sign.tolist(),base='joint')
    return store_solution(SimpleNamespace(D=SimpleNamespace(m=m,anti=frame.anti,sign=frame.sign),
        q=q,labels=frame.labels),X,x)
def project(J):
    col=la.norm(J,axis=0)
    U,s,V=la.svd(J/np.maximum(col,1.e-30),full_matrices=False)
    use=s>s[0]*2.e-13;Q=U[:,use]
    inv=((V[use].T/col[:,None])/s[use])@Q.T
    return Q,inv,s
class FloatCharge:
    def __init__(self,frames,X,crange=None):
        self.frames=frames;fr=frames[0]
        self.anchor=fr;self.k=fr.kernel
        self.shapes=[z.shape for z in X]
        self.splits=np.cumsum([a.size for a in X])[:-1]
        self.hw=np.concatenate([np.tile(np.arange(u.shape[1])==0,len(u)) for u in X])
        self.cs=np.array([p.c for p in frames])
        self.lo,self.hi=crange if crange else (min(self.cs),max(self.cs))
        self.mix=BarycentricInterpolator(self.cs,np.eye(len(frames)),rng=736)
        self.b=np.stack([f.b for f in frames])
        self.A=np.stack([f.A for f in frames])
        self.Aflat=self.A.reshape(len(frames),-1)
        self.origin=np.stack([f.anchor for f in frames])
        for f in frames:
            assert np.array_equal(f.idx,fr.idx) and np.array_equal(f.anti,fr.anti)
            assert np.array_equal(f.kernel.ix[0][0],self.k.ix[0][0])
        self.anchorvec=fr.idx
        self.dims=(fr.K,115,self.k.high)
        self.cache=None
    def unpack(self,x):return [a.reshape(k) for a,k in zip(np.split(x,self.splits),self.shapes)]
    def pack(self,c,X):return np.concatenate([[c]]+[u.ravel() for u in X])
    def matrices(self,c):
        if self.cache is not None and c==self.cache[0]:return self.cache[1]
        w=self.mix(c);dw=self.mix.derivative(c)
        J=(w@self.Aflat).reshape(self.A.shape[1:])
        Q,inv,s=project(J)
        self.cache=c,(w,dw,Q,inv,s,J)
        return self.cache[1]
    def reduced(self,z,deriv=False):
        c=z[0];X=self.unpack(z[1:])
        w,dw,Q,inv,s,J=self.matrices(c)
        if deriv:
            value=np.empty_like(self.b)
            D=None
            for i,f in enumerate(self.frames):
                value[i],A=f.kernel.forward(X,True)
                if D is None:D=w[i]*A
                else:D+=w[i]*A
        else:value=np.stack([f.kernel.forward(X) for f in self.frames])
        raw=self.b+value
        m=w@raw
        dx=-inv@m
        r=m-Q@(Q.T@m)
        if not deriv:return r,dx
        dJ=(dw@self.Aflat).reshape(J.shape)
        v=dw@raw+dJ@dx
        v-=Q@(Q.T@v)
        v-=inv.T@(dJ.T@r)
        return r,dx,np.column_stack([v,D-Q@(Q.T@D)])
    def model(self,z):
        c=z[0];X=self.unpack(z[1:])
        r,dx=self.reduced(z)
        x=self.mix(c)@self.origin
        x[self.anchorvec]+=dx
        out=emit(self.anchor,c,x,X,self.dims)
        out.update(low=self.anchor.n,reg=self.anchor.reg,cut=self.anchor.cut,metric=la.norm(r),nodes=self.cs.tolist(),
                   delta=dx.tolist(),maxcorr=max(abs(dx)))
        return out
    def check(self,z):
        y,dx,J=self.reduced(z,True)
        rng=np.random.default_rng(53541)
        for k in range(2):
            u=np.zeros(len(z))
            if k:u[1:]=rng.normal(size=len(u)-1)
            else:u[0]=1.e-3
            d=J@u
            for eps in [4.e-4,2.e-5]:
                a=self.reduced(z+eps*u)[0];b=self.reduced(z-eps*u)[0]
                print('fd',k,eps,la.norm(d),la.norm(.5*(a-b)/eps-d)/la.norm(d),'direction',y@d,(a@a-b@b)/(4*eps),flush=True)
    def optimize(self,z,steps=100,lam=.00012,scale_c=.00025,scale_h=.175,maxdc=.00025,trust=5.,minlam=2.e-13,verbose=True):
        t0=perf_counter();x=z.copy()
        coeff=np.r_[scale_c,np.where(self.hw,scale_h,1.)]
        dim=len(self.b[0]);hw=np.r_[False,self.hw]
        log=[];init=None
        for j in range(steps):
            f,dx,D=self.reduced(x,True)
            if init is None:init=la.norm(f)
            J=D*coeff[None]
            grad=J.T@f
            sq=f@f;M=J@J.T
            h=lam;ok=False
            for tr in range(20):
                A=M.copy();A.flat[::len(M)+1]+=h
                try:w=la.solve(A,-f,assume_a='pos',check_finite=False)
                except la.LinAlgError:h*=10.;continue
                p=J.T@w
                fac=min(1.,trust/max(1e-22,la.norm(p)),.15/(scale_h*max(1.e-22,max(abs(p[hw])))),maxdc/max(1.e-18,abs(p[0])*scale_c))
                u=x+coeff*(p*fac)
                u[0]=np.clip(u[0],self.lo,self.hi)
                u[hw]=np.clip(u[hw],self.k.low,self.k.high)
                d=(u-x)/coeff
                pred=f+J@d
                delta=sq-pred@pred
                if delta<=1.e-17*sq:h*=4.;continue
                y,dy=self.reduced(u)
                actual=sq-y@y
                frac=actual/delta
                if frac>.004:
                    ok=True;x=u;lam=max(minlam,h*(.35 if frac>.88 else (1 if frac>.34 else 1.65)));break
                h*=3.7
            if not ok:break
            if verbose and (j<4 or j%10==9):
                print('step',j,'c%.12f norm%.6g damp%.2g gain%.2g dc%.3g maxcorr%.3g t%.2f'%(x[0],la.norm(y),h,frac,coeff[0]*d[0],max(abs(dy)),perf_counter()-t0),flush=True)
            log.append([j,float(x[0]),float(la.norm(y)),float(la.norm(grad)),float(h),float(la.norm(d)),tr,float(max(abs(dy)))])
            if actual<1.e-12*sq:break
        return x,dict(start=float(z[0]),initial=init,final=la.norm(self.reduced(x)[0]),log=log,seconds=perf_counter()-t0)
def companion(c):
    return key_c(float(c))
def run(out='trial',inputfile='h36150',which=-1,K=30,reg=1.e-10,n=16,charges=None,steps=90,power=1.,spacing=.062,check=True):
    seed=readrows(fits/(inputfile+'.jsonl'))[which]
    if charges is None:charges=1.15+np.arange(-3,4)*.00050
    names=[companion(c) for c in charges]
    ref=baseline('starts/a'+Path(companion(1.15)).name)
    cut={10:12.67,12:14.05,13:14.91,15:15.92,16:16.55}[n]
    if seed['low']!=n:raise ValueError((n,seed['low']))
    mh=seed['e']
    dummy=SimpleNamespace(n=n,labels=[list(it.combinations_with_replacement(range(1,mh+1),2)),list(it.combinations(range(1,mh+1),2))])
    X=packed_from_model(dummy,seed)
    t0=perf_counter();frames=[]
    for name in names:
        a=origin(name,ref,K,n,cut,reg,spacing=spacing,high=X,power=power)
        print('origin',name,'%.1fs'%(perf_counter()-t0),a.origin['cost'],np.round(a.anchor[:4],10),'norm',la.norm(a.b),flush=True)
        frames.append(a)
    M=FloatCharge(frames,X)
    z=M.pack(seed['c'],X)
    if check:M.check(z)
    print('start',seed['c'],la.norm(M.reduced(z)[0]),flush=True)
    u,r=M.optimize(z,steps=steps)
    h=M.model(u)
    h.update(initial=seed['c'],fitinfo=r,power=power,source=inputfile)
    saverec(out,h)
    print(out,'charge',u[0],h['metric'],np.round(h['v'][:6],9),flush=True)
    return h
if __name__=='__main__':
    a=sys.argv
    run(*[t(s) for t,s in zip([str,str,int,int,float,int,lambda u:np.array(list(map(float,u.split(',')))),int,float,float],a[1:])])

