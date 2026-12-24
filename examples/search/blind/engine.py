"""Finite line crossing. Positive exchanges, all external fields reflection even.
The input tensor C stores Im C for an odd primary and Re C for an even one.
Ordering is (exchange, first external, second external), without the vacuum.
"""
from functools import lru_cache
import itertools as it
import ctypes as ct
from blocks import integers as I, doubles as F, kernel, moments, ptr, ptrs, np

def canon(w):
    i,j,k,l=w
    return min(w,(j,i,l,k),(k,l,i,j),(l,k,j,i))

def rotate(w):return w[-1:]+w[:-1]

def orbit(w):
    return {s for j in range(4) for a in [w[j:]+w[:j]] for s in (a,a[::-1])}

@lru_cache(None)
def system(e):
    words=sorted(set(min(orbit(w)) for w in it.product(range(e),repeat=4)))
    recs=sorted(set(canon(u) for w in words for u in (w,rotate(w))))
    multisets=sorted(set(tuple(sorted(w)) for w in words))
    side=I([[recs.index(canon(u)) for u in (w,rotate(w))] for w in words])
    def ref(w):return multisets.index(tuple(sorted(w)))
    return words,I(recs),I(multisets),side,I(list(map(ref,words))),I(list(map(ref,recs)))

@lru_cache(None)
def row_ids(e,K):
    """Even moments vanish identically if either diagonal has identical fields."""
    words=system(e)[0]
    rows=[(idx,j) for idx,(a,b,c,d) in enumerate(words) for j in range(2*K)
          if j%2 or (a!=c and b!=d)]
    assert len(rows)=={2:7,3:27}[e]*K
    return I(rows).T

def physical(q):
    p=I(q['p']);e=q['e'];C=F(q['C'])
    assert C.shape==(len(p),e,e) and (abs(p)==1).all() and (p[:e]==1).all()
    assert len(q['h'])==len(p) and np.min(q['h'])>0
    assert np.array_equal(C,p[:,None,None]*C.transpose(0,2,1))
    assert np.array_equal(C[:e],C[:e].transpose(1,2,0))
    return np.concatenate([np.eye(e)[None,:,:],C*np.where(p==1,1.,1j)[:,None,None]])

def direct(q,extra=0,N=None,bits=None,independent=False):
    """Recompute crossing at the returned kinematics, without interpolation.
    extra is a number of even/odd moment PAIRS. No external data or priors.
    """
    e=q['e'];K=q['K']+extra;c=q['c'];h=F([0.,*q['h']]);x=h[1:1+e]
    w,rec,ms,side,rf,_=system(e)
    U=physical(q)
    if N is None:N=int(np.ceil(1.7*K+4.55*max(x)+16))
    if bits is None:bits=448 if (N*(4.72+1.33*max(0.,np.log(.111/(c-1))))+40)<448 else 768
    def calculate(ind,ext,labels):return moments(c,2*K,N,ind,ext,labels,bits,independent)
    ref=np.hypot(1.,calculate(I([[z]*4 for z in range(len(ms))]),x[ms].mean(1),[0.])[:,0])
    B=calculate(rec,x,h)
    i,j,k,l=I(w).T
    A=(U[:,i,j]*U[:,k,l]).T
    D=(U[:,l,i]*U[:,j,k]).T
    delta=(A[:,:,None]*B[side[:,0]]-D[:,:,None]*B[side[:,1]]*((-1.)**np.arange(2*K))).sum(1)
    assert np.max(abs(delta.imag))==0.
    iw,order=row_ids(e,K)
    r=(delta.real/ref[rf])[iw,order]
    if not np.isfinite(r).all():raise ArithmeticError('nonfinite residual')
    return r,iw,order

def rms(r):return float(np.sqrt(np.mean(np.square(r))))

def measure(q):
    return rms(direct(q)[0])

class Layout:
    """One real parameter per allowed cyclic triple, plus h and c.
    The native evaluator works with separate indices for both phases.
    Forbidden components point to one inert zero.
    """
    def __init__(self,e,K,p):
        n=self.n=len(p);self.e=e;self.p=I(p);self.K=K
        self.words,self.rec,self.ms,self.side,self.rf,self.rb=system(e)
        self.iw,self.order=row_ids(e,K)
        self.count=(I(self.words)[self.iw]==e-1).sum(axis=1)
        self.keys={}
        ir=np.full((n+1,e,e),-1,dtype=int);ii=ir.copy();sg=ir.copy()
        for k in range(n):
            for a,b in it.product(range(e),repeat=2):
                key=tuple(sorted((a,b,k)))
                if p[k]==1:
                    ir[k+1,a,b]=self.keys.setdefault(key,n+len(self.keys))
                elif a!=b:
                    ii[k+1,a,b]=self.keys.setdefault(key,n+len(self.keys))
                    sg[k+1,a,b]=1 if a<b else -1
        self.zero=n+len(self.keys);self.nx=self.zero+2
        ir[1:][ir[1:]<0]=self.zero
        for a in range(e):ir[0,a,a]=0
        self.triples=I(list(self.keys))
        self.ix=np.arange(n,self.zero)
        self.external=self.ix[self.triples[:,2]<e]
        self.inner=self.ix[self.triples[:,2]>=e]
        self.pair=self.triples[self.inner-n]
        self.diag=I([list(map(tuple,self.rec)).index(canon((a,b,b,a))) for a,b,_ in self.pair])
        self.labels=np.where(ii>=0,ii,ir)[1:].copy()
        self.sign=np.where(ii>=0,sg,1)[1:].copy()
        def pair(a,b):return np.stack([ir[:,a,b].T,ii[:,a,b].T,sg[:,a,b].T],axis=-1)
        i,j,k,l=I([u for w in self.words for u in (w,rotate(w))]).T
        self.ids=I(np.concatenate([pair(i,j),pair(k,l)],axis=-1))
        self.pattern=I(np.column_stack([self.side.ravel(),np.zeros(self.side.size)]))
        if e==2:assert self.zero+1==4*n-1-2*sum(self.p<0)
        if e==3:assert self.zero+1==14+7*(n-3)-3*sum(self.p<0)
    def vector(self,q):
        z=np.zeros(self.nx)
        z[:self.n]=q['h'];z[-1]=q['c']
        a,b,k=self.triples.T
        z[self.ix]=F(q['C'])[k,a,b]
        return z
    def unpack(self,v):
        assert v[self.zero]==0.
        return dict(e=self.e,K=self.K,c=float(v[-1]),h=v[:self.n].tolist(),p=self.p.tolist(),
                    C=(v[self.labels]*self.sign).tolist())

def nodes(c,N,lo,hi,free):
    """Real barycentric interpolation nodes weighted by nearby Kac poles.
    Adapted from generator/rational.py for the case of a constant polynomial part.
    """
    d=(c-1)/24;b=np.sqrt(d)+1j*np.sqrt(1-d)
    z=np.array([d-.25*(m*b+n*b.conjugate())**2 if n*m!=1 else 0.
                for n in range(1,N+1) for m in range(1,N//n+1)])
    C=.5*(lo+hi);R=.5*(hi-lo)
    roots=z[abs((z-C)/R)<1.37]
    n=len(roots)+free;y=(roots-C)/R
    s=np.sqrt(y*y-1);bet=1./np.where(abs(y+s)>abs(y-s),y+s,y-s)
    phi=np.pi*(np.arange(n)+.5)
    l=np.zeros(n);h=np.full(n,np.pi)
    # Newton solution of the monotonically increasing phase equation.
    t=phi/n
    for _ in range(30):
        u=1.-np.exp(1j*t[:,None])*bet
        err=n*t-2*np.angle(u).sum(axis=1)-phi
        if np.max(abs(err))<1e-12:break
        l=np.where(err<0,t,l);h=np.where(err>0,t,h)
        step=err/(n+2*(1/u-1).real.sum(axis=1))
        t=np.where((t-step>=l)&(t-step<=h),t-step,.5*(l+h))
    x=(C+R*np.cos(t))[::-1].copy()
    log=np.sum(np.log(abs(x[:,None]-roots)),axis=1)-np.sum(np.log(abs(x[:,None]-x)+np.eye(n)),axis=1)
    bw=(-1.)**np.arange(n)*np.exp(log-log.max())
    assert np.all(np.diff(x)>0) and np.min(abs(bw))>0.
    return x,bw

@lru_cache(None)
def local_grid(e,deg):
    rec=system(e)[1]
    present=np.column_stack([np.any(rec[:,:,None]==np.arange(e),axis=1),np.ones(len(rec),bool)])
    allp=it.product(range(deg+1),repeat=e+1)
    powers=I(sorted((p for p in allp if sum(p)<=deg and np.any(np.all(present|(I(p)==0),axis=1))),key=sum))
    samples=F([0.,1.,-1.,.51])[powers]
    inverse=np.linalg.inv(np.prod(samples[:,None,:]**powers,axis=-1))
    mapping=I([[list(map(tuple,powers)).index(tuple(p*r)) for r in present] for p in powers])
    return powers,samples,inverse,mapping

OFF=F([.59,2.1,7.8,25.])
def basis(h):return np.column_stack([np.ones(len(h)),h,np.log1p(h[:,None]/OFF)])

class Chart:
    """A fresh local table per optimization. The high-accuracy option corrects
    the constant term or evaluates all Taylor samples with MPFR coefficients.
    """
    def __init__(self,m,v,r,dc,degree,precision):
        e=m.e;c=v[-1];x=v[:e];K=m.K
        self.center=np.r_[x,c];self.step=np.r_[np.broadcast_to(r,e),min(.75*(c-1),dc)]
        self.hi=max(4*K+6.,max(v[:m.n])+.2)
        N=int(round(1.7*K+4.5*max(x)+11))
        self.x,self.bw=nodes(c,30 if precision!='full' else min(47,N),.5,self.hi,int(38+2*K+.9*self.hi))
        h=np.r_[0.,self.x]
        power,samples,inv,mapping=local_grid(e,degree)
        self.power=power
        self.bits=448 if c>=1.05 and N<72 else 768
        def B(coord,ids,ext,h,mp):
            return moments(coord[-1],2*K,N if mp else 30,ids,ext,h,self.bits if mp else 0)
        exact=precision!='low'
        step=self.step
        ref=B(self.center,I([[j]*4 for j in range(len(m.ms))]),x[m.ms].mean(1),[0.],exact)
        self.ref=np.hypot(1.,ref[:,0])
        raw=np.zeros((len(power),len(h),len(m.rec),2*K))
        for j,t in enumerate(self.center+samples*step):
            J=np.flatnonzero(mapping[j]==j)
            raw[j][:,J]=B(t,m.rec[J],t[:e],h,precision=='full').transpose(1,0,2)
            M=np.flatnonzero(mapping[j]!=j)
            raw[j][:,M]=raw[mapping[j,M],:,M].transpose(1,0,2)
        A=np.max(abs(raw[0,1:]/self.ref[m.rb][None,:,:]),axis=2)
        self.coef=-np.linalg.lstsq(basis(self.x),np.log(np.maximum(A,1.e-280)),rcond=None)[0]
        scale=np.exp(basis(self.x)@self.coef)
        raw[:,1:]*=scale[None,:,:,None]
        raw=raw.reshape(len(power),-1)
        self.table=inv@(raw-raw[0])
        if precision=='center':
            y=B(self.center,m.rec,x,h,True).transpose(1,0,2).copy()
            y[1:]*=scale[:,:,None]
            self.table[0]=y.ravel()
        else:self.table[0]=raw[0]
        if not np.isfinite(self.table).all():raise ArithmeticError('bad table')
        R=list(map(tuple,m.rec))
        a1=[R.index(canon((a,b,b,a))) for a,b,_,_ in R]
        a2=[R.index(canon((k,l,l,k))) for _,_,k,l in R]
        base=-self.coef.T
        self.logscale=F(np.vstack([base,base+.5*(self.coef[:,a1].T+self.coef[:,a2].T)]))
    def factors(self,m,v):
        return np.exp(.5*(basis(v[:m.n])@self.coef)[m.pair[:,2],m.diag])

class Fit:
    """Damped Gauss-Newton on the selected row set. No density or objective
    terms other than ordered four-point functions."""
    def __init__(self,q,r,dc,degree=2,precision='low',floor=1.):
        physical(q)
        self.m=m=Layout(q['e'],q['K'],q['p'])
        self.x=x=m.vector(q)
        self.T=T=Chart(m,x,r,dc,degree,precision)
        x[m.inner]/=T.factors(m,x)
        self.lo=lo=np.full(len(x),-np.inf)
        self.hi=hi=-lo
        lo[:m.n]=1.;lo[m.e:m.n]=floor;hi[:m.n]=T.hi-1.e-6
        self.idx=np.r_[np.arange(m.e),m.nx-1]
        lo[-1]=1.005;hi[-1]=2.
        lo[self.idx]=np.maximum(lo[self.idx],T.center-T.step)
        hi[self.idx]=np.minimum(hi[self.idx],T.center+T.step)
        assert np.all(hi>=lo)
        self.active=(hi>lo);self.active[m.zero]=False
        self.x=np.clip(x,lo,hi)
        self.d=d=np.ones_like(x)
        d[self.idx]=T.step
        d[m.e:m.n]=.48;d[m.external]=np.maximum(abs(x[m.external]),.18)
        d[m.inner]=np.maximum(abs(x[m.inner]),.44)
        self.mu=-1.;self.weigh()
    def weigh(self,tilt=1.,keep=None):
        m=self.m
        a=np.arange(len(m.iw)) if keep is None else np.flatnonzero(keep)
        self.keep=a
        self.rows=I(np.r_[0,np.cumsum(np.bincount(m.iw[a],minlength=len(m.words))),2*m.order[a]])
        self.wt=F(tilt**m.order[a]/self.T.ref[m.rf[m.iw[a]],m.order[a]])
    def call(self,n=0,hold=(),trust=2.8,depth=2,adapt=.02):
        m=self.m;t=self.T;active=I(self.active);active[list(hold)]=0
        assert np.isfinite(self.x).all() and n>=0 and len(self.keep)
        shape=I([m.e,m.n,m.nx,len(m.words),len(m.rec),2*m.K,m.e+1,len(t.power),1,len(t.x),len(self.keep),0])
        J=[t.power,I([0,len(t.x)]),self.rows,m.ids,m.pattern,active]
        A=[t.center,t.step,t.table,t.x,t.bw,t.logscale,OFF,F([t.hi]),self.wt,self.lo,self.hi,self.d,F([])]
        assert all(z.flags.c_contiguous and z.dtype==np.int32 for z in J)
        assert all(z.flags.c_contiguous and z.dtype==np.float64 for z in A)
        r=F([self.mu,0.]) if n else np.zeros(len(self.keep))
        jac=None if n else np.empty((len(self.x),len(r)))
        steps=kernel('lm').discrete87(ptr(shape),ptrs(J),ptrs(A),ptr(self.x),int(n),int(depth),
                    *map(ct.c_double,(trust,adapt,1.e-10)),ptr(r),None if n else ptr(jac))
        if n:
            if not np.isfinite(self.x).all():raise ArithmeticError('invalid step')
            self.mu=float(r[0]);return steps
        return r,jac.T
    def adapt(self,power=.67,col=.24):
        d=self.d;x=self.x;m=self.m;ids=m.inner
        d[self.idx]=2.8*self.T.step
        d[m.e:m.n]=.22
        per=np.bincount(m.pair[:,2],weights=x[ids]**2,minlength=m.n)**.5
        d[ids]=np.clip(.53*per[m.pair[:,2]],2e-6,1.)**power*np.maximum(.3,abs(x[ids]))**(1-power)
        d[m.external]=np.maximum(.18,abs(x[m.external]))*.25
        if col:
            _,J=self.call()
            d*=np.clip((.025/np.maximum(np.linalg.norm(J*d,axis=0),1e-14))**col,.01,50)
    def result(self):
        m=self.m;v=self.x.copy()
        v[m.inner]*=self.T.factors(m,v)
        q=m.unpack(v)
        q['hits']=np.flatnonzero((v[:m.n]-self.lo[:m.n]<1.e-6)|(self.hi[:m.n]-v[:m.n]<1.e-6)).tolist()
        if min(v[-1]-self.lo[-1],self.hi[-1]-v[-1])<1.e-6:q['hits'].append('c')
        q['shift']=float(max(abs((v[self.idx]-self.T.center)/self.T.step)))
        q['local']=rms(self.call()[0])
        return q
