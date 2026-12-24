"""Light spectrum fit with an integrated nuisance cost on heavier data.

At fixed onset the mean diagonal tail and the covariance of fluctuations
are calculated from the common Hermitian pair basis. Only the light terms
are constrained to factor and obey cyclicity. The unmeasured high part
is integrated out as a signed perturbation. Never use as a positivity
or existence test. Fitted directions can be passed to discrete checks.
"""
from jetbank import *
from model import realimag
from parity import eliminate
from scipy import linalg as la
from scipy.optimize import least_squares
from scipy.special import roots_legendre
import cardy
from functools import partial
from time import perf_counter

def thinmodel(q,M,e,K,gap=None,add=(),seed=61254,mode='rev',amp=.02):
    old,v=Natural.load(q)
    ids=np.argsort(v[:old.n])[:M]
    assert np.array_equal(ids[:e],np.arange(e)) and old.k>=e
    n=M+len(add)
    m=Natural(old.c,e,e,n,K,old.N,True,True,H=61.)
    y=np.zeros(m.nx);y[:M]=v[ids]
    if add:
        rng=np.random.default_rng(seed)
        y[M:n]=[a for a,r in add]
        y[n:]=rng.normal(size=m.nx-n)*np.broadcast_to(amp, (m.nx-n,))
    x=m.from_model(old,v,list(ids+1)+[0]*len(add),defaults=m.unpack(y))
    X=m.array(m.pack(x))[:,:,1:]
    norm=lambda z:np.linalg.norm(z,axis=(0,1))
    anti=np.where(norm(X.real)>=norm(X.imag),1,-1)
    anti[:e]=1
    anti[M:]=[r for a,r in add]
    if mode=='allreal':anti[:]=1
    if mode=='free':anti=None
    sign=np.ones(n,dtype=int)
    if mode=='orb':sign[:M]=np.array(q['sign'])[ids]
    drop=eliminate(m,x,sign,anti)
    active=np.setdiff1d(np.arange(m.nx),drop)
    return m,x,active,anti,sign

def highgrams(m,imaginary=False):
    """For each word enumerate its contributions from unordered pairs of
    Hermitian amplitudes. Re and Im parts carry dimensions 1 and 1/2
    in the diagonal baseline, with the off-diagonal split equally.
    """
    s={}
    for j,w in enumerate(m.words):
        a,b,c,d=w
        for chan,(i,k,p,q) in enumerate([(a,b,c,d),(d,a,b,c)]):
            if imaginary:
                # Imag(U_ik U_pq) contains both placements of the
                # antisymmetric coefficient. The imaginary pair comes first.
                for a,b,c0,d0 in [(i,k,p,q),(p,q,i,k)]:
                    if a==b:continue
                    mult=np.sign(b-a)/np.sqrt(2. if c0==d0 else 4.)
                    term=(tuple(sorted([a,b])),tuple(sorted([c0,d0])),2)
                    s.setdefault(term,[]).append((j,chan,mult))
                continue
            for im in range(2):
                if im and (i==k or p==q):continue
                P=tuple(sorted([i,k]));Q=tuple(sorted([p,q]))
                mult=(1 if i==k else 1/np.sqrt(2.))*(1 if p==q else 1/np.sqrt(2.))
                if im:mult*=(-1 if (i<k)==(p<q) else 1)
                term=(*sorted([P,Q]),im)
                s.setdefault(term,[]).append((j,chan,mult))
    return s
class Tail:
    def __init__(self,B,cut,top=None,step=.82,order=9,imaginary=False,keep=False,grid_weight=None):
        self.b=B;m=B.m;self.cut=cut
        if top is None:top=B.basis.hi
        n=int(np.ceil((top-cut)/step))
        x,w=roots_legendre(order)
        h=cut+((np.arange(n)[:,None]+(1+x)/2.)*(top-cut)/n).ravel()
        p=np.sqrt(h-m.d);ex=np.sqrt(B.ext-m.d)
        self.w=wt=cardy.rho0(m.c,p)*np.tile(w,n)*(top-cut)/(4*n*p)
        if grid_weight is not None:
            wt*=grid_weight(h)
        self.h=h
        # The unperturbed external labels enter the tail weight and
        # covariance. External derivatives of the blocks are retained.
        scale=np.stack([scale01(m.c,ex[i-1],ex[j-1],p)*scale01(m.c,ex[k-1],ex[l-1],p)
                        for i,j,k,l in m.recs],axis=1)
        F=B.at(h)*scale[None,:,:,None]
        self.mask=m.mask[m.mask%2==int(imaginary)]//2
        iw,jj=np.divmod(self.mask,m.L);self.iw=iw;self.jj=jj
        ref=m.refsel[iw]
        T=np.zeros((len(B.d),len(iw)))
        self.blocks=[]
        pairs=highgrams(m,imaginary)
        self.labels=[]
        for k,r in enumerate(m.refx):
            I=np.flatnonzero(ref==k)
            if not len(I):continue
            groups=[];labels=[];words=set(iw[I])
            for (p1,p2,im),terms in pairs.items():
                if not any(t[0] in words for t in terms):continue
                diagonal=p1==p2 and im!=2
                labels.append((p1,p2,im))
                D=np.zeros((len(h),len(I)))
                for a,i,z in terms:
                    ids=np.flatnonzero(iw[I]==a)
                    if not len(ids):continue
                    J=I[ids];o=jj[J]
                    mult=z/B.scale[a,o]
                    if i:mult*=-m.sg[o]
                    rec=(m.ft if i else m.fs)[a]
                    vec=F[:,:,rec,:][:,:,o]*mult
                    D[:,ids]+=vec[0]
                    if diagonal:T[:,J]+=wt@vec
                groups.append(D*np.sqrt(wt[:,None]*(2. if diagonal else 1.)))
            block=np.concatenate(groups)
            self.blocks.append((I,block))
            self.labels.append(labels)
        self.T=T
    def spectral(self,K=None,slope=0.,scale=1.):
        """Return singular directions of the mean-square high response."""
        if K is None:K=self.b.m.K
        sig=[];mat=[]
        self.scale=np.broadcast_to(scale,self.jj.shape)
        for I,A in self.blocks:
            ii=(self.jj[I]<2*K);J=I[ii]
            w=np.exp(-slope*self.jj[J])*self.scale[J]
            U,s,V=la.svd(A[:,ii]*w,full_matrices=False,check_finite=False)
            sig.append(s)
            T=np.zeros((len(J),len(self.mask)))
            T[:,J]=V*w
            mat.append(T)
        return np.concatenate(sig),np.concatenate(mat)
    def projector(self,K,reg,slope=0.,power=1.,s0=None):
        s,V=self.spectral(K,slope=slope) if s0 is None else s0
        return V/(np.hypot(s,reg)**power)[:,None]
class Low:
    """Profile all lower levels and physical products with real probes."""
    def __init__(self,B,q,n,K=None,add=(),seed=61254,amp=.02,mode='rev',**kw):
        self.free=mode=='free'
        self.B=B
        self.n=n
        if K is None:K=B.m.K
        self.m,self.x,self.active,self.anti,self.sign=thinmodel(q,n,B.m.e,K,add=add,amp=amp,mode=mode,seed=seed)
        self.chart=B.restrict(self.m)
        self.y0=self.m.pack(self.x)
        self.y=self.y0.copy()
        self.live=np.flatnonzero(self.m.mask%2==0)
        if self.free:self.live=np.r_[self.live,np.flatnonzero(self.m.mask%2==1)]
        self.mask=self.m.mask[self.live]//2
        self.curr=None
        self.add=add;self.memo=None
    def raw(self,x,jac=False):
        if self.curr is not None and np.array_equal(self.curr,x) and (not jac or self.jac is not None):
            return self.res,self.jac
        self.curr=x.copy()
        self.y[self.active]=x
        m=self.m;B=self.chart
        v=m.unpack(self.y)
        if jac:
            raw,J=B.ev(v,jac=True)
            J=m.applyjac(self.y,J[self.live])[:,self.active]
            poly,dp=B.poly(v[:m.e],True)
            J[:,:m.e]+=(dp@self.T).T
            self.jac=J
            self.res=raw[self.live]+poly@self.T
        else:
            poly=B.poly(v[:m.e])
            self.jac=None
            self.res=realimag(B.ev(v))[m.mask[self.live]]+poly@self.T
        return self.res,self.jac
    def solve(self,W,T=None,*,bound=.0008,cap=19.,steps=96,hold=(),gap=None,minh=None,limit=.37,quiet=True):
        m=self.m;e=m.e
        self.T=T if T is not None else np.zeros((len(self.chart.d),len(self.live)))
        self.curr=None;self.jac=None
        self.W=W
        y=self.y[self.active]
        lo=np.full(len(y),-cap);hi=-lo
        lo[:e]=self.B.ext-bound;hi[:e]=self.B.ext+bound
        h=self.x[:m.n]
        lo[e:m.n]=np.maximum(h[e:]-limit,1.08);hi[e:m.n]=np.minimum(h[e:]+limit,self.B.basis.hi)
        if gap is not None:hi[e:self.n]=np.minimum(hi[e:self.n],gap)
        if self.add:
            lo[self.n:m.n]=h[e-1]+.01 if minh is None else minh
            hi[self.n:m.n]=6.49
        use=np.flatnonzero(~np.isin(self.active,hold))
        z0=y[use].copy()
        def eval0(z,jac=False):
            y[use]=z
            r,J=self.raw(y,jac)
            if jac:return W@J[:,use]
            return W@r
        res0=eval0(z0)
        R=least_squares(eval0,np.clip(z0,lo[use],hi[use]),jac=partial(eval0,jac=True),bounds=(lo[use],hi[use]),x_scale='jac',
             ftol=2.e-11,xtol=5.e-14,gtol=5.e-14,max_nfev=steps,verbose=int(not quiet))
        eval0(R.x)
        v=m.unpack(self.y)
        z=dict(**m.export(v),anti=None if self.anti is None else self.anti.tolist(),sign=self.sign.tolist(),
               rms=float(np.mean(self.res**2)**.5),initial=float(la.norm(res0)),cost=float(la.norm(R.fun)),steps=R.nfev,
               extshift=(v[:e]-self.B.ext).tolist(),active=R.active_mask.tolist(),maxX=max(abs(self.y[m.n:])))
        return z

def logtest(B,name,n,cut,K,reg=1.e-10,mode='rev',add=(),verbose=True,**kw):
    init=perf_counter()
    q=baseline(name)
    m=Natural(B.c,B.full.e,B.full.e,B.full.e+1,K,B.full.N,True,True,H=B.full.H)
    b=B.restrict(m)
    P=Tail(b,cut)
    s,V=P.spectral()
    D=Low(b,q,n,mode=mode,add=add)
    info=[]
    if verbose:print('ready %.3fs'%(perf_counter()-init),name,n,cut,len(s),'s',np.round(np.log10(np.percentile(s,[0,10,25,50,100])),2),flush=True)
    for eps in np.atleast_1d(reg):
        W=P.projector(K,eps,s0=(s,V))
        z=D.solve(W,P.T,gap=cut,**kw)
        v=np.asarray(z['v']);r=W@D.res
        ang=np.linalg.norm(D.m.array(v)[:2,:2,1+D.n:],axis=(0,1))
        z.update(regularization=float(eps),weak=ang.tolist(),cut=cut,mode=mode,nlow=n)
        if verbose:print('%.2fs'%(perf_counter()-init),'eps%.2g n%d initial %.4g final%.4g max%.4g largestX%.3g'%(eps,z['steps'],z['initial'],z['cost'],max(abs(r)),z['maxX']),
                 np.round(v[:D.m.n],8),np.round(ang,6),sum(np.abs(z['active'])),flush=True)
        info.append(z)
    return info
if __name__=='__main__':
    Q=sys.argv[1] if len(sys.argv)>1 else 'G0A0'
    e=int(sys.argv[2]) if len(sys.argv)>2 else 3
    k=int(sys.argv[3]) if len(sys.argv)>3 else 22
    B=Bank(Q)
    if e!=B.m.e:
        m=Natural(B.c,e,e,e+1,k,B.m.N,True,True,H=B.m.H)
        B=B.restrict(m)
    for n,cut in [(3,6.65),(4,7.83),(5,8.91),(6,9.97),(8,11.8),(10,13.3),(14,15.28)]:
        if e==2:
            q=baseline(Q);m=Natural(B.c,e,e,e+1,k,B.full.N,True,True,H=B.full.H)
            z=B.restrict(m);P=Tail(z,cut)
            D=Low(z,q,n)
            sv=P.spectral()
            for eps in (1e-6,1e-9,1e-11):
                r=D.solve(P.projector(k,eps,s0=sv),P.T,gap=cut)
                print(n,eps,r['cost'],np.round(r['v'][:6],9),r['steps'],flush=True)
        else:logtest(B,Q,n,cut,k,[1.e-5,1.e-8,1.e-10,1.e-12],steps=68)

