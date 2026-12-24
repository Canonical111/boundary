"""A common set of Hermitian generator matrices in a spectral basis.

One-based field indices. h[0]=0 is the vacuum. c_iaj with a<=k, i<=e is
stored up to cyclic and reversal identifications. Entries with no generator
are undefined. Only intermediate levels use the >e part of the spectrum.
Use i,a,j,b as external words in commutator matrix elements.
"""
from base import *
from scipy.optimize import least_squares,nnls
import itertools as it
import json
lib.assemble.restype=None
def words(k,e):
    return sorted(set(min(orbit((i,a,j,b))) for i,j in it.product(range(1,e+1),repeat=2)
                for a,b in it.product(range(1,k+1),repeat=2)))
def key(w):return ''.join(map(str,w))
def parity(abc):
    return (-1)**sum(x>y for x,y in it.combinations(abc,2))
def triples(k,e,n,imag=True):
    ir=np.full((e,e,n+1),-1,dtype='i')
    ii=ir.copy();sg=ir.copy();keys={}
    for m in range(1,n+1):
        for i,j in it.product(range(1,e+1),repeat=2):
            a=(i,j,m);r=tuple(sorted(a))
            if r[0]>k:continue
            u=(i-1,j-1,m)
            ir[u]=keys.setdefault(r,n+len(keys))
            if imag and len(set(a))==3:
                ii[u]=keys.setdefault((*r,'i'),n+len(keys))
                sg[u]=parity(a)
    return keys,ir,ii,sg
def realimag(z):
    return np.ascontiguousarray(z,dtype=complex).view(float).ravel()
class Model:
    def __init__(self,c,k,e,n,K,N,imag=True,dd=False,omit=(),only=None,H=40.,adaptive=True):
        assert 1<=k<=e<=n
        self.c=c;self.k=k;self.e=e;self.n=n;self.d=(c-1)/24;self.imag=imag
        self.K=K;self.L=L=2*K;self.N=N;self.dd=dd;self.H=H;self.adaptive=adaptive
        self.words=ws=[w for w in words(k,e) if key(w) not in omit and (only is None or key(w) in only)]
        self.keys,self.ir,self.ii,self.sign=triples(k,e,n,imag)
        self.nx=n+len(self.keys)
        self.zerokeys=tuple(self.keys)
        self.indices=i32([r[:3] for r in self.keys])-1
        self.trans=np.where(self.indices[:,2]>=e)[0]
        self.a,self.b,self.m=self.indices[self.trans].T
        self.rows=n+self.trans
        self.word=i32(ws)-1
        recs=self.recs=sorted(set(canon(w) for w in ws)|set(canon(w[-1:]+w[:3]) for w in ws))
        self.fs=i32([recs.index(canon(w)) for w in ws])
        self.ft=i32([recs.index(canon(w[-1:]+w[:3])) for w in ws])
        self.ker=Kernel(c,N,L,i32(recs)-1,dd)
        self.refx=i32(sorted(set(tuple(sorted(i)) for i in ws)))-1
        self.refsel=i32([list(map(tuple,self.refx+1)).index(tuple(sorted(w))) for w in ws])
        self.ref=Kernel(c,N,L,[(m,)*4 for m in range(len(self.refx))],dd)
        self.pa=[ptr(a) for a in (self.word,self.fs,self.ft,self.ir,self.ii,self.sign)]
        self.sg=(-1.)**np.arange(L)
        self.mask=self.masking()
        self.tail=None
        self.last=None
    def masking(self):
        # Remove analytically zero components of generator equations.
        mask=np.ones((len(self.words),self.L,2),dtype=bool)
        if not self.imag:mask[:,:,1]=False
        for i,w in enumerate(self.words):
            if w==w[::-1] or w==(w[1],w[0],w[3],w[2]):
                mask[i,:,1]=False
            if (w[0]==w[2] or w[1]==w[3]):
                mask[i,::2,0]=False
                mask[i,1::2,1]=False
        return np.flatnonzero(mask.ravel())
    def unpack(self,y):
        v=y.copy()
        if self.adaptive:
            # Just a change of optimizer coordinates, never a coupling prior.
            E=y[self.a]+y[self.b]+.45
            x=y[self.m]*1.18
            ell=np.log(np.maximum(x/E,1.))
            u=np.minimum(E-x,0.)
            v[self.rows]*=np.exp(u+E*ell)
        return v
    def applyjac(self,y,J):
        if not self.adaptive:return J
        E=y[self.a]+y[self.b]+.45
        x=y[self.m]*1.18
        ell=np.log(np.maximum(x/E,1.))
        u=np.minimum(E-x,0.)
        rows=self.rows
        J[:,rows]*=np.exp(u+E*ell)
        for t in range(self.e,self.n):
            s=np.flatnonzero(self.m==t)
            J[:,t]+=J[:,rows[s]]@(1.18*y[rows[s]]*(np.minimum(E[s]/x[s],1)-1))
        for t in range(self.e):
            s=np.flatnonzero((self.a==t)|(self.b==t))
            if len(s):J[:,t]+=J[:,rows[s]]@(y[rows[s]]*ell[s]*(1+(self.a[s]==self.b[s])))
        return J
    def pack(self,v):
        x=v.copy();x[self.n:]=1.
        y=v.copy();y[self.n:]/=self.unpack(x)[self.n:]
        return y
    def array(self,v):
        x=np.r_[v,0.]
        U=x[self.ir]+1j*(self.sign*x[self.ii])
        U[:,:,0]=np.eye(self.e)
        return U
    def edges(self,v):
        return {key(r) if len(r)<4 and self.n<10 else ','.join(map(str,r)):v[j] for r,j in self.keys.items()}
    def export(self,v):
        return dict(c=self.c,k=self.k,e=self.e,n=self.n,K=self.K,N=self.N,H=self.H,imag=self.imag,dd=self.dd,words=[key(w) for w in self.words],v=v.tolist())
    @classmethod
    def load(cls,d,**kw):
        cfg={q:d[q] for q in ['c','k','e','n','K','N','imag','dd','H']}
        return cls(**dict(cfg,**kw)),f64(d['v'])
    def from_model(self,m,v,permutation=None,defaults=None):
        # permutation gives old index of each new field, 0 for an added field.
        if permutation is None:permutation=[j if j<=m.n else 0 for j in range(1,self.n+1)]
        x=np.zeros(self.nx) if defaults is None else defaults.copy()
        assert len(permutation)==self.n
        for i,j in enumerate(permutation):
            if j:x[i]=v[j-1]
        for r,pos in self.keys.items():
            w=tuple(permutation[j-1] for j in r[:3])
            old=tuple(sorted(w))+r[3:]
            if old in m.keys:x[pos]=v[m.keys[old]]*(parity(w) if len(r)==4 else 1)
        return x
    def scale(self,ext):
        ref=self.ref(ext[self.refx].mean(axis=-1),[0.])[0][:,0,:]
        return np.sqrt(1.+ref[self.refsel]**2)
    def amps(self,U):
        i,j,k,l=self.word.T
        return U[i,j]*U[k,l],U[l,i]*U[j,k]
    def sums(self,s,t,F):
        return np.einsum('wm,wml->wl',s,F[self.fs])-np.einsum('wm,wml->wl',t,F[self.ft])*self.sg
    def ev(self,v,grad=False,change=None,eps=1.e-6,central=False):
        h=np.r_[0.,v[:self.n]];ex=v[:self.e]
        U=self.array(v);A,B=self.amps(U)
        scale=self.scale(ex)
        F,dF=self.ker(ex,h)
        tail=0. if self.tail is None else self.tail(ex)
        if not grad:return (self.sums(A,B,F)+tail)/scale
        shape=(len(self.words),self.L)
        J=np.zeros((2*shape[0]*self.L,len(v)))
        y=np.zeros(shape,dtype=complex)
        lib.assemble(self.L,self.n+1,shape[0],self.nx,self.e,*self.pa,ptr(U),ptr(F),ptr(dF),ptr(scale),ptr(y),ptr(J))
        y+=tail/scale
        def at(ep):
            ft=self.ker(ep,h)[0]
            tp=tail if self.tail is None else self.tail(ep)
            return (self.sums(A,B,ft)+tp)/self.scale(ep)
        for j in (range(self.e) if change is None else change):
            step=eps*max(.15,abs(ex[j]))
            ep=ex.copy();ep[j]+=step
            yp=at(ep)
            if central:
                ep[j]-=2*step
                J[:,j]+=realimag(yp-at(ep))/(2*step)
            else:J[:,j]+=realimag(yp-y)/step
        return realimag(y)[self.mask],J[self.mask]
    def stats(self,v):
        r=self.ev(v)
        return dict(rms=np.mean(abs(r)**2)**.5,peak=float(abs(r).max()),
                    per={key(w):np.mean(abs(a)**2)**.5 for w,a in zip(self.words,r)})
    def ls(self,v,maxeval=100,freeze=(),setbounds=None,full=False,priors=None,tol=3e-10,
           central=False,eps=7e-7,track=False,weight=None,method='trf',gtol=1e-14):
        n,e=self.n,self.e
        lo=np.full(self.nx,-np.inf);hi=-lo
        lo[:n]=self.d+.002;hi[:e]=min(self.H-.01,6.1);hi[e:n]=self.H
        if setbounds:setbounds(lo,hi)
        active=np.ones(len(v),bool);active[list(freeze)]=False
        change=np.where(active[:e])[0]
        y=self.pack(v)
        la=lo[active];ha=hi[active]
        y0=np.clip(y[active],la+1e-9,ha-1e-9)
        tag=None
        if weight is not None:sc=np.repeat(np.broadcast_to(weight,(len(self.words),self.L)).ravel(),2)[self.mask]
        def run(x,jac):
            nonlocal tag
            if tag is None or not np.array_equal(tag,x):
                tag=x.copy();y[active]=x
                u=self.unpack(y)
                r,J=self.ev(u,True,change,eps=eps,central=central)
                if track:print('step',np.linalg.norm(r),u[:n],flush=True)
                if weight is not None:r*=sc;J*=sc[:,None]
                if priors is not None:
                    d,P=priors(self,u);r=np.concatenate((r,d));J=np.concatenate((J,P))
                J=self.applyjac(y,J)
                self.last=(r,np.ascontiguousarray(J[:,active]))
            return self.last[int(jac)]
        opt=least_squares(lambda x:run(x,False),y0,jac=lambda x:run(x,True),bounds=(la,ha),x_scale='jac',max_nfev=maxeval,
                          method=method,ftol=tol,xtol=tol,gtol=gtol)
        y[active]=opt.x;u=self.unpack(y)
        return (u,opt) if full else u
def check():
    rng=np.random.default_rng(855610)
    for k,e,n,im in [(2,2,9,True),(1,3,7,True),(2,3,12,False),(2,4,13,True)]:
        m=Model(8/7,k,e,n,5,20,imag=im)
        print(k,e,n,m.nx,m.mask.size,[key(w) for w in m.words])
        y=rng.normal(size=m.nx);y[:n]=np.r_[np.linspace(.28,1.62,e),np.sort(rng.uniform(2.1,13.4,n-e))]
        v=m.unpack(y)
        r,J=m.ev(v,True,central=True)
        s=realimag(m.ev(v))
        print('mask',np.max(abs(s[np.setdiff1d(np.arange(len(s)),m.mask)])),'res',max(abs(s[m.mask]-r)))
        J=m.applyjac(y,J)
        d=rng.normal(size=len(v));d/=np.linalg.norm(d)
        eps=2e-6
        g=(realimag(m.ev(m.unpack(y+eps*d)))-realimag(m.ev(m.unpack(y-eps*d))))[m.mask]/(2*eps)
        print('jac',np.linalg.norm(J@d-g)/np.linalg.norm(g),'pack',np.max(abs(m.pack(v)-y)))
        t=perf_counter();u,opt=m.ls(v,maxeval=20,full=True)
        print('ms eval',1000*(perf_counter()-t)/opt.nfev,m.stats(u)['rms'],u[:n])
if __name__=='__main__':check()
