"""Like-for-like local identifiability. Physical c is an additional
unknown on the same nonlinear least-squares problem as the light
dimensions and vertices. No polynomial in the fitted light trajectories.
Only the four kinematic arguments c,h1,h2,h3 have a local chart.

The mean Cardy high response and its Gram covariance move with all four
kinematic variables. Recompute the whitening in every evaluation.
Block SVD gives either the projected Gauss-Newton derivative or the
exact derivative of the positive symmetric inverse square root.
"""
import numpy as np
from ablation_table import *
from light_charge import key_c, readresult
from profile_tail import highgrams, realimag, Tail, eliminate, la, least_squares, partial
from chart import Chart
from natural import scale01
from scan import saverec
import cardy
from scipy.special import roots_legendre
import itertools as it
import copy
from functools import lru_cache
def rotation(u,powers):
    return np.prod(u**powers,axis=-1)
class Table:
    def __init__(self,case,degree=3,center=None,settings=settings,step=step,freeze=()):
        e,K,N,bits,H=settings
        self.case=case;self.degree=degree
        self.u=u=params(case) if center is None else np.asarray(center)
        self.step=step
        self.spec=settings
        self.m=m=Natural(u[-1],e,e,e+1,K,N,True,True,H=H)
        self.basis=make_basis(m.c,N,K,H)
        keys=[k for k in points(degree,e+1) if not any(k[i] for i in freeze)]
        ii=np.array(keys);self.ix=ii
        self.points=stencil[ii]
        self.coords=u+self.points*step
        self.inv=np.linalg.inv(rotation(self.points[:,None,:],ii))
        self.dex=np.maximum(0,ii[:,None,:]-np.eye(e+1,dtype=int))
        rec=i32(m.recs)-1
        exists=np.any(rec[:,:,None]==np.arange(e)[None,None,:],axis=1)
        exists=np.column_stack([exists,np.ones(len(rec),dtype=bool)])
        self.hs=h=np.r_[0.,self.basis.x]
        values=np.empty((len(keys),len(h),len(rec),m.L))
        for j,k in enumerate(keys):
            with np.load(directory(case)/f'p{j:03d}.npz') as data:
                assert np.array_equal(data['p'],self.coords[j])
                assert np.array_equal(data['hs'],h)
                ids=data['ids']
                values[j][:,ids]=data['F']
                if not j:self.ref=data['ref']
                else:
                    for l in np.setdiff1d(np.arange(len(rec)),ids):
                        jj=keys.index(tuple(np.array(k)*exists[l]))
                        assert jj<j
                        values[j,:,l,:]=values[jj,:,l,:]
        ids=[list(map(tuple,m.refx)).index(tuple(t)) for t in np.sort(rec,axis=1)]
        amp=np.max(abs(values[0,1:]/self.ref[ids][None,:,:]),axis=2)
        self.off=np.array([.88,3.8,14.,48.])
        A=np.column_stack([np.ones(len(h)-1),h[1:],np.log1p(h[1:,None]/self.off)])
        self.coef=-np.linalg.lstsq(A,np.log(np.maximum(amp,1.e-280)),rcond=None)[0]
        values[:,1:]*=np.exp(self.logw(h[1:]))[None,:,:,None]
        self.data=self.transform(values)
    def transform(self,z):
        # Subtract constants before converting shifted nodes to monomials.
        z[1:]-=z[0]
        zero=z[0].copy()
        z[0]=0.
        v=(self.inv@z.reshape(len(z),-1)).reshape(z.shape)
        v[0]=zero
        return v
    def logw(self,h):
        return np.column_stack([np.ones(len(h)),h,np.log1p(h[:,None]/self.off)])@self.coef
    def der(self,h):
        return -np.column_stack([np.ones(len(h)),1./(h[:,None]+self.off)])@self.coef[1:]
    def mon(self,p):
        t=(p-self.u)/self.step
        return rotation(t,self.ix), (rotation(t,self.dex)*self.ix/self.step).T
    def evaluate(self,h,grad=False):
        basis=self.basis.matrix(h,grad)
        if grad:B,T=basis
        else:B=basis
        inv=np.exp(-self.logw(h))[None,:,:,None]
        Z=self.data[:,1:].reshape(len(self.data),len(self.hs)-1,-1)
        F=(B@Z).reshape(len(Z),len(h),len(self.m.recs),self.m.L)*inv
        if not grad:return F
        G=(T@Z).reshape(F.shape)*inv+F*self.der(h)[None,:,:,None]
        return F,G
class Direct(Chart):
    def __init__(self,tab,m):
        self.tab=t=tab;self.m=m
        self.crad=t.step[-1]
        assert m.recs==t.m.recs and m.L<=t.m.L
        self.sc=t.ref[m.refsel,:m.L]
        self.val=t.data.reshape(len(t.data),-1)
    def tensors(self,ext,h,c,grad=False):
        T=self.tab
        z,dz=T.mon(np.r_[ext,c])
        if grad:B,D=T.basis.matrix(h,True)
        else:B=T.basis.matrix(h)
        inv=np.exp(-T.logw(h))[:,:,None]
        def blocks(arr):
            return f64(arr.reshape(len(h)+1,-1,T.m.L)[:,:,:self.m.L].transpose(1,0,2))
        def body(q,mat):
            t=mat@q[1:]
            return (t.reshape(len(h),-1,T.m.L)*inv).reshape(len(h),-1)
        q=(z@self.val).reshape(len(T.hs),-1)
        U=body(q,B)
        F=blocks(np.vstack([q[:1],U]))
        if not grad:return F,self.sc
        G=blocks(np.vstack([np.zeros_like(q[:1]),body(q,D)]))
        G[:,1:]+=T.der(h).T[:,:,None]*F[:,1:]
        V=[]
        for a in (dz@self.val).reshape(len(T.u),len(T.hs),-1):
            V.append(blocks(np.vstack([a[:1],body(a,B)])))
        return F,self.sc,G,np.asarray(V),np.zeros((len(T.u),*self.sc.shape))

class MovingGram:
    """Profile a common positive mean plus a signed fluctuation in
    weighted Gram coordinates. No information about any missing levels."""
    def __init__(self,tab,m,cut,nh=160,imag=False):
        self.tab=T=tab
        self.cut=cut;self.m=m
        e,K,N,bits,H=T.spec
        x,w=roots_legendre(nh)
        z=.5*(1+x)
        h=cut+(H-cut)*(.68*z+.32*z*z)
        dh=(H-cut)*(.68+.64*z)*w/2.
        self.grid=h
        mask=m.mask%2==int(imag)
        index=m.mask[mask]//2
        iw,jj=np.divmod(index,m.L)
        self.live=np.flatnonzero(mask);self.iw=iw;self.jj=jj
        ref=m.refsel[iw];sc=T.ref[m.refsel,:m.L]
        base=T.evaluate(h)[:,:,:,:m.L]
        vals=(rotation(T.points[:,None,:],T.ix)@base.reshape(len(base),-1)).reshape(base.shape)
        sw=[]
        rec=i32(m.recs)-1
        for f,p in zip(vals,T.coords):
            c=p[e];ext=np.sqrt(p[:e]-(c-1)/24);u=np.sqrt(h-(c-1)/24)
            rt=np.sqrt(cardy.rho0(c,u)*dh/(2*u))
            sw.append(rt)
            grid={(i,j):scale01(c,ext[i],ext[j],u) for i in range(e) for j in range(e)}
            scale=np.stack([grid[i,j]*grid[k,l] for i,j,k,l in rec],axis=1)
            f*=rt[:,None,None]*scale[:,:,None]
        # Inputs in vals are evaluations, not yet polynomial coefficients.
        sw=np.array(sw)
        avg=np.zeros((len(vals),len(iw)))
        self.blocks=[]
        pairs=highgrams(m,imag)
        for k,r in enumerate(m.refx):
            I=np.flatnonzero(ref==k)
            if not len(I):continue
            groups=[];words=set(iw[I])
            for (p1,p2,im),terms in pairs.items():
                if not any(t[0] in words for t in terms):continue
                diag=p1==p2 and im!=2
                D=np.zeros((len(vals),nh,len(I)))
                for a,i,z in terms:
                    ids=np.flatnonzero(iw[I]==a)
                    if not len(ids):continue
                    J=I[ids];o=jj[J]
                    mult=z/sc[a,o]
                    if i:mult*=-m.sg[o]
                    recid=(m.ft if i else m.fs)[a]
                    vec=vals[:,:,recid,:][:,:,o]*mult
                    D[:,:,ids]+=vec
                    if diag:avg[:,J]+=np.einsum('ph,phj->pj',sw,vec)
                groups.append(D*(np.sqrt(2.) if diag else 1.))
            G=T.transform(np.concatenate(groups,axis=1))
            self.blocks.append((I,G.reshape(len(G),-1)))
        self.T=T.transform(avg)
        self.cached=None
    def factorize(self,p,eps):
        if self.cached is not None and np.array_equal(self.cached[:-1],p) and self.cached[-1]==eps:return
        z,dz=self.tab.mon(p)
        self.offset=z@self.T
        self.do=(dz@self.T).T
        self.spectral=[]
        for I,M in self.blocks:
            A=(z@M).reshape(-1,len(I))
            U,s,V=la.svd(A,full_matrices=False,check_finite=False)
            den=np.hypot(s,eps)
            self.spectral.append((I,M,U,s,V,den))
        self.dz=dz;self.cached=np.r_[p,eps]
    def apply(self,p,eps,r,J=None,kind='sym'):
        self.factorize(p,eps)
        raw=r[self.live]+self.offset
        v=np.empty(len(self.live))
        jac=J is not None
        if jac:
            L=J[self.live].copy()
            L[:,self.idx]+=self.do
        else:L=None
        for I,M,U,s,V,d in self.spectral:
            vr=(V@raw[I])/d
            v[I]=V.T@vr
            if jac:
                W=V@L[I]
                delta=(self.dz@M).reshape(len(self.idx),-1,len(I))
                if kind=='sym':
                    # S = sqrt(A^T A + eps^2 I). dS satisfies
                    # S dS+dS S=d(A^T A). Use its eigenbasis.
                    H=((U.T@delta)@V.T)*s[None,:,None]
                    S=(H+H.transpose(0,2,1))/(d[None,:,None]+d[None,None,:])
                    W[:,self.idx]-=(S@vr).T
                elif kind=='proj':
                    g=-U@((s/d)*vr)
                    W[:,self.idx]+=V@np.einsum('j,kji->ik',g,delta)
                elif kind!='naive':raise ValueError(kind)
                L[I]=V.T@(W/d[:,None])
        return v,L
def source(case):
    # Rough vertices from previous numerical fits. Only retained entries
    # are used, and the symmetry zeros are deliberately perturbed.
    from jetbank import baseline
    if case=='orbit':return baseline('G1A-1')
    s={'branch':1.15,'near':1.1481,'far':1.153}[case]
    return readresult('lightP[ABC]' if case!='near' else 'lightP[DE]',key_c(s))
def cut_at(case,n,extra=.25):
    q=source(case)
    return float(round(q['v'][n-1],1)+extra)
def commonseed(T,n,K,mode='rev',seed=617,amp=.03,jitter=.000085,upper=.012,start=0.,seeddata=None):
    q=source(T.case) if seeddata is None else seeddata
    a,v=Natural.load(q)
    e=T.m.e
    m=Natural(float(T.u[-1]),e,e,n,K,T.m.N,True,True,H=T.m.H)
    x=m.from_model(a,v)
    j=np.random.default_rng(seed)
    y=m.pack(x)
    y[:e]=T.u[:e]+j.uniform(-jitter,jitter,e)
    y[e:n]=np.round(y[e:n],2)+j.uniform(-upper,upper,n-e)
    y[n:]=np.round(y[n:],2)+j.normal(size=len(y)-n)*amp
    sign=q['sign'][:n] if mode=='orb' else [1]*n
    anti=q['anti'][:n] if mode!='free' else None
    d=eliminate(m,y,sign,anti)
    active=np.setdiff1d(np.arange(m.nx),d)
    return m,active,np.r_[y,T.u[-1]+start],sign,anti

class Coupled:
    def __init__(self,T,n,K,mode='rev',cut=None,nh=156,kind='sym',**kw):
        self.T=T;self.n=n;self.K=K;self.mode=mode;self.kind=kind
        self.m,self.active,self.y,self.sign,self.anti=commonseed(T,n,K,mode,**kw)
        self.active=np.r_[self.active,self.m.nx]
        self.nu=np.r_[np.arange(self.m.e),len(self.active)-1]
        self.theta=np.r_[np.arange(self.m.e),self.m.nx]
        self.box=step if self.m.e==3 else T.step
        self.b=Direct(T,self.m)
        self.cut=cut if cut is not None else cut_at(T.case,n)
        self.grams=[MovingGram(T,self.m,self.cut,nh,imag) for imag in range(1+int(mode=='free'))]
        for g in self.grams:g.idx=self.nu
        self.eps=1.e-8
        self.cache=None
    def raw(self,x,jac=False):
        self.y[self.active]=x
        c=x[-1];m=self.m;y=self.y[:-1]
        v=m.unpack(y)
        if jac:
            r,J=self.b.ev(v,c=c,jac=True)
            J[:,:-1]=m.applyjac(y,J[:,:-1])
            return r,J[:,self.active]
        return realimag(self.b.ev(v,c=c))[m.mask],None
    def ev(self,x,jac=False):
        if self.cache is not None and np.array_equal(self.cache,x) and (not jac or self.L is not None):
            return self.L if jac else self.r
        r,J=self.raw(x,jac)
        V=[g.apply(x[self.nu],self.eps,r,J,self.kind) for g in self.grams]
        self.r=np.hstack([v for v,L in V])
        self.L=np.vstack([L for v,L in V]) if jac else None
        self.cache=x.copy()
        return self.L if jac else self.r
    def solve(self,eps,x0=None,hold=(),steps=42,window=1.48,verbose=0,local=False):
        self.eps=eps;self.cache=None
        x=self.y[self.active].copy() if x0 is None else x0.copy()
        use=np.flatnonzero(~np.isin(self.active,hold))
        lo=-np.ones(len(x))*24.
        hi=-lo
        lo[self.nu]=self.T.u-self.box*window
        hi[self.nu]=self.T.u+self.box*window
        e=self.m.e
        lo[e:self.n]=self.T.u[e-1]+.025
        hi[e:self.n]=self.cut-.001
        if local:
            lo[e:self.n]=np.maximum(x[e:self.n]-.38,lo[e:self.n])
            hi[e:self.n]=np.minimum(x[e:self.n]+.38,hi[e:self.n])
        def fun(z,jac=False):
            x[use]=z
            if jac:return self.ev(x,True)[:,use]
            return self.ev(x)
        init=la.norm(fun(x[use]))
        res=least_squares(fun,np.clip(x[use],lo[use],hi[use]),bounds=(lo[use],hi[use]),x_scale='jac',
                    ftol=2.e-10,xtol=1.e-13,gtol=1.e-12,max_nfev=steps,verbose=verbose,jac=partial(fun,jac=True))
        x[use]=res.x
        self.cache=None
        L=self.ev(x,True);r=self.r
        s=self.record(x)
        A=L[:,:-1];d=L[:,-1];raw=la.norm(d)
        col=np.maximum(la.norm(A,axis=0),1.e-30)
        du,_,rank,sv=la.lstsq(A/col,-d,cond=2.e-13)
        du/=col
        marginal=la.norm(d+A@du)
        s.update(eps=eps,cost=la.norm(r),initial=init,steps=res.nfev,active=res.active_mask.tolist(),status=int(res.status),
            fixed=raw,profile=marginal,fraction=marginal/raw if raw else None,rank=int(rank),mins=float(sv[-1]),
            slope=du[:self.n].tolist(),zi=((x[self.nu]-self.T.u)/self.box).tolist())
        return x,s
    def record(self,x):
        self.y[self.active]=x
        m=self.m
        v=m.unpack(self.y[:-1])
        a=m.export(v)
        a.update(c=float(x[-1]),sign=self.sign,anti=self.anti,mode=self.mode,case=self.T.case,cut=self.cut,
               origin=self.T.u.tolist(),degree=self.T.degree,kind=self.kind)
        return a
    def test(self,ep=1.e-6,dx=2.e-8):
        self.eps=ep;self.cache=None
        x=self.y[self.active]
        J=self.ev(x,True)
        y=self.r
        print('shape',self.T.case,J.shape,'norm',la.norm(y),flush=True)
        for i in [0,1,2,3,7,-1]:
            a=x.copy();b=x.copy();a[i]+=dx;b[i]-=dx
            r=self.ev(a);t=self.ev(b)
            g=(r-t)/(2*dx)
            print('jac',i,'%.3g ratio%.3g gradient%.3g'%(la.norm(J[:,i]),la.norm(g-J[:,i])/la.norm(J[:,i]),
               abs(y@(g-J[:,i]))/max(1.e-24,abs(y@J[:,i]))),flush=True)
def compare(T,n,K,mode='rev',cut=None,nh=156,kind='sym',starts=(-.000010,.000010),seed=617,amp=.03,
            eps=(1.e-5,1.e-7,1.e-9,1.e-11),out='matched',steps=42,window=1.48,**kw):
    tic=perf_counter()
    A=Coupled(T,n,K,mode,cut,nh,kind,seed=seed,amp=amp,**kw)
    print('prep',T.case,n,K,mode,'cut',A.cut,'nh',nh,'t%.3f'%(perf_counter()-tic),flush=True)
    for start in starts:
        _,active,init,_,_=commonseed(T,n,K,mode,seed=seed,amp=amp,start=start,**kw)
        x=init[A.active]
        for ep in eps:
            x,q=A.solve(ep,x,steps=steps,window=window)
            q.update(start=start,seed=seed,amp=amp,nh=nh,initdata=init.tolist())
            saverec(out,q)
            print(T.case,n,K,mode,'st%.2g ep%.1g c%.12f score%.6g prof%.4g it%d b%d ext%.2g t%.2f'%(
                start,ep,q['c'],q['cost'],q['profile'],q['steps'],sum(np.abs(q['active'])),
                max(abs(np.asarray(q['zi'][:3]))),perf_counter()-tic),np.round(q['v'][:3],9),flush=True)
    return A
if __name__=='__main__':
    a=sys.argv
    for case in a[1].split(','):
        t=Table(case,int(a[2]))
        for n in map(int,a[3].split(',')):
            for mode in a[4].split(','):
                if a[5]=='test':
                    S=Coupled(t,n,int(a[6]),mode)
                    S.test()
                else:compare(t,n,int(a[6]),mode,out=a[5],**dict(zip(['nh','seed','amp','steps','window'],[T(z) for T,z in zip([int,int,float,int,float],a[7:])])))

