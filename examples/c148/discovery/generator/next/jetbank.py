"""Taylor blocks at a fixed charge, with all external labels variable.

External interpolation parameters are independent of internal weight.
Use high precision for descendant recursion. For internal interpolation
store smooth scaled samples, using a fixed external reference per word.
"""
from pathlib import Path
import numpy as np
from natural import Natural,i32,key,f64,root,scale01
from smooth import Global
from mpkern import Precise
from time import perf_counter
import json,sys,os
from itertools import combinations_with_replacement
from functools import lru_cache

work=root/'next'
tables=work/'tables'
def readrows(path):
    with open(path) as f:return list(map(json.loads,f))
@lru_cache(maxsize=12)
def baseline(name):
    if name.startswith('G'):
        return next(q for q in readrows(root/'search'/'profile3'/f'grid{name[1]}_A.jsonl') if q['id']==name)
    if name[0]=='R':
        return json.loads((root/'diagnostic'/'recenter'/f'G0A{name[1:]}_22_new65'/'model02.json').read_text())
    if name.startswith('S'):
        from replay import cases
        return cases('saved')[name[1:]]
    return json.loads((work/name).read_text())
def derivs(e,deg):
    return [p for d in range(deg+1) for p in combinations_with_replacement(range(e),d)]
def point(p,e):
    return np.bincount(list(p),minlength=e) if p else np.zeros(e)
def basename(name,e,K,N,bits,hi):
    return tables/f'{Path(name).stem}_e{e}_k{K}_n{N}_b{bits}_h{hi:g}'
def loc(name,e,K,N,bits,hi,index):
    return basename(name,e,K,N,bits,hi)/f't{index:02d}.npz'
def make_basis(c,N,K,H):
    return Global(c,min(N,46),2*K,1.05,H,free=int(43+1.9*K+.86*H),dist=1.34)
def power(m,ext):
    return np.sum(ext[i32(m.recs)-1],axis=1)-.25*(m.c+1.)
def logfactor(A,h):
    return np.log1p(h[:,None]/.84)*A-2.60*h[:,None]
def produce(name,e=3,K=30,N=93,bits=448,H=61.,degree=2,part=0,procs=1,step=.00026,fast=1):
    t0=perf_counter()
    q=baseline(name);ext=np.array(q['v'][:e]);c=q['c']
    m=Natural(c,e,e,e+1,K,N,True,True)
    rec=i32(m.recs)-1
    basis=make_basis(c,N,K,H)
    h=np.r_[0.,basis.x]
    logw=logfactor(power(m,ext),h)
    path=basename(name,e,K,N,bits,H);path.mkdir(parents=True,exist_ok=True)
    for i,p in enumerate(derivs(e,degree)):
        if i%procs!=part:continue
        output=loc(name,e,K,N,bits,H,i)
        if output.exists():continue
        ph=point(p,e)
        if len(p)>=2 and p[0]==p[1]:ph[p[0]]=-1
        z=ext+ph*step
        use=np.flatnonzero(np.logical_and.reduce([np.any(rec==j,axis=1) for j in p])) if p else np.arange(len(rec))
        if fast:
            from fastvalue import values
            B=values(c,N,m.L,rec[use],bits,z,h)
        else:
            ker=Precise(c,N,m.L,i32(rec[use]),bits)
            B=ker(z,h)[0]
        if not i:
            kr=Precise(c,N,m.L,m.ref.assign,bits)
            ref=np.hypot(1.,kr(ext[m.refx].mean(axis=-1),[0.])[0][:,0,:])
        else:ref=None
        F=B.transpose(1,0,2)*np.exp(logw[:,use,None])
        assert np.isfinite(F).all()
        tmp=output.with_suffix(f'.{os.getpid()}.npz')
        np.savez(tmp,c=c,h=h,ext=ext,z=z,ph=ph,step=step,F=F,ref=ref if not i else [],inds=use,recs=rec)
        tmp.replace(output)
        print(name,e,K,N,bits,H,i,p,len(use),len(h),'%.3fs'%(perf_counter()-t0),flush=True)

if __name__=='__main__':
    args=sys.argv
    names=args[1].split(',')
    for name in names:
        produce(name,*[t(s) for t,s in zip([int,int,int,int,float,int,int,int,float,int],args[2:])])

from chart import Chart
import copy
class Bank(Chart):
    """High precision value and local derivatives in the external dimensions."""
    def __init__(self,name='G0A0',e=3,K=30,N=93,bits=448,H=61.,degree=2):
        t0=perf_counter()
        self.setup=(name,e,K,N,bits,H,degree)
        self.name=name
        self.crad=0.
        d=derivs(e,degree)
        mats=[]
        for i,p in enumerate(d):
            with np.load(loc(name,e,K,N,bits,H,i)) as a:
                if i==0:
                    self.ext=a['ext'];self.c=c=float(a['c'])
                    self.full=m=Natural(c,e,e,e+1,K,N,True,True,H=H)
                    self.basis=make_basis(c,N,K,H)
                    self.grid=a['h'];self.powers=power(m,self.ext)
                    assert np.max(abs(self.grid[1:]-self.basis.x))<1.e-10
                    self.ref=a['ref'];self.step=float(a['step'])
                    self.rad=np.full(e,self.step)
                    M=np.zeros((len(d),len(self.grid),len(m.recs),m.L))
                    M[0]=a['F']
                else:
                    assert float(a['step'])==self.step and np.array_equal(a['ext'],self.ext)
                    M[i][:,a['inds']]=a['F']-M[0][:,a['inds']]
                z=a['ph']
                mats.append([np.prod(z[list(r)]) for r in d])
        if len(d)>1:M[1:]=(np.linalg.inv(np.array(mats)[1:,1:])@M[1:].reshape(len(d)-1,-1)).reshape(M[1:].shape)
        # A joint displacement was sampled only on assignments containing
        # both affected fields. Its mixed derivative vanishes elsewhere.
        rec=i32(m.recs)-1
        for i,p in enumerate(d):
            for j in p:M[i][:,np.all(rec!=j,axis=1)]=0.
        self.F=M;self.d=d;self.degree=degree
        self.base=self;self.restrict_inplace(m)
        self.sec=perf_counter()-t0
    def restrict_inplace(self,m):
        r=self.base
        assert m.c==r.c and m.e<=r.full.e and m.L<=r.full.L
        self.m=m
        self.ids=np.asarray([r.full.recs.index(w) for w in m.recs])
        iref=np.asarray([list(map(tuple,r.full.refx)).index(tuple(t)) for t in m.refx])
        self.scale=r.ref[iref,:m.L][m.refsel]
        self.ext=r.ext[:m.e];self.rad=r.rad[:m.e]
        self.powers=r.powers[self.ids]
        self.d=derivs(m.e,self.degree)
        der=[r.d.index(w) for w in self.d]
        self.data=np.ascontiguousarray(r.F[np.array(der)[:,None],:,self.ids[None,:],:m.L].transpose(0,2,1,3))
        self.curve=self.data.reshape(len(der),-1)
        self.coeffs=np.array([point(p,m.e) for p in self.d],int)
        self.derex=np.maximum(self.coeffs[None,:,:]-np.eye(m.e,dtype=int)[:,None,:],0)
    def restrict(self,m):
        ch=copy.copy(self.base)
        ch.restrict_inplace(m)
        return ch
    def poly(self,x,grad=False):
        y=(x-self.ext)/self.step
        f=np.prod(y**self.coeffs,axis=1)
        if grad:return f,self.coeffs.T*np.prod(y**self.derex,axis=2)/self.step
        return f
    def logw(self,h):
        return logfactor(self.powers,h)
    def negder(self,h):
        return 2.60-self.powers[None,:]/(.84+h[:,None])
    def at(self,h,grad=False):
        B=self.basis.matrix(h,grad)
        if grad:B,T=B
        inv=np.exp(-self.logw(h))[None,:,:,None]
        A=self.data[:,1:].reshape(len(self.data),len(self.grid)-1,-1)
        F=(B@A).reshape(len(A),len(h),len(self.powers),self.m.L)*inv
        if not grad:return F
        der=self.negder(h)[None,:,:,None]
        V=(T@A).reshape(F.shape)*inv+der*F
        return F,V
    def tensors(self,ext,h,c,grad=False):
        assert c==self.c
        poly=self.poly(ext,grad)
        if grad:poly,d=poly
        tab=(poly@self.curve).reshape(len(self.grid),-1)
        def array(f):
            return f64(f.reshape(len(h)+1,-1,self.m.L).transpose(1,0,2))
        B=self.basis.matrix(h,grad)
        if grad:B,T=B
        inv=np.exp(-self.logw(h)).T[:,:,None]
        F=array(np.vstack([tab[:1],B@tab[1:]])); F[:,1:]*=inv
        if not grad:return F,self.scale
        G=array(np.vstack([np.zeros_like(tab[:1]),T@tab[1:]]))
        G[:,1:]*=inv
        G[:,1:]+=F[:,1:]*self.negder(h).T[:,:,None]
        if self.degree==0:
            return F,self.scale,G,(),()
        D=(d@self.curve).reshape(len(ext),len(self.grid),-1)
        V=np.concatenate([D[:,:1],B@D[:,1:]],axis=1).reshape(len(D),len(h)+1,-1,self.m.L).transpose(0,2,1,3)
        V[:,:,1:]*=inv
        return F,self.scale,G,V,np.zeros((len(ext),*self.scale.shape))
    def compare(self,ext=None,h=None,N=None,bits=512):
        m=self.m
        if ext is None:ext=self.ext
        if h is None:h=np.r_[ext,np.linspace(1.7,self.basis.hi-.5,26)]
        z=np.r_[0.,h]
        if N is None:N=m.N+6
        F,ref,G,V,E=self.tensors(ext,h,m.c,True)
        T,P=Precise(m.c,N,m.L,i32(m.recs)-1,bits)(ext,z)
        pb=np.sqrt(h-m.d);ex=np.sqrt(ext-m.d)
        sc=np.ones((len(m.recs),len(z)))
        for k,r in enumerate(m.recs):
            a,b,c,d=ex[np.array(r)-1]
            sc[k,1:]=scale01(m.c,a,b,pb)*scale01(m.c,c,d,pb)
            if a!=b or c!=d:sc[k,0]=0
        mult=sc[:,:,None]/self.ref[[list(map(tuple,self.full.refx)).index(tuple(sorted(np.array(w)-1))) for w in m.recs],None,:m.L]
        D=(F-T)*mult
        D1=(G-P)*mult;D1[:,0]=0
        for L in range(10,m.L+1,10):
            print('order',L,*('%.3g'%abs(y[:,:,:L]).max() for y in (T*mult,D,D1)),flush=True)
        return D,D1

