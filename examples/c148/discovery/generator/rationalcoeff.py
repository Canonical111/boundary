"""Rational interpolation of descendant coefficients before taking moments.

This is for the search, not certification. A common barycentric matrix
applies to all descendant levels and orderings in a problem. The
subsequent Laguerre transform treats the h dependence analytically.
Recompute the original MP table for critical comparisons.
"""
from mpkern import Precise,mplibrary
from rational import Rational
from base import ptr,f64,i32,root
import numpy as np
import ctypes as ct
from functools import lru_cache
import sys,os,subprocess
from time import perf_counter
@lru_cache(maxsize=1)
def transform_only():
    target=root/'core'/'contract.so'
    src=target.with_suffix('.cpp')
    if not target.exists() or target.stat().st_mtime<src.stat().st_mtime:
        temp=target.with_name(target.name+str(os.getpid()))
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-ffp-contract=off','-fPIC','-shared','-std=c++17',
                      str(src),'-o',str(temp)],check=True)
        temp.replace(target)
    code=ct.CDLL(str(target))
    code.transform_only.restype=None
    return code.transform_only
def coeffs(c,N,seq,h,bits):
    h=f64(h);nr=len(seq)
    b=np.empty((nr,len(h),N+1));d=np.empty_like(b)
    call=mplibrary(int(bits)).evaluate_mpfr
    call.restype=None
    for i,e in enumerate(f64(seq)):
        call(ct.c_double(c),N,ptr(e),len(h),ptr(h),ptr(b[i]),ptr(d[i]))
    return b,d
def transform(c,L,assign,ext,h,b,d):
    ext=f64(ext);h=f64(h);assign=i32(assign)
    n=len(h);nr=len(assign)
    assert b.shape[:2]==(nr,n) and b.shape==d.shape and b.dtype==d.dtype==np.float64
    F=np.empty((nr,n,L));df=np.empty_like(F)
    transform_only()(ct.c_double(c),L,b.shape[2]-1,nr,n,ptr(assign),ptr(ext),ptr(h),ptr(b),ptr(d),ptr(F),ptr(df))
    return F,df
class Raw(Rational):
    def factor(self,h):return np.ones_like(h)
@lru_cache(maxsize=24)
def rule(c,lo,hi,N,free,dist):
    return Raw(c,N,1,lo,hi,r=1.,p=1,free=free,dist=dist)
def interpolated(c,N,seq,h,bits=352,count=None,free=44,dist=1.28,direct=4,min_use=125,damping=0.):
    # All low entries and the vacuum are always exact. More than one
    # output direction at the same h only needs one evaluation.
    h,ix=np.unique(h,return_inverse=True)
    lo=max(1,int(direct))
    g=h[lo:]
    if len(g)>=min_use:
        basis=rule(c,min(g),max(g),count or N,free,dist)
        if len(basis.x)+lo>len(h):g=[]
    else:g=[]
    if not len(g):
        b,d=coeffs(c,N,seq,h,bits)
        nodes=len(h)
    else:
        z=np.r_[h[:lo],basis.x]
        nodes=len(z)
        v,w=coeffs(c,N,seq,z,bits)
        matrix=basis.matrix(g)
        if damping:matrix*=(g[:,None]/z[None,lo:])**damping
        b=np.concatenate([v[:,:lo],matrix@v[:,lo:]],axis=1)
        # Interpolate values of d directly for diagnostics. A double
        # pole is not in this basis. These slopes are not used in the cone.
        d=np.concatenate([w[:,:lo],matrix@w[:,lo:]],axis=1)
        b[:,:,0]=1.
    return f64(b[:,ix]),f64(d[:,ix]),nodes
class Rapid(Precise):
    def __init__(self,*args,config=None,**kw):
        super().__init__(*args,**kw)
        self.config=config or {}
    def __call__(self,ext,h):
        c,N,L=self.c,self.N,self.L
        ext=f64(ext)
        h=f64(h)
        b,d,self.nodes=interpolated(c,N,ext[self.assign],h,bits=self.bits,**self.config)
        return transform(c,L,self.assign,ext,h,b,d)
def compare(name='G0A0',K=18,N=76,n=740,hi=62.,mp=416):
    from highergap import examples
    from model import Model
    K,N,n,mp=int(K),int(N),int(n),int(mp)
    hi=float(hi)
    _,c,H=examples(name);ext=H[:2]
    m=Model(c,2,2,3,K,N,True,True)
    h=np.r_[0.,ext,np.exp(np.linspace(np.log(H[1]+.01),np.log(hi),n))]
    a=i32(m.recs)-1
    t0=perf_counter()
    x=Precise(c,N,m.L,a,bits=mp)
    F,dF=x(ext,h)
    print('reference %.2fs'%(perf_counter()-t0),F.shape,flush=True)
    t0=perf_counter()
    b,g=coeffs(c,N,ext[a],h,mp)
    G,gg=transform(c,m.L,a,ext,h,b,g)
    print('agreement %.2fs'%(perf_counter()-t0),np.max(abs((G-F)/np.hypot(F,1))),np.max(abs((gg-dF)/np.hypot(dF,1))))
    assert np.array_equal(F,G) and np.array_equal(gg,dF)
    for count,free,dist in [(N,1,None),(N,39,1.42),(32,64,1.35),(24,38,1.26),(17,48,1.24),(13,42,1.3)]:
        t0=perf_counter()
        B,D,num=interpolated(c,N,ext[a],h,bits=mp,count=count,free=free,dist=dist)
        T,P=transform(c,m.L,a,ext,h,B,D)
        rel=np.linalg.norm(T-F,axis=-1)/np.linalg.norm(F,axis=-1)
        arg=np.unravel_index(rel.argmax(),rel.shape)
        err=np.abs(T-F)/np.maximum(abs(F),1.)
        print('%s/%d %d %.2fs B%.2g F%.2g norm%.2g d%.2g'%(
          count,free,num,perf_counter()-t0,np.max(abs(B-b)/np.maximum(abs(b),1.e-110)),np.max(err),np.max(rel),
          np.max(np.linalg.norm(P-dF,axis=-1)/np.linalg.norm(dF,axis=-1))),m.recs[arg[0]],h[arg[1]],flush=True)
if __name__=='__main__':compare(*sys.argv[1:])

