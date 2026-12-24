"""Kernel utilities. External labels index h including position 0 for vacuum.
Numerical calibration and search input is independent of reference data."""
import ctypes as ct
import numpy as np
from pathlib import Path
from functools import lru_cache
from blocks import table,Q16
from time import perf_counter
root=Path(__file__).resolve().parents[1]
lib=ct.CDLL(str(root/'core/numeric.so'))
for f in (lib.momentsdd,lib.moments,lib.evaluate):f.restype=None
def ptr(a):
    assert a.flags['C_CONTIGUOUS']
    return ct.c_void_p(a.ctypes.data)
def i32(x):return np.ascontiguousarray(x,dtype='i')
def f64(x):return np.ascontiguousarray(x,dtype='d')
def orbit(w):
    return {w[k:]+w[:k] for k in range(4)}|{(w[k:]+w[:k])[::-1] for k in range(4)}
def canon(w):
    i,j,k,l=w
    return min((i,j,k,l),(j,i,l,k),(k,l,i,j),(l,k,j,i))
@lru_cache(maxsize=24)
def fixed(c,N):
    d,l,mir,po,pr,L,st,C,ctilde,_=table(c,N,False)
    cuts=i32(np.r_[st,len(L)]); cuts[0]=1
    return (len(l),ct.c_double(d),po,i32(l),i32(mir),pr,cuts,L,C,ctilde)
class Kernel:
    def __init__(self,c,N,L,assign,dd=False):
        self.c=c;self.N=N;self.L=L;self.d=(c-1)/24;self.dd=dd
        self.assign=i32(assign).reshape(-1,4)
        if not dd:
            self.ref=fixed(c,N)
            self.args=[L,N,self.ref[0],len(assign)]
            self.pa=[self.ref[1],*[ptr(a) for a in self.ref[2:]],ptr(self.assign)]
    def __call__(self,ext,h):
        ext=f64(ext);h=f64(h)
        assert np.min(self.assign)>=0 and np.max(self.assign)<len(ext)
        F=np.empty((len(self.assign),len(h),self.L));df=np.empty_like(F)
        if self.dd:lib.momentsdd(ct.c_double(self.c),self.L,self.N,len(self.assign),len(h),ptr(self.assign),ptr(ext),ptr(h),ptr(F),ptr(df))
        else:lib.moments(*self.args,len(h),len(ext),*self.pa,ptr(ext),ptr(h),ptr(F),ptr(df))
        return F,df
def coef(c,N,e,h):
    e=f64(e);h=f64(h)
    assert e.size==4
    a=np.empty((len(h),N+1));b=np.empty_like(a)
    lib.evaluate(ct.c_double(c),N,ptr(e),len(h),ptr(h),ptr(a),ptr(b))
    return a,b
def selftest():
    from accurate import Accurate
    c=8/7
    h=np.array([0.,.04,.3,1.1,2.1,3.8,5.4,6.7,8.,9.1,12.,16.2,21.2,31.2,43.2])
    for e in [[2]*4,[4]*4,[6]*4,[5,6,6,5],[4,2,6,3]]:
        ext=h[e];K=24
        mp=Accurate(c,ext,72,320)
        v,dv=mp.jets(h,K-1,grad=True,scaled=False)
        z=np.maximum(1.,np.abs(v))
        print(ext,'vac',np.array2string(v[0,1::2],precision=3), 'ratio', np.array2string(v[:,1]/v[0,1],precision=2))
        for N,dd in [(14,False),(18,False),(24,False),(28,True),(40,True),(56,True),(72,True)]:
            k=Kernel(c,N,K,[e],dd)
            k(h,h)
            n=20 if dd else 60
            t=perf_counter()
            for _ in range(n):F,G=k(h,h)
            sec=1e6*(perf_counter()-t)/n
            maxes=np.maximum(1.,abs(v[0]))
            print('N',N,dd,'%4dus'%sec,'errs',["%.0e"%np.max((abs(v-F[0])/z)[:,:u]) for u in [6,12,16,24]],'vac',["%.2e"%np.max(abs((v[0]-F[0,0])/maxes)[:u]) for u in (6,12,24)],flush=True)
if __name__=='__main__':selftest()
