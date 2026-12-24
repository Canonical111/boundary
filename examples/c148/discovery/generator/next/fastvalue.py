"""Only for constructing interpolation samples. Reuse the MPFR
descendant calculation after the exact sign change on pair reversal.
Keep the full value-and-derivative backend independent for auditing.
"""
from jetbank import *
import mpbuild,ctypes as ct
from base import ptr
@lru_cache(maxsize=6)
def library(bits):
    target=work/('values%d.so'%bits)
    sources=[work/'mpvalues.cpp']+[root/'core'/s for s in ('mpbits.cpp','higher.cpp','coeff.cpp')]
    if not target.exists() or target.stat().st_mtime<max(f.stat().st_mtime for f in sources):
        target=mpbuild.build(bits,values=True)
    lib=ct.CDLL(str(target))
    assert lib.qbs_precision()==bits
    lib.moments_values.restype=None
    return lib
def values(c,N,L,rec,bits,ext,h):
    rec=i32(rec);ext=f64(ext);h=f64(h)
    assert rec.shape[1:]==(4,) and rec.min()>=0 and rec.max()<len(ext)
    F=np.empty((len(rec),len(h),L),dtype=np.float64)
    library(bits).moments_values(ct.c_double(c),int(L),int(N),len(rec),len(h),ptr(rec),ptr(ext),ptr(h),ptr(F))
    assert np.isfinite(F).all()
    return F
def check(c=1.15,K=18,N=65,bits=448,e=4,full=0):
    m=Natural(c,e,e,e+1,K,N,True,True)
    rec=i32(m.recs)-1
    ext=np.array([1.7978016,2.925575,4.479161,6.810234,8.20397,9.032817])[:e]
    h=np.r_[0.,make_basis(c,N,K,59.).x]
    if not full:h=h[::9]
    library(bits)
    t0=perf_counter();F=values(c,N,m.L,rec,bits,ext,h)
    t1=perf_counter()
    A=Precise(c,N,m.L,rec,bits)(ext,h)[0]
    t2=perf_counter()
    err=np.max(abs(A-F)/np.maximum(1.e-50,abs(A).max(axis=-1,keepdims=True)))
    a=np.unravel_index(abs(A-F).argmax(),F.shape)
    print(c,K,N,bits,len(rec),len(h),'value and orig seconds',t1-t0,t2-t1,'ratio',(t2-t1)/(t1-t0),
          'max rel err',err,'largest abs',a,A[a],F[a],flush=True)
    assert err<1.e-14
if __name__=='__main__':check(*[t(s) for t,s in zip([float,int,int,int,int,int],sys.argv[1:])])
