"""Build and call the project's general real-weight block and least-squares kernels.
No model data, files or tables are required. The native cache is content addressed.
"""
from pathlib import Path
import ctypes as ct
from functools import lru_cache
import hashlib, os, subprocess, sys
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
if sys.platform=='darwin':
    try:
        _ac=ct.CDLL('/System/Library/Frameworks/Accelerate.framework/Accelerate')
        _ac.BLASSetThreading(1)
    except (OSError,AttributeError):
        pass
HERE=Path(__file__).resolve().parent
SRC=HERE/'src'
CACHE=HERE/'.build'
def integers(z):return np.ascontiguousarray(z,dtype=np.int32)
def doubles(z):return np.ascontiguousarray(z,dtype=np.float64)
def ptr(a):return ct.c_void_p(a.ctypes.data)
def ptrs(arr):return (ct.c_void_p*len(arr))(*(v.ctypes.data for v in arr))

@lru_cache(None)
def kernel(kind):
    """kind is 'lm', 'dd', or MPFR precision in bits."""
    name={'lm':'native_fit','dd':'quickblock'}.get(kind,'rapid')
    cmd=[os.getenv('CXX','clang++' if sys.platform=='darwin' else 'c++'),'-O3','-std=c++17',
         '-shared','-fPIC','-ffp-contract='+('fast' if kind=='lm' else 'off'),str(SRC/(name+'.cpp'))]
    if kind=='lm':
        cmd+=['-Wno-deprecated-declarations','-framework','Accelerate'] if sys.platform=='darwin' else ['-llapack','-lblas']
    if name=='rapid':
        import gmpy2
        inc=Path(gmpy2.__file__).resolve().parent
        cmd+=['-DQBS_BITS='+str(int(kind)),'-I'+str(inc)]
        lib=next((x for d in (inc.parent/'gmpy2.libs',inc/'.dylibs') for x in d.glob('libmpfr*') if x.is_file()),None)
        if lib:cmd+=[str(lib),'-Wl,-rpath,'+str(lib.parent)]
        else:cmd+=['-lmpfr','-lgmp']
    sig=hashlib.sha256(str(cmd).encode()+b''.join(p.read_bytes() for p in sorted(SRC.glob('*.cpp')))).hexdigest()[:16]
    CACHE.mkdir(exist_ok=True)
    libpath=CACHE/f'{name}_{sig}.so'
    if not libpath.exists():
        temp=libpath.with_suffix(f'.{os.getpid()}.so')
        subprocess.run(cmd+['-o',str(temp)],check=True)
        temp.replace(libpath)
    lib=ct.CDLL(str(libpath))
    if name=='rapid':
        if lib.qbs_precision()!=kind:raise RuntimeError('wrong block precision')
        for f in (lib.rapid,lib.moments_mpfr,lib.evaluate_mpfr,lib.compute_bulk):f.restype=None
    if kind=='dd':lib.blocks.restype=None
    if kind=='lm':lib.discrete87.restype=ct.c_int
    return lib

def moments(c,L,N,rec,ext,h,bits=0,independent=False):
    """Reduced chiral block jets, including (16 exp(-pi))**h."""
    rec=integers(rec);ext=doubles(ext);h=doubles(h)
    assert rec.shape[1]==4 and 0<=rec.min() and rec.max()<len(ext)
    assert 1<c<25 and L>=1 and N>=1
    F=np.empty((len(rec),len(h),L))
    args=[len(rec),len(h),ptr(rec),ptr(ext),ptr(h),ptr(F)]
    if not bits:kernel('dd').blocks(ct.c_double(c),int(N),int(L),*args)
    elif independent:
        G=np.empty_like(F)
        kernel(bits).moments_mpfr(ct.c_double(c),int(L),int(N),*args,ptr(G))
    else:kernel(bits).rapid(ct.c_double(c),int(L),int(N),*args,None)
    if not np.isfinite(F).all():raise ArithmeticError('nonfinite block')
    return F

def coefficients(c,ext,h,N,bits,independent=True):
    ext=doubles(ext);h=doubles(h)
    assert len(ext)==4 and N>=1
    F=np.empty((len(h),N+1))
    args=[ct.c_double(c),int(N),ptr(ext),len(h),ptr(h),ptr(F),None]
    if independent:kernel(bits).evaluate_mpfr(*args)
    else:kernel(bits).compute_bulk(*args,None)
    if not np.isfinite(F).all():raise ArithmeticError('nonfinite coefficient')
    return F

def build():
    for k in ('lm','dd',448,768,1024):kernel(k)
if __name__=='__main__':build()
