"""Multiprecision kernel wrapper and validation on wide-disparity orbits."""
from strong import *
from pathlib import Path
import mpbuild
@lru_cache(maxsize=6)
def mplibrary(bits=352):
    p=root/'core'/f'mp{bits}.so'
    if not p.exists():mpbuild.build(bits)
    lib=ct.CDLL(str(p))
    assert lib.qbs_precision()==bits
    lib.moments_mpfr.restype=None
    return lib
class Precise(Selective):
    def __init__(self,c,N,L,assign,bits=352):
        super().__init__(c,N,L,assign,rule=0.)
        self.bits=bits
        self.lib=mplibrary(bits)
    def subset(self,ids):
        return Precise(self.c,self.N,self.L,self.assign[ids],self.bits)
    def __call__(self,ext,h):
        ext,h=f64(ext),f64(h)
        # Factored spectral measures have several columns at one and
        # the same weight. Share the kernel without rounding labels.
        if len(h)>16:
            vals,inv=np.unique(h,return_inverse=True)
            if len(vals)<len(h):
                a,b=self(ext,vals)
                return f64(a[:,inv]),f64(b[:,inv])
        F=np.empty((len(self.assign),len(h),self.L));g=np.empty_like(F)
        self.lib.moments_mpfr(ct.c_double(self.c),self.L,self.N,len(self.assign),len(h),ptr(self.assign),
                   ptr(ext),ptr(h),ptr(F),ptr(g))
        return F,g
def compare(i=0,allwords=0,bits=352):
    i,allwords,bits=map(int,[i,allwords,bits])
    p=np.load(root/'diagnostic'/'mpcheck'/f'test{i}_{allwords}.npz')
    q=json.loads(str(p['q']));cfg=json.loads(str(p['options']))
    m,x=Natural.load(q,only=cfg['words'])
    h=np.r_[0.,x[:m.n]]
    r=p['d'][:,:,-1]
    sc=p['sc'][:,:,-1]
    m.scale=lambda h:sc
    t0=perf_counter()
    for N in cfg['levels'][1:]:
        m.ker=Precise(m.c,N,m.L,i32(m.recs)-1,bits)
        u=perf_counter()
        F,G=m.ker(x[:m.e],h)
        er=m.sums(*m.amps(m.array(x)),F)/sc-r
        absolute=np.amax(abs(er))
        idw=np.unravel_index(abs(er).argmax(),er.shape)
        fac=p['F'][:,:,:,cfg['levels'].index(N)]
        print('%.2fs +%.3fs'%(perf_counter()-t0,perf_counter()-u),bits,N,m.words[idw[0]],'max %.3g at %d through 20 %.3g relative table %.3g'%(absolute,idw[1],abs(er[:,:20]).max(),np.max(abs((F-fac)/np.hypot(1.,fac)))),flush=True)
if __name__=='__main__':compare(*sys.argv[1:])
