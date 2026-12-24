"""Low-memory parity transposes for larger bond dimensions.

Optional. This module replaces gather indices with runs of identical parity.
Build with clang++ -O3 -std=c++17 -fPIC -dynamiclib permutation.cpp -o runs/permutation.dylib
or g++ -O3 -std=c++17 -fPIC -shared permutation.cpp -o runs/permutation.so
"""
from pathlib import Path
import ctypes as C
import sys
import numpy as np
from blockfit import indices,views,size,Swap as DenseSwap
from loop import blocks,paired


def native():
    suffix='.dylib' if sys.platform=='darwin' else '.so'
    path=(Path(__file__).parent/'runs'/('permutation'+suffix))
    if not path.exists(): return None
    lib=C.CDLL(str(path.resolve()))
    lib.swap_pairs.argtypes=[C.c_void_p]*5+[C.c_int]*3
    lib.swap_pairs.restype=None
    lib.put_matrix.argtypes=[C.c_void_p]*4+[C.c_int64]*2
    lib.put_matrix.restype=None
    return lib


lib=native()


def row_labels(x,y,encode):
    width=[len(z) for z in y]
    u=np.empty(sum(map(len,x)),np.int64)
    off=0
    for p,s in enumerate(x):
        val=off+width[p]*np.arange(len(s))
        u[s]=(2*val+p) if encode else val
        off+=len(s)*width[p]
    return u


def setup(a,b,c,d,src,dst):
    left=row_labels(*src,True)
    p=paired(c,d).reshape(len(c),len(d))
    m=np.stack([np.sum(p==v,axis=1) for v in [1,-1]],axis=1)
    right=np.stack([m.cumsum(0)-m,m],axis=-1).astype(np.int64)
    rows=row_labels(*dst,False)
    return left,right,rows


def run(x,args,na,nb,nc):
    assert x.dtype==np.float64 and x.flags.c_contiguous
    y=np.empty_like(x)
    lib.swap_pairs(y.ctypes.data,x.ctypes.data,*[a.ctypes.data for a in args],na,nb,nc)
    return y


class Swap:
    def __init__(self,a,b,c,d):
        self.src=(indices(a,b),indices(c,d))
        self.dst=(indices(a,c),indices(b,d))
        self.count=size(*self.src)
        self.na,self.nb,self.nc=len(a),len(b),len(c)
        self.forward=setup(a,b,c,d,self.src,self.dst)
        self.reverse=setup(a,c,b,d,self.dst,self.src)

    def apply(self,x):
        assert len(x)==self.count
        return views(*self.dst,run(x,self.forward,self.na,self.nb,self.nc))

    def undo(self,x):
        assert len(x)==self.count
        return views(*self.src,run(x,self.reverse,self.na,self.nc,self.nb))


def scatter(dst,z,row,col):
    if lib is None:
        dst[np.ix_(row,col)]=z
    else:
        z=np.ascontiguousarray(z,dtype=np.float64)
        r=np.ascontiguousarray(row*dst.shape[1],dtype=np.int64)
        c=np.ascontiguousarray(col,dtype=np.int64)
        assert dst.dtype==np.float64 and dst.flags.c_contiguous
        assert z.shape==(len(row),len(col)) and row.min(initial=0)>=0 and col.min(initial=0)>=0
        assert row.max(initial=0)<dst.shape[0] and col.max(initial=0)<dst.shape[1]
        lib.put_matrix(dst.ctypes.data,z.ctypes.data,r.ctypes.data,c.ctypes.data,len(row),len(col))


def install():
    if lib is None: return False
    import linearized, blockfit, filterblocks, row, cross
    blockfit.Swap=linearized.Swap=filterblocks.Swap=Swap
    # row and cross also compose custom permutations with their swaps.
    row.Swap=cross.Swap=DenseSwap
    return True


def test():
    from time import perf_counter as clk
    assert lib is not None
    rng=np.random.default_rng(42)
    for k in [3,6,9,23,32,48]:
        s=[rng.choice([-1,1],size=k-j) for j in [0,2,1,-1]]
        obj=Swap(*s)
        x=rng.standard_normal(obj.count)
        y=rng.standard_normal(obj.count)
        z=DenseSwap(*s)
        a,b=obj.apply(x),z.apply(x)
        for t,u in zip(a,b): np.testing.assert_array_equal(t,u)
        for t,u in zip(obj.undo(y),z.undo(y)): np.testing.assert_array_equal(t,u)
        for t,u in zip(obj.undo(np.concatenate([w.ravel() for w in a])),views(*z.src,x)):
            np.testing.assert_array_equal(t,u)
        t0=clk()
        for i in range(12): obj.apply(x)
        t1=clk()
        for i in range(12): z.apply(x)
        t2=clk()
        print('k',k,'new ms',round((t1-t0)*1000/12,3),'old',round((t2-t1)*1000/12,3),flush=True)


if __name__=='__main__':
    test()
