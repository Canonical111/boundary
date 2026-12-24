"""Exact exchange-symmetric block contractions for the loop Gram operator."""
from time import perf_counter as clk
import ctypes as C
import numpy as np
from permutation import lib
from blockfit import dot,views,size
from loop import blocks,paired,Tensor

if lib is not None and hasattr(lib,'exchange_pack'):
    lib.exchange_pack.argtypes=[C.c_void_p]*6+[C.c_int]*4
    lib.exchange_pack.restype=None
    lib.exchange_unpack.argtypes=[C.c_void_p]*7+[C.c_int]*4
    lib.exchange_unpack.restype=None
else:
    lib=None


def side(z):
    n=int(round(np.sqrt(sum(map(len,z)))))
    assert n*n==sum(map(len,z))
    data=[]
    for p in z:
        a,b=divmod(p,n)
        t=np.flatnonzero(a>b)
        i=np.r_[t,np.flatnonzero(a==b)]
        j=np.searchsorted(p,b[i]*n+a[i])
        assert len(t)+len(i)==len(p)
        assert np.all(p[j]==b[i]*n+a[i])
        data.append((i.astype(np.int64),j.astype(np.int64),len(t)))
    return data


class Plan:
    def __init__(self,x,y):
        self.x,self.y=x,y
        self.n=size(x,y)
        self.rx,self.ry=side(x),side(y)

    def pack(self,values):
        out=[]
        for z,(x,xp,a),(y,yp,b) in zip(values,self.rx,self.ry):
            z=np.ascontiguousarray(z,dtype=np.float64)
            assert z.shape==(a+len(x),b+len(y))
            plus,minus=np.empty((len(x),len(y))),np.empty((a,b))
            lib.exchange_pack(plus.ctypes.data,minus.ctypes.data,z.ctypes.data,x.ctypes.data,
                              y.ctypes.data,yp.ctypes.data,a,b,len(x),len(y))
            out.extend((plus,minus))
        return out

    def unpack(self,values):
        buf=np.empty(self.n)
        for i,(z,(x,xp,a),(y,yp,b)) in enumerate(zip(views(self.x,self.y,buf),self.rx,self.ry)):
            p,q=values[2*i:2*i+2]
            assert p.shape==(len(x),len(y)) and q.shape==(a,b)
            p=np.ascontiguousarray(p,dtype=np.float64)
            q=np.ascontiguousarray(q,dtype=np.float64)
            lib.exchange_unpack(z.ctypes.data,p.ctypes.data,q.ctypes.data,x.ctypes.data,xp.ctypes.data,
                                y.ctypes.data,yp.ctypes.data,a,b,len(x),len(y))
        return buf


def prod(a,b,tr=False):
    if tr: return [x@y.T for x,y in zip(a,b)]
    return [x@y for x,y in zip(a,b)]


class Kernel:
    """Replace only the matrix products in linearized.Kernel."""
    def __init__(self,fit,X,B,plan,whole=True):
        self.fit=fit
        self.whole=whole
        self.plan=plan
        self.x,self.y,self.n=plan.src[0],plan.src[1],fit.y.dst[1]
        self.s=Plan(*plan.src)
        self.p=Plan(self.x,self.n)
        self.b=self.p if X is B else Plan(self.y,self.n)
        self.xval=self.p.pack(X)
        self.bval=self.xval if X is B else self.b.pack(B)
        self.E=plan.apply(self.s.unpack(prod(self.xval,self.bval,True)))
        self.E2=[a@a for a in self.E]
        self.hval=self.s.pack(plan.undo(dot(self.E2,self.E)))

    def residual(self,other):
        p=prod(self.hval,self.bval)
        y=prod(other.hval,other.bval)
        for a,b in zip(p,y): a-=b
        return self.p.unpack(p)

    def apply(self,dB):
        d=self.b.pack(dB)
        K=prod(self.hval,d)
        if self.whole:
            dE=self.plan.apply(self.s.unpack(prod(self.xval,d,True)))
            T=[a@b for a,b in zip(self.E2,dE)]
            dE3=[m+m.T+(a@b)@a for m,a,b in zip(T,self.E,dE)]
            h=self.plan.undo(np.concatenate([m.ravel() for m in dE3]))
            dH=self.s.pack(h)
            for x,y,z in zip(K,dH,self.bval): x+=y@z
        return self.fit.y.undo(self.p.unpack(K))


def verify():
    from cross import coarse
    from environments import metric,outer
    from permutation import install
    from linearized import Linear
    install()
    rng=np.random.default_rng(42)
    for k in (3,7,18,29):
        g=rng.choice([-1,1],size=k)
        h=rng.choice([-1,1],size=k+2)
        ix=(blocks(paired(g)),blocks(paired(h)))
        z=Plan(*ix)
        A=rng.standard_normal((len(g),len(g),len(h),len(h)))
        B=(A+A.transpose(1,0,3,2)).reshape(len(g)**2,len(h)**2)
        a=[B[np.ix_(i,j)] for i,j in zip(*ix)]
        v=z.pack(a)
        y=z.unpack(v)
        np.testing.assert_allclose(y,np.concatenate([p.ravel() for p in a]),atol=2e-14)
        print(k,'ok',flush=True)
    for tag in ('gn28','gn40'):
        i=16
        T=coarse(tag,i)
        s,q=[np.load(f'runs/{tag}/s{i+1:02}.npz')[k] for k in ('s','q')]
        from fastring import infer
        h=infer(s,T.g,q)
        F=metric(T.A,T.g,.36)[0]
        A=outer(T.A,F)
        s=(s.transpose(0,2,1)@F).transpose(0,2,1)
        orig=Linear(A,s,T.g,h,q,reg=1e-5)
        opt=Linear(A,s,T.g,h,q,reg=1e-5,exchange=True)
        for m in (orig,opt):
            print(tag,m.objective(),flush=True)
        np.testing.assert_allclose(opt.objective(),orig.objective(),atol=2.e-14)
        np.testing.assert_allclose(opt.residual(),orig.residual(),atol=2.e-14)
        z=s*rng.standard_normal(s.shape)
        v=A*rng.standard_normal(A.shape)
        v+=v.transpose(3,2,1,0)
        np.testing.assert_allclose(opt.gram(z),orig.gram(z),atol=2.e-14)
        np.testing.assert_allclose(opt.gradient(v),orig.gradient(v),atol=2.e-14)
        for m in (opt,orig):
            tic=clk()
            for j in range(12): m.gram(z)
            print(tag,'gram',round((clk()-tic)/12,5),flush=True)


if __name__=='__main__': verify()
