"""Exact parity and pair-exchange packing for simultaneous tangent fields.

Compress during the ring product. Expand one variation at a time for the
next step. This avoids holding many arrays of size chi**4 in memory.
"""
import numpy as np
from blockfit import dot,views
from permutation import scatter
from exchange import Plan,lib


def inner(a,b): return sum(x.ravel()@y.ravel() for x,y in zip(a,b))


class Bundle:
    def __init__(self,R,ds):
        self.k,self.z,self.zt=R.k,R.z,R.zt
        self.out=Plan(R.z,R.z)
        self.val=[]
        self.dz=[]
        self.norms=[]
        pre=Plan(*R.plan.dst)
        V=pre.pack([v.T for v in R.V])
        A=self.out.pack(R.A)
        for d in ds:
            x=dot(R.split(d),R.X,True)
            for t in views(*R.plan.src,x): t+=t.T
            h=pre.pack(R.plan.apply(x))
            z=[b.T@v for b,v in zip(h,V)]
            for m in z: m+=m.T
            scale=inner(z,A)/(R.norm**2)
            for m,b in zip(z,A):
                m-=scale*b
                m/=R.norm
            self.val.append(z)
            self.dz.append(scale)
            self.norms.append(np.sqrt(inner(z,z)))
        self.dz=np.array(self.dz)

    def __len__(self): return len(self.val)

    def full(self,j):
        k=self.k
        D=np.zeros((k*k,k*k))
        v=self.out.unpack(self.val[j])
        for a,b,x in zip(self.z,self.zt,views(self.z,self.z,v)): scatter(D,x,a,b)
        return D.reshape(k,k,k,k)

    def __iter__(self):
        for j in range(len(self.val)): yield self.full(j)


def variations(R,ds):
    if lib is None: return tuple(zip(*(R.vary(d) for d in ds)))
    out=Bundle(R,ds)
    return out,out.dz


def check():
    from time import perf_counter as clk
    from fastring import Ring
    for tag,i in [('proj32',8),('gn40',21)]:
        a=np.load(f'runs/{tag}/s{i:02}.npz')
        g=np.load(f'runs/{tag}/s{i-1:02}.npz')['q']
        R=Ring(a['s'],g,a['q'])
        tic=clk()
        b,dz=variations(R,a['ds'])
        t1=clk()
        errors=[]
        for j,(d,y) in enumerate(zip(a['ds'],b)):
            x,w=R.vary(d)
            err=np.linalg.norm(x-y)/np.linalg.norm(x)
            errors.append(err)
            np.testing.assert_allclose(w,dz[j],atol=2.e-13)
            np.testing.assert_allclose(np.linalg.norm(x),b.norms[j],atol=2.e-13)
        print(tag,'err',max(errors),'construction',t1-tic,'ref incl check',clk()-t1,flush=True)
        assert max(errors)<2.e-12


if __name__=='__main__': check()
