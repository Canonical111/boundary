"""Parity and twist on passive tilted cylinders, graph 2.

A unit of helical evolution is a two-site displacement (2,0), i.e. a
translation by 3/5 turn around (3,-1) and Euclidean time 2/sqrt(10).
Using all site representatives on the x axis places the seam on every
vertical input. A complete turn therefore equals the charge in a twisted
sector. For twist-odd states the phase is 3(2s)/10 with 2s odd, rather
than an integer multiple of 1/5. Spins at fixed charge are modulo 5.
"""
import argparse
from pathlib import Path
from time import perf_counter
import numpy as np
from scipy.linalg import eigvals,eigvalsh
from scipy.sparse.linalg import LinearOperator,eigs,eigsh
from scipy.optimize import linear_sum_assignment
if __name__=='__main__' and Path('g2run.py').exists():
    import g2run
from angles import charges
from loop import Tensor,basis,paired,blocks,pair_flat,flatten
from environments import metric,outer,inner
from blockfit import dot,views,size,Swap

def channels(T,k,kq,m=.32):
    n=len(T.g)
    M,inv=metric(T.A,T.g,m)
    A=inner(outer(T.A,M),M)
    def split(fn,rank):
        x,h,e=basis(fn(A),paired(T.g),rank or n*n)
        x=(inv@x.reshape(n,-1)).reshape(n,n,len(h))
        x=(x.transpose(0,2,1)@inv).transpose(0,2,1)
        return x.reshape(n*n,-1),h,e
    return split(pair_flat,k),split(flatten,kq)

def spin(w,half=False):
    turns=np.angle(w)/(2*np.pi)
    # Find nearest allowed 3 s / 5 phase. Inverse of 3 mod 10 is 7.
    p2=2*np.rint(5*turns-.5*half).astype(int)+int(half)
    s2=(7*p2+5)%10-5
    return s2/2.,turns-p2/10.

def solve(fn,dim,k,tol,symmetric=False):
    if dim<=max(128,3*k+6):
        M=np.stack([fn(x) for x in np.eye(dim)],axis=1)
        w=(eigvalsh if symmetric else eigvals)(M,check_finite=False)
    else:
        M=LinearOperator((dim,dim),dtype=float,matvec=fn)
        v=np.random.default_rng(42).standard_normal(dim)
        which='LA' if symmetric else ('LR' if k==1 else 'LM')
        w=(eigsh if symmetric else eigs)(M,k=k,ncv=max(20,2*k+3),v0=v,
               tol=tol,which=which,return_eigenvectors=False)
    return w[np.argsort(-w.real if symmetric else -abs(w))[:k]]

class Tilt:
    """Packed parity blocks for both tilted geometries. Shared P,Q cutoffs."""
    def __init__(self,T,P,Q,charge=1,twist=False):
        g=T.g
        n=len(g)
        self.calls=0
        self.twist=twist
        self.charge=charge
        self.swap=Swap(g,g,g,charge*g)
        u,w=self.swap.src
        assert all(np.array_equal(a,b) for a,b in zip(u,w[::charge]))
        self.diagspace=(blocks(P[1]),blocks(P[1])[::charge])
        self.space=[]
        self.expand=[]
        self.reduce=[]
        self.diagperm=self.swap.perm.astype(np.intp)
        # Permute both the middle two axes and the order on the open legs,
        # turning (west, south; north0, north1) into (west,north0;north1,south).
        rev=lambda r:(r%n)*n+r//n
        self.hperm=self.diagperm.copy()
        for z,r in zip(views(*self.swap.dst,self.hperm),w):
            z[:]=z[:,np.searchsorted(r,rev(r))]
        for j,(A,h,_) in enumerate((P,Q)):
            v=blocks(h)
            self.space.append((v,w))
            self.expand.append([A[np.ix_(r if j else rev(r),c)] for r,c in zip(u,v)])
            R=[A[np.ix_(rev(r) if j else r,c)].T.copy() for r,c in zip(u,v)]
            if twist:
                for mat,r in zip(R,u): mat*=g[r%n][None,:]
            self.reduce.append(R)

    def helix(self,x):
        self.calls+=1
        for i in (0,1):
            y=dot(self.expand[i],views(*self.space[i],x))
            x=dot(self.reduce[1-i],views(*self.swap.dst,y.take(self.hperm)))
        return x

    def diag(self,x):
        # Only the periodic even vacuum is needed in this orientation.
        assert not self.twist and self.charge==1
        self.calls+=1
        B=views(*self.diagspace,x)
        for i in (0,1):
            L=[a.T for a in self.reduce[i]]
            tmp=dot([a@b for a,b in zip(L,B)],L,T=True)
            z=views(*self.swap.dst,tmp.take(self.diagperm))
            B=[(a.T@b)@a for a,b in zip(self.expand[1-i],z)]
        return np.concatenate([a.ravel() for a in B])

    def spectrum(self,count,tol):
        return solve(self.helix,size(*self.space[0]),count,tol)

def read(T,count=30,k=96,kq=144,m=.32,tol=5.e-10):
    P,Q=channels(T,k,kq,m)
    out=dict(k=len(P[1]),kq=len(Q[1]),err=P[2],errq=Q[2],m=m)
    for charge,twist,key in [(1,False,'E'),(-1,False,'O'),(1,True,'T'),(-1,True,'U')]:
        if not count and key!='E': continue
        H=Tilt(T,P,Q,charge,twist)
        w=H.spectrum(count+int(key=='E'),min(tol,5.e-13) if not count else tol)
        out['calls'+key]=H.calls
        if key=='E':
            assert np.abs(np.angle(w[0]))<1.e-10
            base=w[0].real
            w=w[1:]
            H.calls=0
            v8=solve(H.diag,size(*H.diagspace),1,min(tol,5.e-13),True)[0]
            f2=np.log(T.spectrum2()[0][0])/2
            f8=np.log(v8)/4
            f10=np.log(base)/2
            out.update(f2=f2,f8=f8,f10=f10,calls8=H.calls,**charges(f2,f8,f10))
        out[key]=np.log(base/np.abs(w))*10/(4*np.pi)
        out['s'+key],out['phase'+key]=spin(w,half=(key=='U'))
    return out

def direct(W,G,charge,twist):
    # Independent microscopic construction on three six-valued spin memories.
    n=len(W)
    r,i,v=np.indices((n,)*3).reshape(3,-1)
    ix=(G[r]*n+G[i])*n+G[v]
    keep=np.flatnonzero((ix>np.arange(len(ix)))|((ix==np.arange(len(ix)))&(charge==1)))
    U=np.eye(len(ix))[:,keep]
    U+=charge*U[ix]
    U/=np.linalg.norm(U,axis=0)
    T=np.zeros((len(ix),)*2)
    for s in range(n):
        T[(i*n+v)*n+s,np.arange(len(ix))]=W[v,s]*W[r,G[s] if twist else s]
    return eigvals(U.T@T@U)**2

def initial():
    import json
    from model import bonds
    seed = Path(__file__).with_name('graph2_seed.json')
    W=bonds(np.array(json.loads(seed.read_text())['p']))
    G=np.array([0,2,1,4,3,5])
    W=(W+W[np.ix_(G,G)])/2
    roots,h,_=basis(W,np.ones(len(G)),len(G))
    h=np.sign(np.sum(roots*roots[G],axis=0)).astype(np.int8)
    np.testing.assert_allclose(roots[G],roots*h,atol=2.e-12)
    z=(roots[:,:,None]*roots[:,None,:]).reshape(len(G),-1)
    A=(z.T@z).reshape((len(G),)*4)
    F=np.linalg.norm(A)
    return Tensor(A/F,h,0,np.log(F)),W,G

def verify():
    T,W,G=initial()
    z=read(T,22,0,0,tol=5.e-13)
    for p,t,key in [(1,False,'E'),(-1,False,'O'),(1,True,'T'),(-1,True,'U')]:
        y=direct(W,G,p,t)/np.exp(2*(T.lognorm+z['f10']))
        w=np.exp(-4*np.pi*z[key]/10+2j*np.pi*(3*z['s'+key]/5+z['phase'+key]))
        if key=='E': w=np.r_[1.,w]
        d=abs(w[:,None]-y[None,:])
        a,b=linear_sum_assignment(d)
        print('UV',key,'max error',max(d[a,b]),flush=True)
        np.testing.assert_allclose(d[a,b],0.,atol=1.e-10)
        np.testing.assert_allclose(abs(w),np.sort(abs(y))[::-1][:len(w)],atol=1.e-10)
        s=np.arange(-2,3) if key!='U' else np.arange(-2.5,2.5)
        lab,res=spin(np.exp(2j*np.pi*(3*s/5)),key=='U')
        np.testing.assert_array_equal(lab,s)
        np.testing.assert_allclose(res,0.,atol=1.e-14)
    # After coarse graining, compare packed matvec to two explicit contractions.
    T=T.advance(8,inside=True)[0]
    P,Q=channels(T,0,0)
    n=len(T.g)
    for p in (1,-1):
        for t in (False,True):
            H=Tilt(T,P,Q,p,t)
            buf=np.random.default_rng(45).standard_normal(size(*H.space[0]))
            def expand(x):
                full=np.zeros((len(P[1]),n*n))
                for u,v,blk in zip(*H.space[0],views(*H.space[0],x)):
                    full[np.ix_(u,v)]=blk
                return (P[0]@full).reshape((n,)*4).transpose(1,2,3,0)
            y=expand(buf)
            for A in [T.A,T.A.transpose(1,2,3,0)]:
                if t: y=y*T.g[None,:,None,None]
                y=np.einsum('nesw,wnij->eijs',A,y,optimize=True)
            err=np.max(abs(expand(H.helix(buf))-y))
            print('two-sublattice',p,t,'max error',err)
            assert err<1.e-10
    from angles_test import direct as all_periodic
    np.testing.assert_allclose(np.array([z['f2'],z['f8'],z['f10']])+initial()[0].lognorm,
                               all_periodic(W)[0],atol=1.e-11,rtol=0)

def run(tag,points,k,kq,count,m,tol):
    import g2run
    for i in points:
        tic=perf_counter()
        T,_=g2run.projected.load(tag,i)
        z=read(T,count,k,kq,m,tol)
        z.update(n=i,L=2**(i/2)*np.sqrt(10),wall=perf_counter()-tic,source=tag)
        name='g2h%02d_%d_%d_%d.npz'%(i,k,kq,count)
        np.savez(Path('runs')/tag/name,**z)
        print(tag,name,'wall',round(z['wall'],2),'c',z['c'],'calls',
              [v for k0,v in z.items() if k0.startswith('calls')],flush=True)
        for key in ('E','O','T','U'):
            if key not in z: continue
            for s in ([0,1,2] if key!='U' else [.5,1.5,2.5]):
                a=abs(z['s'+key])==s
                b=a&(z['s'+key]>=0 if s!=2.5 else True)
                r=abs(z['phase'+key][b]).max(initial=0.)
                print(key,'|s|',s,'err',round(r,6),z[key][b].round(6),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('tag')
    ap.add_argument('points',nargs='*',type=int)
    ap.add_argument('--k',type=int,default=96)
    ap.add_argument('--kq',type=int,default=144)
    ap.add_argument('--count',type=int,default=30)
    ap.add_argument('--m',type=float,default=.32)
    ap.add_argument('--tol',type=float,default=5e-10)
    args=ap.parse_args()
    if args.tag=='verify': verify()
    else: run(**vars(args))
