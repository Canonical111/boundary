"""Independent cylinder with period (3,-1) in units of a TNR tensor.

Sites are labelled t=x+3y. Their earlier neighbours are t-1 and t-3.
A two-vertex step advances Euclidean time by 2/sqrt(10) and translates
along the circumference by 6/10 of a turn. In the invariant twisted
space and the ordinary sectors the phase therefore resolves spin mod 5.

Output pairs (east,south) are factorized. Without a cutoff in those pairs
this is an exact transfer on the coarse-grained tensor. A twist is placed
on all vertical bonds by lifting the site representatives to the x axis.
The two channels always use the same factors for every symmetry sector.
"""
from pathlib import Path
from time import perf_counter as clk
import argparse
import numpy as np
from scipy.sparse.linalg import LinearOperator,eigs
from scipy.linalg import eigvals
from loop import Tensor,basis,blocks,paired,pair_flat,flatten
from blockfit import dot,views,size
from permutation import Swap,DenseSwap,lib
from accelerated import prepare
from cross import coarse


def reverse(i,n): return (i%n)*n+i//n


class Helix:
    def __init__(self,T,P,Q,charge=1,twist=False):
        assert charge==1 or not twist
        self.n=n=len(T.g)
        g=T.g
        self.charge=charge
        self.twist=twist
        self.perm=(Swap if lib else DenseSwap)(g,g,g,charge*g)
        u,w=self.perm.src
        assert all(np.array_equal(a,b) for a,b in zip(u,w[::charge]))
        self.f=[np.searchsorted(b,reverse(b,n)) for b in w]
        self.pair=w
        self.spaces=[]
        self.expand=[]
        self.reduce=[]
        for (z,q,e),isP in [(P,True),(Q,False)]:
            # Positive split T[e,s;n,w]=C[e,s]C[n,w]^t.
            # On the B sublattice C[e,s] = S_P[s,e].
            idx=blocks(q)
            self.spaces.append((idx,w))
            A=z.reshape(n*n,-1)
            self.expand.append([A[np.ix_(reverse(r,n) if isP else r,c)] for r,c in zip(u,idx)])
            self.reduce.append([A[np.ix_(r if isP else reverse(r,n),c)].T.copy() for r,c in zip(u,idx)])
            if twist:
                for m,r in zip(self.reduce[-1],u): m*=g[r%n][None,:]
        self.dim=size(*self.spaces[0])
        self.calls=0

    def turn(self,x,i):
        # x[alpha,n0 n1] -> y[w n2,n0 n1] -> y[w n0,n2 n1] -> z[beta,n1 n2].
        leaves=views(*self.spaces[i],x)
        tmp=dot(self.expand[i],leaves)
        y=self.perm.apply(tmp)
        z=dot(self.reduce[1-i],y)
        for u,f in zip(views(*self.spaces[1-i],z),self.f):
            u[:]=u[:,f]
        return z

    def mv(self,x):
        self.calls+=1
        return self.turn(self.turn(x,0),1)

    def spectrum(self,count=22,tol=5.e-10,ncv=None,return_vectors=False,which='LM'):
        if self.dim<=max(3*count+4,128):
            A=np.stack([self.mv(v) for v in np.eye(self.dim)],axis=1)
            if return_vectors: w,v=np.linalg.eig(A)
            else: w=eigvals(A,check_finite=False)
        else:
            M=LinearOperator((self.dim,)*2,dtype=float,matvec=self.mv)
            v0=np.random.default_rng(42).standard_normal(self.dim)
            out=eigs(M,k=count,ncv=ncv or max(2*count+3,28),tol=tol,
                     which=which,v0=v0,return_eigenvectors=return_vectors)
            if return_vectors: w,v=out
            else: w=out
        order=np.argsort(-np.abs(w) if which=='LM' else -w.real)[:count]
        if return_vectors: return w[order],v[:,order]
        return w[order]


def full(T,charge=1,twist=False):
    """Direct dense reference for small T."""
    A=T.A
    B=A.transpose(1,2,3,0)
    n=len(T.g)
    parity=paired(paired(T.g))
    ix=np.flatnonzero(parity==charge)
    def step(v,Z):
        if twist: v=v*T.g[None,:,None,None]
        return np.einsum('nesw,wnij->eijs',Z,v,optimize=True)
    M=np.zeros((len(ix),len(ix)))
    for j,k in enumerate(ix):
        x=np.zeros(n**4)
        x[k]=1
        M[:,j]=step(step(x.reshape((n,)*4),A),B).ravel()[ix]
    return eigvals(M)


def direct(W,charge=1,twist=False):
    """Helical spin transfer in the original five-site local basis."""
    from model import G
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
    y=eigvals(U.T@T@U)**2
    return y[np.argsort(-np.abs(y))]


def channels(T,k=146,kq=230,m=.32):
    return prepare(T,k or None,kq or len(T.g)**2,m)


def spin(w):
    # 6/10=3/5 and the inverse of 3 modulo 5 is 2.
    phase=np.angle(w)/(2*np.pi)
    s=np.rint(5*phase).astype(int)
    label=(2*s+2)%5-2
    error=phase-s/5
    return label,error


def read(T,count=22,k=146,kq=230,m=.32,twist=False,tol=5.e-10,neutral_only=False):
    P,Q=channels(T,k,kq,m)
    out=dict(k=len(P[1]),kq=len(Q[1]),err=P[2],errq=Q[2])
    for p,t,key in [(1,False,'E'),(-1,False,'O'),(1,True,'T')]:
        if (t and not twist) or (neutral_only and key!='E'): continue
        H=Helix(T,P,Q,p,t)
        w=H.spectrum(count+int(key=='E'),tol=tol)
        if key=='E':
            assert np.abs(np.angle(w[0]))<1.e-10
            base=w[0].real
            w=w[1:]
        s,err=spin(w)
        out[key]=np.log(base/np.abs(w))*10/(4*np.pi)
        out['s'+key]=s
        out['phase'+key]=err
        out['calls'+key]=H.calls
    return dict(out,f=.5*np.log(base))


def verify():
    from model import W0,bonds
    from tangent import extrap
    from scipy.optimize import linear_sum_assignment
    for W,tw in [(W0,True),(bonds(extrap()),False)]:
        T=Tensor.initial(W)
        P,Q=channels(T,k=0,kq=0)
        for charge,t in [(1,False),(-1,False)]+([(1,True)] if tw else []):
            H=Helix(T,P,Q,charge,t)
            w=H.spectrum(21)
            for y in [full(T,charge,t),direct(W,charge,t)/np.exp(2*T.lognorm)]:
                d=abs(w[:,None]-y[None,:])
                a,b=linear_sum_assignment(d)
                assert len(a)==len(w)
                print('pass',tw,charge,t,max(d[a,b]),flush=True)
                np.testing.assert_allclose(w[a],y[b],atol=5.e-13)


def describe(a):
    for k in ('E','O','T'):
        if k not in a: continue
        for ell in [0,1,2]:
            sel=abs(a['s'+k])==ell
            err=abs(a['phase'+k][sel]).max(initial=0.)
            print(k,'spin',ell,'phase err',round(err,7),a[k][sel].round(6),flush=True)


def run(tag,points,k=146,kq=230,count=22,m=.32,twist=False,stem=None,neutral_only=False,tol=5.e-10):
    from ordinary import get
    from model import FZ_PAIRS
    a=get(tag)
    if twist and not np.array_equal(a['p'],FZ_PAIRS):
        from manifest import validate
        validate(tag,points)
    file=Path('runs')/((stem or (('blindH_' if twist else 'H_')+tag))+'.npz')
    t0=clk()
    rows=[]
    for i in points:
        T=coarse(tag,i)
        z=read(T,count,k,kq,m,twist,tol,neutral_only)
        c=40/np.pi*(a['f'][i-1]-z['f'])
        row=dict(z,i=i,L=2**(i/2)*np.sqrt(10),c2=c,wall=clk()-t0)
        print(tag,i,'at',row['L'],'c2',c,'wall',round(row['wall'],2),'calls',
              [v for k0,v in z.items() if k0.startswith('calls')],flush=True)
        describe(row)
        rows.append(row)
        np.savez(file,source=tag,**{k:np.stack([b[k] for b in rows]) for k in row})
    return rows


if __name__=='__main__':
    np.set_printoptions(precision=7,suppress=True,linewidth=150)
    ap=argparse.ArgumentParser()
    ap.add_argument('tag')
    ap.add_argument('points',nargs='*',type=int)
    ap.add_argument('--k',type=int,default=146)
    ap.add_argument('--kq',type=int,default=230)
    ap.add_argument('--count',type=int,default=22)
    ap.add_argument('--stem')
    ap.add_argument('--m',type=float,default=.32)
    ap.add_argument('--tol',type=float,default=5e-10)
    ap.add_argument('--neutral-only',action='store_true')
    a=ap.parse_args()
    if a.tag=='verify': verify()
    else: run(**vars(a))
