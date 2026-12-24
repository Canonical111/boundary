"""Evaluation code for a held-out test at fixed tensors.

Periodic g eigenvalues are resolved before any comparison. The twisted
translation crosses a single seam, so its square is g. In the g=+ block
the signed one-row matrix is real symmetric. In g=- it is antisymmetric.
The sign in the g=- trace of two rows compensates its extra translation.
"""
from pathlib import Path
from time import perf_counter as clk
import argparse
import numpy as np
from model import W0,FZ_PAIRS
from loop import Tensor
from row import Cylinder,solve
from ordinary import get
from cross import coarse


def moments(B,perm):
    """Traces of powers 2,3,4, and the same with a reflection."""
    H=B@B
    z=[np.trace(H),np.vdot(H,B),np.vdot(H,H)]
    f=[np.sum(H[perm,np.arange(len(perm))]),np.vdot(H[perm],B),np.vdot(H[perm],H)]
    return np.array(z),np.array(f)


def swap_index(idx,n):
    return np.searchsorted(idx,(idx%n)*n+idx//n)


def transfers(T):
    r=Cylinder(T.g)
    B=r.convert(T.A)
    e,o=r.xfer(B,False)
    t,a=r.xfer(B,True,project=False)
    for x,s in [(e,1),(o,1),(t,1),(a,-1)]:
        rel=np.linalg.norm(x-s*x.T)/np.linalg.norm(x)
        if rel>5e-12: raise ValueError(f'wrong transpose symmetry {rel}')
    # Under a quarter-turn the insertion along time becomes a space twist.
    a2=np.vdot(a,a)
    mod=np.vdot(e,e)-np.vdot(o,o)-np.vdot(t,t)-a2
    if abs(mod)>1.e-10*np.vdot(e,e): raise ValueError(f'failed modular check {mod}')
    return r,B,(e,o,t),a2,mod


def read(T,count=10,dAs=(),spins=6,full=True):
    r,B,X,a2,mod=transfers(T)
    data={}
    Z,F=[],[]
    for name,i,x in zip(('E','O','T'),(0,1,0),X):
        w,V=solve(x,count+int(name=='E'))
        if name=='E':
            base=w[0]
            w,V=w[1:],V[:,1:]
        idx=r.indices[i]
        p=swap_index(idx,r.n)
        data[name]=np.log(base/np.maximum(w,1e-40))/np.pi
        data['f'+name]=np.einsum('ij,ij->j',V,V[p])
        if spins:
            y,W=solve(x,spins,negative=True)
            data['s'+name]=np.log(base/np.maximum(y,1e-40))/np.pi
            data['r'+name]=np.einsum('ij,ij->j',W,W[p])
        if name=='T' and dAs:
            if len(w)<5 or np.any(w[:5]<=0): raise ValueError('not enough positive levels')
            vt=V[:,:5]/np.sqrt(w[:5])
        if full:
            z,f=moments(x/base,p)
            Z.append(z)
            F.append(f)
    if full:
        Z,F=np.stack(Z),np.stack(F)
        data.update(Z=Z,klein=F,torus=(Z[2]-Z[1])/(Z[0]+Z[1]),
                    reflection=(F[2]-F[1])/(F[0]+F[1]),m=np.array([2,3,4]))
    data.update(f=.5*np.log(base),a2=a2/base**2,mod=mod/base**2)
    ops=[]
    for dA in dAs:
        y=r.xfer(B,True,dA)[0]
        ops.append(vt.T@y@vt)
    if ops: data.update(twistlog=np.stack(ops,axis=2))
    return data


def input_at(tag,i,with_ops):
    F=Path('runs')/tag/f's{i:02}.npz'
    with np.load(F) as z:
        if not with_ops or 'ds' not in z: return coarse(tag,i),()
        s,q,ds=z['s'],z['q'],z['ds'][:6]
    if i>=5:
        from fastring import Ring
        prev=np.load(Path('runs')/tag/f's{i-1:02}.npz')['q']
        R=Ring(s,prev,q)
        return R.tensor(i),(R.vary(d)[0] for d in ds)
    from projected import apply_ring
    return apply_ring(s,ds,q,i)[:2]


def execute(tag,points=None,stem=None,count=10,spins=6,with_ops=True,full=True,root='results'):
    a=get(tag)
    if points is None: points=np.arange(4,int(a['n'][-1])+1)
    if not np.array_equal(a['p'],FZ_PAIRS):
        from manifest import validate
        validate(tag,points)
    name=stem or 'orb_'+tag
    out=[]
    tic=clk()
    for i in points:
        j=int(np.flatnonzero(a['n']==i)[0])
        T,dAs=input_at(tag,i,with_ops)
        row=read(T,count,dAs,spins,full)
        g=np.r_[row['E'][:6],row['O'][:5]]
        np.testing.assert_allclose(row['f'],a['f'][j],atol=5.e-13,rtol=0.)
        np.testing.assert_allclose(g,a['G'][j],atol=2.e-10,rtol=0.)
        if 'twistlog' in row:
            O=-row.pop('twistlog')/np.pi
            O[np.diag_indices(5)]+=2*a['df'][j,:6]/np.pi
            row.update(O2=O,JT=np.einsum('iik->ik',O))
        row.update(n=i,L=a['L'][j],wall=clk()-tic)
        out.append(row)
        np.savez(Path(root)/(name+'.npz'),source=tag,**{k:np.stack([v[k] for v in out]) for k in row})
        print(tag,i,'wall',round(row['wall'],2),'O',row['O'][:5].round(6),'T',row['T'][:5].round(6),
              'torus ppm',np.round(np.asarray(row.get('torus',()))*1.e6,1),flush=True)
    return out


def verify():
    from strip import spectrum
    from diagonal import dspec
    from impurity import readout
    from model import direct
    from impurity import source
    T=Tensor.initial(W0)
    for i in range(4):
        r=read(T,count=6,spins=3)
        print('UV',i,r['mod'],r['T'][:3],r['O'][:3],'torus',r['torus'],flush=True)
        s=dspec if i%2 else spectrum
        v=s(W0,2**(1+i//2),even=2,odd=2,twisted=2)
        np.testing.assert_allclose(v[1:],np.r_[r['E'][:2],r['O'][:2],r['T'][:2]],atol=5.e-11)
        if i==0:
            ds=[source(direct(W0),d)[0] for d in np.eye(6)]
            a=readout(T,ds,twist=True,fast=True)
            z=read(T,count=5,dAs=ds,spins=2)
            v=(2*a['df']-np.einsum('iik->ik',z['twistlog']))/np.pi
            np.testing.assert_allclose(v,a['J'][11:],atol=1.e-12)
        if i<3: T=T.advance(25,inside=True)[0]


if __name__=='__main__':
    np.set_printoptions(precision=7,suppress=True,linewidth=150)
    ap=argparse.ArgumentParser()
    ap.add_argument('tag')
    ap.add_argument('points',nargs='*',type=int)
    ap.add_argument('--stem')
    ap.add_argument('--count',type=int,default=10)
    ap.add_argument('--spins',type=int,default=6)
    ap.add_argument('--no-ops',action='store_true')
    a=ap.parse_args()
    if a.tag=='verify': verify()
    else: execute(a.tag,a.points or None,a.stem,a.count,a.spins,not a.no_ops)
