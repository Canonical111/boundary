"""Width-two cylinder measurements on successive TNR networks."""
import argparse
from time import perf_counter as clk
import numpy as np
from model import W0, bonds
from loop import Tensor


def compare(T,twist=False):
    ev,od = T.spectrum2()
    vals=[ev[1:],od,-ev[::-1],-od[::-1]]
    if twist: vals += [T.spectrum2(True)[0]]
    vals = [np.log(ev[0]/np.maximum(a,1e-40))/np.pi for a in vals]
    return np.log(ev[0])/2,vals


def run(w,chi,n,twist=False,verbose=True,out=None,**args):
    T = Tensor.initial(w)
    data = []
    ell = []
    start = clk()
    for i in range(n+1):
        a,b = compare(T,twist)
        L=2**(1+i/2)
        c=np.nan
        if i>=2:
            # log partition per coarse area at the smaller cylinder (same tilt)
            c=32/np.pi*(ell[i-2]-(a+ellS[-1]+2*ellS[-2])/4)
        ell.append(a)
        if i==0: ellS=[]
        step = T.step
        if i<n:
            U,meta = T.advance(chi,**args)
        else:
            U,meta = T,dict(err=np.nan,local=np.nan,inner=0)
        ellS.append(meta['local'])
        if verbose:
            print(f"{i:2d} {L:7.2f} {len(T.g):2d}({meta['inner']:2d}) c={c:10.7f} {meta['err']:.1e} {meta.get('loss',0):.2e}",
                  b[0][:5].round(5),b[1][:5].round(5),f"{clk()-start:.3f}s",flush=True)
        data.append(dict(n=step,L=L,d=len(T.g),inner=meta['inner'],norm=meta['local'],f=a,c=c,
                         err=meta['err'],loss=meta.get('loss',np.nan),
                         gaps=np.stack([np.pad(v[:14],(0,max(0,14-len(v))),constant_values=np.nan) for v in b])))
        T=U
        if out is not None:
            np.savez(out,w=w,chi=chi,**{k:np.array([a[k] for a in data]) for k in data[0]})
    return data


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--chi',type=int,default=12)
    p.add_argument('--eps',type=float,default=0.)
    p.add_argument('--sweeps',type=int,default=0)
    p.add_argument('--n',type=int,default=12)
    p.add_argument('--fz',action="store_true")
    p.add_argument('--inside',action="store_true")
    p.add_argument('--file',default='runs/vac.npz')
    p.add_argument('--idx',type=int,default=-1)
    p.add_argument('--out')
    a=p.parse_args()
    w = W0 if a.fz else bonds(np.load(a.file)['p'][a.idx])
    run(w,a.chi,a.n,eps=a.eps,sweeps=a.sweeps,inside=a.inside,out=a.out,twist=a.fz)
