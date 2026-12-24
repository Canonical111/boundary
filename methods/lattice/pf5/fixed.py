"""Fresh fixed-coupling runs. Save ring factors to evaluate other sectors later."""
from pathlib import Path
from time import perf_counter as clk
import argparse
import numpy as np
from loop import Tensor
from model import bonds,FZ_PAIRS
from row import Cylinder


def settings(a):
    def decode(k,v):
        if k=='method': return str(v)
        if str(v) in ('True','False'): return str(v)=='True'
        return float(v)
    opt={str(k):decode(k,v) for k,v in zip(a['opt_keys'],a['opt_vals'])}
    for k in ('chi','n','sweeps','maxpass','exact','cg','mem'):
        if k in opt: opt[k]=int(opt[k])
    for k in ('fast','inside','fastfilter','packed','exchange'):
        if k in opt: opt[k]=bool(opt[k])
    return opt


def run(p,opt,tag,save=True,verbose=True):
    assert opt['inside']
    if save:
        root=Path('runs')/tag
        root.mkdir(exist_ok=True,parents=True)
    t0=clk()
    rows=[]
    T=Tensor.initial(bonds(p))
    print(tag,p,opt,flush=True)
    for i in range(1,opt['n']+1):
        U,meta=T.advance(record=True,**{k:v for k,v in opt.items() if k!='n'})
        if save and i>=3:
            np.savez(root/f's{i:02}.npz',s=meta['s'],q=U.g)
        e,o=Cylinder(U.g).spectrum(U.A,even=6,odd=5)
        f=.5*np.log(e[0][0])
        G=np.log(e[0][0]/np.r_[e[0][1:],o[0]])/np.pi
        c=np.nan
        if i>=3:
            c=32/np.pi*(rows[-2]['f']-(f+meta['local']+2*rows[-1]['z'])/4)
        r=dict(n=i,L=2**(1+i/2),c=c,f=f,z=meta['local'],G=G,loss=meta.get('loss',0.),wall=clk()-t0)
        rows.append(r)
        if verbose:
            print(f"{i:2d} {r['wall']:6.1f}s c={c:10.7f} {r['loss']:.2g}",
                  G[:6].round(6),G[6:].round(6),flush=True)
        data={k:np.stack([b[k] for b in rows]) for k in rows[0]}
        np.savez('runs/'+tag+'.npz',p=p,opt_keys=list(opt),opt_vals=list(opt.values()),**data)
        T=U
    return data


def retrace(reference,tag,n=16,refn=-1,fz=False,**updates):
    a=np.load('runs/'+reference+'.npz')
    p=FZ_PAIRS if fz else a['P'][refn-1 if refn>0 else refn]
    opt=settings(a)
    return run(p,dict(opt,n=n,**updates),tag)


if __name__=='__main__':
    np.set_printoptions(precision=12,suppress=True,linewidth=150)
    ap=argparse.ArgumentParser()
    ap.add_argument('ref')
    ap.add_argument('tag')
    ap.add_argument('--n',type=int,default=16)
    ap.add_argument('--refn',type=int,default=-1)
    ap.add_argument('--fz',action='store_true')
    a=ap.parse_args()
    retrace(a.ref,a.tag,n=a.n,refn=a.refn,fz=a.fz)
