"""Measure how the periodic gaps scale under six independent perturbations.
This experiment estimates scaling exponents and the tuning Jacobian from the
lattice alone. No target spectrum or twisted quantities enter.
"""
import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from tangent import chart,extrap,add,gaps
from model import bonds
from measure import run


def execute(p,D,opt,tag,base=True,twist=False):
    """D[:,i] is an increment in log weights. Save all levels separately."""
    params = [p]+[add(p,s*d) for d in D.T for s in [1,-1]]
    vals=[]
    name=Path('runs')/(tag+'.npz')
    print(tag,p,opt,'probes',D,flush=True)
    for i,x in enumerate(params):
        if not base and i==0: continue
        a = run(bonds(x),verbose=False,twist=twist,**opt)
        vals.append(dict(**{k:np.stack([b[k] for b in a]) for k in a[0]}))
        print(i, 'c end',a[-1]['c'],'end',np.r_[a[-1]['gaps'][0,:2],a[-1]['gaps'][1,:2]],flush=True)
        np.savez(name,p=p,D=D,opt_keys=list(opt),opt_vals=list(opt.values()),
                 **{k:np.stack([b[k] for b in vals]) for k in vals[0]})


def read(tag,k=4):
    src=np.load('runs/'+tag+'.npz')
    d=src['gaps']
    data = np.concatenate([d[:,:,0,:6],d[:,:,1,:k]],axis=-1)
    mat = ((data[1::2]-data[2::2])*.5).transpose(1,2,0)
    return src['p'],src['D'],src['L'][0],mat,data[0],src['c']


def scaling(A,B,full=False):
    """Estimate eigenfactors under a scaling step via a tall least squares system."""
    mat = np.linalg.lstsq(A,B,rcond=None)[0]
    ev,U = np.linalg.eig(mat)
    order = np.argsort(-np.real(ev))
    err=np.linalg.norm(A@mat-B)/np.linalg.norm(B)
    if full:
        return ev[order],err,U[:,order]
    return ev[order],err


def show(tag):
    p,D,L,M,data,c=read(tag)
    np.set_printoptions(precision=6,suppress=True,linewidth=150)
    print('sensitivities',M[-1])
    print('cond',np.linalg.cond(M[-1]))
    for n in range(5,len(L)):
        ev,err=scaling(M[n-2],M[n])
        print(n,L[n],'step',ev,'dimensions',2-np.log2(ev),'err',err)
    print('predicted dimensions from energies',data[-1])
    print('c mean over probe signs minus unperturbed',c[1::2,-1]*.5+c[2::2,-1]*.5-c[0,-1])
    return M


def start(p,n=12,amp=.012):
    R,M,y=chart(p)
    r=2**((n-4)/2)
    return np.linalg.inv(R)*(amp/r**y)


def pilot(args):
    p=extrap()
    opt=dict(chi=args.chi,n=args.n,eps=args.eps,initial=.5,weight=args.weight,
             sweeps=args.sweeps,inside=True,exact=3)
    D=start(p,args.n,args.amp)
    execute(p,D,opt,args.tag)
    show(args.tag)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--chi',type=int,default=28)
    ap.add_argument('--eps',type=float,default=.00012)
    ap.add_argument('--n',type=int,default=12)
    ap.add_argument('--sweeps',type=int,default=21)
    ap.add_argument('--amp',type=float,default=.012)
    ap.add_argument('--weight',type=float,default=.3)
    ap.add_argument('--tag',default='resp1')
    pilot(ap.parse_args())
