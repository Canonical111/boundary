"""Trace one or more purely periodic trajectories for a prescribed seed."""
from pathlib import Path
import numpy as np
from measure import run
from model import bonds
from tangent import extrap

def opts(k,n=16,eps=None,weight=.4,sweeps=32,maxpass=6,reg=4.,**kw):
    if eps is None:
        eps=7e-5*(32/k)**2.4
    return dict(chi=k,n=n,eps=eps,initial=.5,weight=weight,sweeps=sweeps,inside=True,
                exact=3,reg=reg,maxpass=maxpass,fast=True,**kw)


def trace(tag,p,opt,verbose=True):
    print(tag,p,opt,flush=True)
    data = run(bonds(p),out='runs/'+tag+'.npz',verbose=verbose,**opt)
    return {k:np.stack([b[k] for b in data]) for k in data[0]}


if __name__=='__main__':
    p=extrap()
    for k in [32,40,48]:
        trace('seq'+str(k),p,opts(k))
