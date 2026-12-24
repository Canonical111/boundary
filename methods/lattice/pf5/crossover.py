"""Independent positive-tail trajectories from small-width periodic seeds."""
import argparse
import numpy as np
from series import opts
from projected import run
from model import FZ_PAIRS
from tangent import extrap


def seed(j):
    a=np.load('runs/branches7.npz')
    return a['p'][np.flatnonzero(a['j']==j)[0]] if j<12 else extrap()


def follow(j,tag,opt,steps=5,first=8,**kwargs):
    p=seed(j)
    return run(p,opt,tag,first=first,lin=dict(steps=steps,reg=1e-5,init=True),**kwargs)


if __name__=='__main__':
    np.set_printoptions(precision=10,suppress=True,linewidth=170)
    ap=argparse.ArgumentParser()
    ap.add_argument('stem')
    ap.add_argument('indices',nargs='+',type=int)
    ap.add_argument('--chi',type=int,default=28)
    ap.add_argument('--eps',type=float)
    ap.add_argument('--n',type=int,default=24)
    ap.add_argument('--weight',type=float,default=.35)
    ap.add_argument('--sweeps',type=int,default=21)
    ap.add_argument('--maxpass',type=int,default=8)
    ap.add_argument('--first',type=int,default=8)
    ap.add_argument('--steps',type=int,default=5)
    ap.add_argument('--cap',type=float,default=.008)
    a=ap.parse_args()
    opt=opts(a.chi,n=a.n,sweeps=a.sweeps,weight=a.weight,eps=a.eps,maxpass=a.maxpass,fastfilter=True)
    for j in a.indices:
        follow(j,a.stem+str(j),opt,steps=a.steps,first=a.first,cap=a.cap)
