"""Test the two remaining microscopic directions using periodic responses.

Only the original six fixed-tail directions are adjusted. The two added
directions are passive, transported infinitesimal probes. For each width
one may take the quotient by the six measured relevant perturbations using
either overlaps or ordinary eigenvalue responses. Decay, constancy or growth
in that quotient are empirical tests, not constraints on the tuning.
"""
import argparse
import numpy as np
from model import FZ_PAIRS
from crossover import seed,follow
from series import opts
from projected import run


def quotient(a,i,mode='eigen',levels=10):
    R=a['R'][i]
    J=a['J'][i,:levels]
    D=a['D'][i]
    H=J if mode=='eigen' else R
    Z=np.linalg.lstsq(H[:,:6],H[:,6:],rcond=None)[0]
    return (J[:,6:]-J[:,:6]@Z)@np.linalg.inv(D[6:,6:])


def table(tag,mode='eigen'):
    a=dict(np.load('runs/'+tag+'.npz'))
    X=np.stack([quotient(a,i,mode) for i in range(len(a['n']))])
    print('tag',tag,'quotient',mode,'exponents on doubling',flush=True)
    for i in range(5,len(a['n']),2):
        s=np.linalg.svd(X[i],compute_uv=False)
        # Compare two half steps, with the same axis direction.
        v=np.linalg.lstsq(X[i-2],X[i],rcond=None)[0]
        ev=np.linalg.eigvals(v)
        exp=np.sort(-np.log2(np.abs(ev)))
        err=np.linalg.norm(X[i-2]@v-X[i])/np.linalg.norm(X[i])
        print(i+1,'sing',s.round(7),'omega',exp.round(4),'eig',ev.round(4),'rel',round(err,4),flush=True)
    return X


def pilot(j,tag,chi=26,n=28,steps=6,first=8,sweeps=20,eps=.000105,
          weight=.35,maxpass=8,warm=None,**kw):
    p=seed(j) if j else FZ_PAIRS
    if warm: p=np.load('runs/'+warm+'.npz')['P'][-1]
    opt=opts(chi,n=n,sweeps=sweeps,weight=weight,eps=eps,maxpass=maxpass,fastfilter=True)
    run(p,opt,tag,first=first,lin=dict(steps=steps,reg=1e-5,init=True),tails=True,cap=.008,**kw)
    for mode in ('eigen','vacuum'): table(tag,mode)


if __name__=='__main__':
    np.set_printoptions(precision=10,suppress=True,linewidth=150)
    ap=argparse.ArgumentParser()
    ap.add_argument('j',type=int)
    ap.add_argument('tag')
    ap.add_argument('--chi',type=int,default=26)
    ap.add_argument('--eps',type=float,default=.000105)
    ap.add_argument('--n',type=int,default=28)
    ap.add_argument('--steps',type=int,default=6)
    ap.add_argument('--warm')
    ap.add_argument('--first',type=int,default=8)
    ap.add_argument('--weight',type=float,default=.35)
    ap.add_argument('--sweeps',type=int,default=20)
    ap.add_argument('--maxpass',type=int,default=8)
    pilot(**vars(ap.parse_args()))
