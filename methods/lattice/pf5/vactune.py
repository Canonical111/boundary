"""Stationarity of the periodic vacuum differences.

Prototype quasi-Newton preconditioner from second order cylinder perturbation
theory. Estimates all dimensions, normalizations and scaling axes afresh from
the measured ordinary transfer at each step. No odd or twisted gap enters.
"""
from pathlib import Path
import numpy as np
from scipy.special import gamma
from tangent import extrap,add
from impurity import run
from series import opts


def pair_amplitude(x):
    """Coefficient of a squared primary perturbation in c(R/2,R).

    The dimensionless Hamiltonian is H R/(2 pi), and the primary is
    unit-normalized between the vacuum and its own cylinder state.
    """
    t=x-1
    # (2^(2x-2)-1) Gamma(1-x) with a removable singularity at 1.
    v=-np.expm1(np.log(4)*t)/np.where(t==0,1,t)*gamma(1-t)
    v=np.where(t==0,-np.log(4.),v)
    return v*(gamma(x/2)/gamma(1-x/2))**2/gamma(x)


def factor(x):
    z=x*np.pi*.5
    return np.divide(z,np.sinh(z),where=z!=0,out=np.ones_like(z))


def correction(a,i=-1,smear=1.,damp=1.,clip=.008):
    """Compute an estimated local displacement of the c maximum."""
    if not isinstance(a,dict): a=dict(a)
    x=a['G'][i,:6]
    R=a['R'][i]*factor(x[:,None])**smear
    q=pair_amplitude(np.clip(x,.05,1.9))
    dc=a['dc'][i]
    b=np.linalg.solve(R.T,dc)
    u=-b/(2*q)
    if clip is not None:
        u=u/np.maximum(np.abs(u)/clip,1)
    u*=damp
    z=np.linalg.solve(R,u)
    dx=a['D']@z
    M=a['J'][i]@np.linalg.inv(R)
    g=a['G'][i]
    return dict(n=a['n'][i],x=x,R=R,u=u,grad=b,q=q,M=M,z=z,dx=dx,G=g,dG=M@u,
                dh=-q@u**2,cond=np.linalg.cond(R))


def choose(a,k=3,smooth=True,**kw):
    """Combine the last few axis and diagonal estimates.

    Use a positive window. It reduces numerical noise in the slow modes
    and in the two-cylinder vacuum derivatives. The more relevant modes
    are estimated using the larger sizes.
    """
    out=[correction(a,-j-1,**kw) for j in range(k)]
    if not smooth or k==1: return out[0]
    h=out[0]
    r=h['R']
    w=2**(-.5*np.arange(k)[:,None]*(2-h['x'][None,:])*2)
    if k==3: w[1]*=2
    z=np.stack([q['z'] for q in out])
    u=z@r.T
    mid=np.sum(u*w,axis=0)/np.sum(w,axis=0)
    z=np.linalg.solve(r,mid)
    return dict(h,z=z,u=mid,dx=a['D']@z,dG=h['M']@mid)


def tune_one(p,opt,D,tag,lin=None,show=False,**kw):
    if lin is None: lin=dict(steps=7,reg=1e-5,init=True)
    file='runs/'+tag+'.npz'
    print(tag,'start',p,'opts',opt,lin,kw,flush=True)
    data=run(p,opt,D=D,linear=lin,verbose=show,out=file)
    data.update(p=p,D=D)
    return take_step(data,**kw)


def take_step(data,**kw):
    p=data['p']
    a=choose(data,**kw)
    n=a['n']
    R=a['R']
    # Reset coordinates for numerical conditioning only.
    D=data['D']@np.linalg.inv(R)
    nextp=add(p,a['dx'])
    print("n",n,'kappa',round(a['cond'],2),
          'c',data['c'][-4:],'milli',np.round(1000*a['u'],5),
          'delta in ppm',np.round(1e6*a['dx'],3),flush=True)
    print("next p",nextp,flush=True)
    print('gaps',a['G'].round(6),'linear prediction',(a['G']+a['dG']).round(6),flush=True)
    return nextp,D,a


def sequence(p,tag,opt,sizes,D=None,lin=None,show=False,**kw):
    if D is None: D=np.eye(6)
    for i,n in enumerate(sizes):
        p,D,sol=tune_one(p,dict(opt,n=n),D,tag+'_'+str(i),lin=lin,show=show,**kw)
        if not np.all(np.isfinite(p)):
            raise ValueError('bad update')
    return p,D


def demo():
    np.set_printoptions(precision=11,suppress=True,linewidth=170)
    data=dict(np.load('runs/imp3.npz'))
    p,D,a=take_step(data)
    sequence(p,'newton32',opts(32,sweeps=24),[13,14,16,18,20],D=D)


if __name__=='__main__':
    demo()
