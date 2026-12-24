"""Damped Gauss–Newton for the C4 octagon.

The same plaquette norm and same physical starting tensor as variational.py.
Fixed counts for the outer and inner solves help with the stability of small
microscopic perturbations. The preconditioner is a single-site norm matrix.
"""
import numpy as np
from blockfit import BlockFit
from linearized import Linear
from loop import Tensor


def optimize_gn(A,s,g,h,q,sweeps,reg=4.,reg_min=1e-13,trust=0.,debug=False,
                cg=5,rate=.95,power=1.,exchange=False):
    fit=BlockFit(A,h,q,g)
    val,cross,sq=fit.fun(s)
    if cross>0:
        s=s*(cross/sq)**.125
    losses=[]
    best=np.inf
    step=rate
    def lam(z):
        d=z.objective()[0]
        return reg_min+reg*max(0,d)**power
    for i in range(sweeps+1):
        m=Linear(A,s,g,h,q,lam,fit=fit,exchange=exchange)
        val,ab,bb=m.objective()
        losses.append(val)
        if debug: print('iter',i,'loss',np.sqrt(max(0,val)),'shift',m.shift,end=' ')
        if val<best:
            best=val
            out=s
        if i>=sweeps or val<5e-15:
            if debug: print()
            break
        if i and val>prev*1.12:
            step*=.45
            s=s0-step*v
            if debug: print('back',step)
            continue
        grad=m.residual()
        v=m.solve_rhs(grad,cg,reg=1.)
        frac=np.linalg.norm(v)/np.linalg.norm(s)
        step=rate
        if trust: step*=(1+(frac/trust)**4)**(-.25)
        if debug: print('move',frac,'step',step,'linear',16*(grad*v).sum()/fit.norm)
        s0,prev=s,val
        s=s-step*v
        del m
    return out,dict(loss=np.sqrt(max(0,best)),losses=losses)


def verify():
    from time import perf_counter as clk
    from cross import coarse
    from model import W0
    from fixed import settings
    from measure import compare
    T=Tensor.initial(W0)
    for i in range(3): T=T.advance(25,inside=True)[0]
    u,m=T.advance(25,eps=1.e-4,record=True)
    obj=Linear(T.A,m['s'],T.g,m['h'],u.g)
    orig=obj.fit.fun(m['s'],True)
    np.testing.assert_allclose(obj.objective(),orig[:3],atol=2e-13)
    np.testing.assert_allclose(obj.residual().transpose(0,2,1).reshape(orig[3].shape),orig[3],atol=2e-13)
    print('gradient verified',flush=True)
    T=coarse('shot32_0',6)
    opt=settings(np.load('runs/shot32_0.npz'))
    del opt['n']
    for cg,scale in [(3,4.),(5,4.),(5,20.),(6,1.),(9,8.),(6,20.),(5,100.)]:
        t0=clk()
        u,m=T.advance(**dict(opt,cg=cg,sweeps=9,reg=scale,method='gn',debug=False,fastfilter=True))
        print(cg,scale,'loss*1e5',np.round(np.sqrt(m['losses'])*1e5,2),'time',round(clk()-t0,2),flush=True)


if __name__=='__main__':
    verify()
