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
