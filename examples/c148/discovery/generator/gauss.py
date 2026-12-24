"""Damped, column-balanced nonlinear least squares for many weak waves.
Use a normal-equation solve only with an explicit positive shift. The
undamped condition number can be extremely large. Always re-evaluate the
objective before accepting a step.
"""
import numpy as np
from scipy.linalg import cho_factor,cho_solve,LinAlgError
from types import SimpleNamespace
from time import perf_counter
def gauss(fun,x0,jac,*,max_nfev=300,ftol=1.e-11,xtol=1.e-10,gtol=1.e-14,
          shift=1.e-4,base=1.e-5,floor=1.e-8,verbose=False,progress=None,chart=1.,extra=None,diagonal=False):
    """The diagonal shift in units of column norms changes with the actual
    to predicted reduction. A memory of past column norms damps overshoot
    when a proposed state is about to disappear from the solution.
    """
    t0=perf_counter()
    x=x0.copy()
    f=fun(x)
    cost=f@f
    nj=0;nf=1
    mu=shift
    scaled=None
    status=0
    ups=0
    while nf<max_nfev:
        J=jac(x);nj+=1
        if diagonal:
            # Final len(x) residuals have a diagonal Jacobian.
            J,reg=J
            g=J.T@f[:-len(x)]+reg*f[-len(x):]
        else:g=J.T@f
        opt=max(abs(g))
        if opt<gtol:status=1;break
        d=np.sqrt(np.einsum('ij,ij->j',J,J))
        if diagonal:d=np.hypot(d,reg)
        marks=np.maximum(floor,d.max()*base)
        if scaled is None:scaled=np.maximum(d,marks)
        else:scaled=np.maximum(np.maximum(d,marks),.965*scaled)
        if extra is not None:scaled=np.maximum(scaled,extra)
        A=J/scaled
        z=-g/scaled
        M=A.T@A
        diag=np.diag(M).copy()
        if diagonal:diag+=(reg/scaled)**2
        idx=np.diag_indices(len(x))
        if verbose and nj%20==1:print(nj,nf,'%.4fs'%(perf_counter()-t0),' %.6g %.3g %.3g'%(cost**.5,mu,opt),flush=True)
        if progress:progress(x,nj,nf,cost*.5)
        while nf<max_nfev:
            M[idx]=diag+mu
            try:
                H=cho_factor(M,overwrite_a=False,check_finite=False)
                u=cho_solve(H,z,check_finite=False)
            except LinAlgError:
                mu*=64.
                if mu>1.e10:raise
                continue
            step=u/scaled
            v=mu*u
            predicted=u@(z+v)
            if np.linalg.norm(step)<=xtol*(xtol+np.linalg.norm(x)):status=3;break
            y=x+step
            r=fun(y);nf+=1
            new=r@r
            rho=(cost-new)/max(1.e-200,predicted)
            if rho>.0001 and np.isfinite(new):
                if cost-new<ftol*cost and rho>.1:status=2
                x=y;f=r;cost=new
                mu=min(1.e10,max(3.e-15,mu*max(.16,1.-(2.*rho-1.)**3)))
                ups=0
                break
            ups+=1
            mu*=min(16.,1.95**ups)
            if mu>1.e10:status=4;break
        if status:break
    return SimpleNamespace(x=x,fun=f,cost=cost*.5,njev=nj,nfev=nf,optimality=opt,status=status,mu=mu)

