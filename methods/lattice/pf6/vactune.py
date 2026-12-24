"""Stationarity of the periodic vacuum differences.

Prototype quasi-Newton preconditioner from second order cylinder perturbation
theory. Estimates all dimensions, normalizations and scaling axes afresh from
the measured ordinary transfer at each step. No odd or twisted gap enters.
"""
from pathlib import Path
import numpy as np
from scipy.special import gamma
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
