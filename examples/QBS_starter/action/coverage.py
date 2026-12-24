"""Finite graph-norm and leakage checks. All arrays include quadrature weights.
F[:, i, j] = E_ij Omega, shape (total GNS grid, d, d) including the vacuum.
The operator S is antilinear. Supply S targets, not their complex conjugates.
"""
import numpy as np
from scipy.linalg import orth

def graph_frame(F):
    return np.vstack((F.reshape(len(F),-1),F.swapaxes(1,2).conj().reshape(len(F),-1)))

def graph_residual(F,targets,S_targets):
    L=graph_frame(F)
    q=orth(L)
    t=np.vstack([targets,S_targets.conj()])
    scale=np.linalg.norm(t,axis=0)
    if np.min(scale)<=0:raise ValueError('zero target')
    return np.linalg.norm(t-q@(q.conj().T@t),axis=0)/scale

def leakage(F,state):
    """state[group grid, total GNS grid] after applying U* to one input."""
    q=orth(F.reshape(len(F),-1))
    v=state.T
    return np.linalg.norm(v-q@(q.conj().T@v))**2/np.linalg.norm(v)**2

def test():
    from gb87 import pauli
    F=np.array([np.eye(2),*pauli]).swapaxes(1,2)/2
    F=np.vstack((F,np.zeros((1,2,2))))
    t=np.eye(5,dtype=complex)
    t[:,1]*=1j
    r=graph_residual(F,t,t.conj())
    assert np.allclose(r,[0,0,0,0,1])
    v=t[1]+t[4]
    assert np.isclose(leakage(F,v[None,:]),.5)
    print('graph residuals',r,'leakage',leakage(F,v[None,:]))

if __name__=='__main__':test()
