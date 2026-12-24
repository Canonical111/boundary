"""Unrestricted symmetric six-spin square-lattice weights. No internal sector projection."""
import numpy as np
Q=6
PAIRS=tuple([(i,i) for i in range(1,Q)]+[(i,j) for i in range(Q) for j in range(i+1,Q)])
NCOUP=len(PAIRS)
G=np.arange(Q)
SIGN=np.ones(Q,dtype=np.int8)
B=np.zeros((NCOUP,Q,Q))
for k,(i,j) in enumerate(PAIRS): B[k,i,j]=B[k,j,i]=1.
CHINV=CHANGE=np.eye(NCOUP)
def fz():
    x=np.arange(3)
    y=np.r_[1.,np.cumprod(np.sin((x+.25)*np.pi/Q)/np.sin((x+.75)*np.pi/Q))]
    d=np.subtract.outer(G,G)%Q
    return y[np.minimum(d,Q-d)]
W0=fz()
UV_C=5/4
_base=np.array([l*(l+2)/16-m*m/12 for l,m in [(1,1),(2,2),(3,3),(2,0),(3,1),(4,2),(5,3),(4,0),(6,4)]])
UV_EVEN=np.sort(np.r_[_base,_base[[0,1,4,5,6,8]]])
UV_ODD=UV_TWIST=np.array([])
def weights(u):
    if np.shape(u)==(Q,Q): return np.asarray(u)
    return W0*np.exp(np.einsum('i,ijk->jk',u,B))
def direct(w):
    return np.array([w[i,j] for i,j in PAIRS])/w[0,0]
FZ_PAIRS=direct(W0)
def bonds(p):
    w=np.einsum('i,ijk->jk',p,B)
    w[0,0]=1.
    return w
def split_weights(W,strict=True):
    x,V=np.linalg.eigh(W)
    if strict and x.min()<=0: raise ValueError(f'negative bond eigenvalue {x.min()}')
    return V[:,::-1]*np.sqrt(abs(x[::-1]))
def site(u):
    V=split_weights(weights(u))
    P=(V[:,:,None]*V[:,None,:]).reshape(Q,Q*Q)
    return (P.T@P).reshape((Q,)*4)
if __name__=='__main__':
    np.testing.assert_allclose(np.fft.fft(W0[0])/W0[0].sum(),W0[0],atol=2e-15)
    print(W0[0], UV_EVEN)
