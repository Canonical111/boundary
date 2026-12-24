"""Isotropic nearest-neighbour PF5 deformations. All inputs are UV data."""
import numpy as np

Q = 5
NCOUP = 8
LABEL = [(q, d) for q in range(3) for d in range(3) if q + d > 0]
# Full scaling dimensions at undeformed FZ, never used to set IR levels.
UV_EVEN = np.array([4, 6, 20, 34, 46, 56, 60])/35
UV_ODD = np.array([4, 6, 34, 46, 56])/35
UV_TWIST = np.array([1, 3, 7, 15, 17])/14
UV_C = 8/7


def basis():
    # The midpoint modulo 5 is m = (a+b)/2. Dropping q=d=0 fixes the scale.
    a,b = np.indices((Q,Q))
    m = 3*(a+b) % Q
    dist = np.minimum((a-b)%Q, (b-a)%Q)
    B = np.array([(dist == d)*np.cos(2*np.pi*q*m/Q) for q,d in LABEL])
    # Force exact invariance also under floating point evaluation of cos.
    return (B + B[:,(-a)%Q,(-b)%Q])/2


def fz():
    j = np.arange(2)
    x = np.r_[1, np.cumprod(np.sin((j+.25)*np.pi/Q)/np.sin((j+.75)*np.pi/Q))]
    a,b = np.indices((Q,Q))
    return x[np.minimum((a-b)%Q,(b-a)%Q)]


B = basis()
W0 = fz()
LB0 = np.log(W0)
G = np.array([0,4,3,2,1])
# Columns are eigenvectors of g, ordered with positives first.
C5 = np.array([[1.,0,0,0,0],[0,1,0,1,0],[0,0,1,0,1],[0,0,1,0,-1],[0,1,0,-1,0]])
C5[:,1:] /= np.sqrt(2)
SIGN = np.array([1,1,1,-1,-1],dtype=np.int8)


def weights(u):
    if np.shape(u) == (Q,Q):
        return np.asarray(u)
    return np.exp(LB0 + (np.asarray(u) @ B.reshape(NCOUP,-1)).reshape(Q,Q))


# Direct coordinates that also allow hard local exclusions on the two bonds
# that get suppressed in the positive mixed scan. First six remain tunable.
PAIRS = ((1,1),(2,2),(0,1),(0,2),(1,2),(2,3),(1,3),(1,4))
CHANGE = np.array([B[:,i,j]-B[:,0,0] for i,j in PAIRS])
CHINV = np.linalg.inv(CHANGE)
FZ_PAIRS = np.array([W0[i,j] for i,j in PAIRS])


def direct(w):
    return np.array([w[i,j] for i,j in PAIRS])/w[0,0]


def bonds(p):
    w = np.empty((Q,Q))
    w[0,0] = 1.
    for (i,j),v in zip(PAIRS,p,strict=True):
        w[i,j]=w[j,i]=w[-i,-j]=w[-j,-i]=v
    return w


def split_weights(W, strict=True):
    """W=V V^T for the positive definite near-critical weights."""
    y = C5.T@W@C5
    L = np.zeros_like(y)
    for s in (slice(3), slice(3,None)):
        x,V = np.linalg.eigh(y[s,s])
        if strict and x.min() <= 0:
            raise ValueError(f'negative bond eigenvalue {x.min()}')
        L[s,s] = V[:,::-1]*np.sqrt(np.abs(x[::-1]))
    return C5@L


def site(u):
    """Real site tensor with legs cyclically ordered. g acts by SIGN."""
    V = split_weights(weights(u))
    P = (V[:,:,None]*V[:,None,:]).reshape(Q,Q*Q)
    t = (P.T@P).reshape((Q,)*4)
    t[np.multiply.outer(np.outer(SIGN,SIGN),np.outer(SIGN,SIGN))<0] = 0
    return t


def check():
    np.testing.assert_allclose(C5[G], C5*SIGN)
    np.testing.assert_allclose(np.fft.fft(W0[0])/W0[0].sum(), W0[0],atol=2e-15)
    for u in [np.zeros(NCOUP), np.random.default_rng(42).standard_normal(NCOUP)*.05]:
        W = weights(u)
        np.testing.assert_allclose(W[G][:,G], W)
        V = split_weights(W)
        np.testing.assert_allclose(V@V.T, W,atol=1e-14)
        np.testing.assert_allclose(V[G], V*SIGN,atol=1e-14)
        T = site(u)
        np.testing.assert_allclose(T,T.transpose(1,2,3,0),atol=2e-14)
    print('FZ lattice weights', W0[0], 'basis', LABEL)


if __name__ == '__main__':
    check()
