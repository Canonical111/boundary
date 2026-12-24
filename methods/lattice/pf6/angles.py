"""Transfer spectra of an unrestricted two-sublattice square tensor.

The three circumferences are (2,0), (2,-2), (3,-1). All densities refer
to one *normalized* input tensor, so their differences lose the bulk term.
The tilted cylinders share the same two pair factorizations. Their ranks
are independent of, and have no feedback into, the TNR flow.
"""
import numpy as np
from scipy.linalg import eigvals, eigvalsh
from scipy.sparse.linalg import LinearOperator, eigs, eigsh
from environments import metric, inner, outer
from loop import pair_flat, flatten, paired, basis


def channels(T, k=120, kq=170, m=.32):
    """Positive factors P[x,a,i] and Q[x,y,j] on the two diagonals."""
    n = len(T.g)
    if not np.all(T.g == 1):
        raise ValueError("Expected the unrestricted PF6 tensor representation")
    M, inv = metric(T.A, T.g, m)
    A = inner(outer(T.A, M), M)

    def split(fn, rank):
        v, h, err = basis(fn(A), paired(T.g), rank or n*n)
        v = (inv @ v.reshape(n, -1)).reshape(n, n, len(h))
        v = (v.transpose(0, 2, 1) @ inv).transpose(0, 2, 1)
        return (np.ascontiguousarray(v.reshape(n*n, -1)),
                np.ascontiguousarray(v.swapaxes(0, 1).reshape(n*n, -1)), err)

    return split(pair_flat, k), split(flatten, kq)


class Tilt:
    def __init__(self, T, P, Q):
        self.n = len(T.g)
        self.p, self.pr, _ = P
        self.q, self.qr, _ = Q
        self.k = self.p.shape[1]
        self.calls8 = self.calls10 = 0

    def swap(self, x, order=(0, 2, 1, 3)):
        n = self.n
        return x.reshape((n,)*4).transpose(order).reshape(n*n, n*n)

    def diagonal(self, x):
        """(2,-2), four vertices followed by a half-circle translation."""
        self.calls8 += 1
        a = self.swap(self.p @ x.reshape(self.k, self.k) @ self.p.T)
        b = self.qr.T @ a @ self.qr
        a = self.swap(self.q @ b @ self.q.T)
        return (self.pr.T @ a @ self.pr).ravel()

    def helix(self, x):
        """(3,-1), two vertices with t=x+3y, translation 3/5 of a turn.

        A state consists of the previous vertex output pair and two open
        bonds. Expand it to [west, south, north0, north1], then contract
        west and north0, leaving the other two in chronological order.
        """
        self.calls10 += 1
        y = x.reshape(self.k, self.n**2)
        for expand, reduce in ((self.pr, self.qr), (self.q, self.p)):
            y = reduce.T @ self.swap(expand @ y, (0, 2, 3, 1))
        return y.ravel()

    def spectrum(self, width2, count, tol, real_first=False):
        symmetric = width2 == 8
        dim = self.k**2 if symmetric else self.k * self.n**2
        fn = self.diagonal if symmetric else self.helix
        if dim <= max(72, 2*count+4):
            A = np.stack([fn(x) for x in np.eye(dim)], axis=1)
            w = (eigvalsh if symmetric else eigvals)(A, check_finite=False)
        else:
            op = LinearOperator((dim, dim), dtype=float, matvec=fn)
            v0 = np.random.default_rng(42).standard_normal(dim)
            which = 'LA' if symmetric else ('LR' if count == 1 or real_first else 'LM')
            ncv = max(14 if count == 1 else 28, 2*count+3)
            w = (eigsh if symmetric else eigs)(op, k=count, which=which,
                v0=v0, tol=tol, ncv=ncv, return_eigenvectors=False)
        order = np.argsort(-w.real if symmetric or real_first else -np.abs(w))
        w = w[order[:count]]
        return w if symmetric else w[np.argsort(-np.abs(w))]


def spin(w):
    """Spin represented in [-2,2] modulo 5 and phase residual in turns."""
    turns = np.angle(w) / (2*np.pi)
    p = np.rint(5*turns).astype(int)
    # 3*s=p mod 5.
    return (2*p+2) % 5 - 2, turns - p/5


def charges(f2, f8, f10):
    """Pairwise Casimir slopes and elimination of cos(4 theta)/L^4."""
    c24 = 48/np.pi * (f2 - f8)
    c25 = 40/np.pi * (f2 - f10)
    c45 = 240/np.pi * (f8 - f10)
    a = (1/16 - .28/100) / (.25 - .10)
    b = (-1/64 - .28/100) / (.125 - .10)
    comb = (a*c45 - b*c25) / (a-b)
    return dict(c24=c24, c25=c25, c45=c45, comb=comb, c=comb)


def read(T, count=38, k=120, kq=170, m=.32, tol=5.e-10, count8=0, real_first=False):
    """Energy-ordered levels without vacuum, no internal sector selection.

    count=0 gives only vacuum observables. Optional E8 are positive
    eigenvalue gaps (even spin, including spin two) on the diagonal cylinder.
    Use real_first=True for a separate, scalar-rich scan of the helical
    spectrum. That selects the largest real parts before sorting by gap.
    Only the entries with sE == 0 are then candidate scalars.
    """
    P, Q = channels(T, k, kq, m)
    H = Tilt(T, P, Q)
    v2 = T.spectrum2()[0][0]
    v8 = H.spectrum(8, count8+1, min(5.e-13, tol))
    v10 = H.spectrum(10, count+1, min(5.e-13, tol) if not count else tol, real_first)
    if np.abs(np.angle(v10[0])) > 1.e-10:
        raise ValueError("Helical vacuum is not real positive")
    f2 = np.log(v2)/2
    f8 = np.log(v8[0])/4
    f10 = np.log(v10[0].real)/2
    E = np.log(v10[0].real / np.abs(v10[1:])) * 10/(4*np.pi)
    sE, phaseE = spin(v10[1:])
    out = dict(k=H.k, kq=H.q.shape[1], err=P[2], errq=Q[2], m=m, f2=f2,
               f8=f8, f10=f10, **charges(f2, f8, f10), E=E, sE=sE,
               phaseE=phaseE, calls8=H.calls8, callsE=H.calls10)
    if count8:
        out['E8'] = np.log(v8[0] / v8[1:]) / np.pi
    return out
