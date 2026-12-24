"""Check unrestricted six-state transfer operators against explicit matrices."""
import numpy as np
from scipy.linalg import eigvals
from scipy.optimize import linear_sum_assignment
from loop import Tensor
from model import W0
from angles import channels, Tilt, read, spin


def direct(W):
    """Unfactorized classical spin transfer in all three orientations."""
    n = len(W)
    a, b = np.indices((n, n)).reshape(2, -1)
    ac, ad = W[a[:, None], a], W[a[:, None], b]
    bc, bd = W[b[:, None], a], W[b[:, None], b]
    axial = ac*bd*W[a, b][:, None]*W[a, b]
    diagonal = ac*ad*bc*bd
    r, i, v = np.indices((n,)*3).reshape(3, -1)
    helical = np.zeros((n**3, n**3))
    for s in range(n):
        helical[(i*n+v)*n+s, np.arange(n**3)] = W[v, s]*W[r, s]
    z = eigvals(helical)**2
    z = z[np.argsort(-np.abs(z))]
    f = .5*np.log([np.linalg.eigvalsh(axial)[-1],
                   np.linalg.eigvalsh(diagonal)[-1], z[0].real])
    return f, z


def verify(W):
    T = Tensor.initial(W)
    f, z = direct(W)
    result = read(T, k=None, kq=None)
    measured = np.array([result['f2'], result['f8'], result['f10']]) + T.lognorm
    np.testing.assert_allclose(measured, f, atol=1e-12, rtol=0)
    E, s, phase = (result[key] for key in ('E', 'sE', 'phaseE'))
    w = np.exp(-4*np.pi*E/10 + 2j*np.pi*(3*s/5+phase))
    cost = abs(w[:, None]-z[None, 1:]/z[0])
    a, b = linear_sum_assignment(cost)
    assert len(a) == len(w)
    np.testing.assert_allclose(cost[a, b], 0., atol=2e-10)
    np.testing.assert_allclose(abs(w), abs(z[1:len(w)+1]/z[0]), atol=2e-10, rtol=0)
    print('UV max density error', max(abs(measured-f)),
          'max helical eigenvalue error', max(cost[a, b]), flush=True)

    # Distinct A,B after a truncated step. Check that the diagonal and
    # helical operators reproduce explicit tensor contractions.
    T, _ = T.advance(6, inside=True)
    P, Q = channels(T, k=None, kq=None)
    H = Tilt(T, P, Q)
    n = len(T.g)
    A = T.A
    B = A.transpose(1, 2, 3, 0)
    x = np.random.default_rng(42).standard_normal((H.k, n*n))
    y = (H.pr @ x).reshape((n,)*4).transpose(0, 2, 3, 1)
    y = np.einsum('nesw,wnij->eijs', A, y, optimize=True)
    y = np.einsum('nesw,wnij->eijs', B, y, optimize=True)
    ref = y.transpose(0, 3, 1, 2).reshape(n*n, n*n)
    actual = H.pr @ H.helix(x).reshape(H.k, n*n)
    np.testing.assert_allclose(actual, ref, atol=2.e-11, rtol=0)
    U, _ = T.advance(n*n, inside=True)
    norm = np.exp(U.lognorm-2*T.lognorm)
    d = U.spectrum2()[0][0]*norm**2
    np.testing.assert_allclose(H.spectrum(8, 1, 1.e-13)[0], d, atol=1.e-11, rtol=0)
    print('two-sublattice check passed', flush=True)


if __name__ == '__main__':
    s = np.arange(-2, 3)
    labels, err = spin(np.exp(2j*np.pi*3*s/5))
    np.testing.assert_array_equal(labels, s)
    np.testing.assert_allclose(err, 0., atol=1.e-15)
    verify(W0)
    noise = np.random.default_rng(82).standard_normal(W0.shape)
    verify(W0 + .005*(noise+noise.T))
