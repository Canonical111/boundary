"""Finite positive crossing solution at c=8/7, external h=5. 
No claim of a CFT. Uses mpmath. Optional gmpy2 accelerates runtime.
H from Zamolodchikov elliptic recursion (Perlmutter arXiv:1502.07742).
Odd s Taylor coefficients of (1-s)^-(8h-1/28) exp[-pi*(t-1)*(p-1/168)] H(exp[-pi*t]), t=(1+s)/(1-s). 
Multipliers are |C|^2 (16 exp(-pi))^p. Identity coefficient one. 
The support was selected using sampled LP and SVD. The square systems are then solved from scratch.
"""
from mpmath import mp

class Recur:

    def __init__(self, N=32, prec=70):
        self.N = N
        mp.dps = prec
        self.d = mp.mpf(1) / 168
        b = (1 + 1j * mp.sqrt(167)) / mp.sqrt(168)
        l = lambda m, n: (m * b + n * b.conjugate()) / 2
        self.pairs = [(m, n) for k in range(2, N + 1, 2) for n in range(1, int(k ** 0.5) + 1) if k % n == 0 for m in (k // n,)]
        self.level = [m * n // 2 for m, n in self.pairs]
        self.rep = [1 if m == n else 2 for m, n in self.pairs]
        self.hp = [self.d - l(m, n) ** 2 for m, n in self.pairs]
        self.Rs = []
        self.q = mp.exp(-mp.pi)
        for m, n in self.pairs:
            A = mp.mpf(1) / 2 * (16 * self.q) ** (m * n)
            rls = []
            for i in range(-m + 1, m + 1):
                for j in range(-n + 1, n + 1):
                    if (i, j) not in [(0, 0), (m, n)]:
                        A /= 2 * l(i, j)
                    if (i + m) % 2 and (j + n) % 2:
                        A *= l(i, j) ** 2
                        rls.append(l(i, j))
            self.Rs.append((A, rls))
        self.C = []
        for i, hi in enumerate(self.hp):
            vi = hi + self.level[i] * 2
            self.C.append([(1 / (vi - hj), 1 / (vi - hj.conjugate()) if self.rep[j] == 2 else 0) for j, hj in enumerate(self.hp) if self.level[i] + self.level[j] <= N // 2])

    def setup(self, h):
        a = mp.sqrt(self.d - h)
        pairs = self.pairs
        N = self.N // 2
        self.B = []
        for (m, n), (A, rls) in zip(pairs, self.Rs):
            v = A * mp.fprod([(2 * a - r) ** 2 for r in rls])
            self.B.append([mp.mpc(0)] * N)
            self.B[-1][m * n // 2 - 1] = v
        for i in range(N - 1):
            for j, k in enumerate(self.level):
                if k + i >= N:
                    break
                vec = self.B[j]
                vec[k + i] = vec[k - 1] * mp.fsum((x * self.B[r][i] + y * self.B[r][i].conjugate() for r, (x, y) in enumerate(self.C[j]) if self.level[r] <= i + 1))
        self.h = h

    def F(self, hp):
        N = self.N // 2
        col = [r / (hp - y) for r, y in zip(self.rep, self.hp)]
        return [mp.mpf(1)] + [mp.fsum(((x * row[i]).real for x, row in zip(col, self.B) if row[i] != 0)) for i in range(N)]

def vec(R, p, K):
    h = R.h
    A = 8 * h - mp.mpf(1) / 28 - 1
    F = R.F(p)
    v = [0] * K
    for j, f in enumerate(F):
        x = 2 * mp.pi * (p - 1 / mp.mpf(168) + 2 * j)
        temp = mp.mpf(1)
        w = 1 + A - x
        for i in range(1, 2 * K):
            if i % 2:
                v[i // 2] += w * f
            temp, w = (w, ((1 + A + 2 * i - x) * w - (A + i) * temp) / (i + 1))
    return mp.matrix(v)

def solver(R, ps, K):
    v0 = vec(R, 0, K)
    G = mp.matrix([list(vec(R, p, K)) for p in ps]).T
    norms = [mp.norm(G[:, j]) for j in range(K)]
    H = mp.matrix([[G[i, j] / norms[j] for j in range(K)] for i in range(K)])
    l = mp.lu_solve(H, -v0)
    err = mp.norm(H * l + v0) / mp.norm(v0)
    return ([l[i] / norms[i] for i in range(K)], float(err))
points = '6.0 8.9 9.0 11.0 11.9 12.0 13.0 16.0 18.4 19.2 20.7 21.5 21.6 22.8 23.8 23.9 24.9 26.0 28.1 29.0 30.2 31.2 32.3 33.4 34.6 35.7 35.8 37.0 38.3 39.5 40.9 42.2 43.8 45.2 46.8 48.6 48.7 49.9 52.5 53.6 55.8 55.9 58.9 59.0 63.3 63.4 68.8 68.9'
if __name__ == '__main__':
    mp.dps = 100
    ps = list(map(mp.mpf, points.split()))
    K = len(ps)
    both = []
    for n in (120, 156):
        R = Recur(n, 100)
        R.setup(5)
        vals, res = solver(R, ps, K)
        both.append(vals)
        assert min(vals) > 0
        print(n, 'minimum', mp.nstr(min(vals), 12), 'maximum', mp.nstr(max(vals), 12), 'relative residual', res, flush=True)
    a, b = both
    print('Maximum relative change', mp.nstr(max((abs((x - y) / y) for x, y in zip(a, b))), 10))
    for p, w in zip(ps, b):
        print(p, mp.nstr(w, 95))
