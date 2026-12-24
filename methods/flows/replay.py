"""Recompute the nominal conformal perturbation theory results from saved tensors."""

import csv
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.special import digamma, gamma


HERE = Path(__file__).resolve().parent
RESULTS = HERE.parents[1] / 'data' / 'flows'


class Beta:
    def __init__(self, dimensions, quadratic, cubic):
        self.y = 2 - dimensions
        self.C = quadratic
        self.B = cubic

    def evaluate(self, x, scale=1):
        return self.y * x - self.C @ x @ x + scale * (self.B @ x @ x @ x)

    def jacobian(self, x, scale=1):
        return np.diag(self.y) - 2 * (self.C @ x) + 3 * scale * (self.B @ x @ x)

    def solve(self, seed):
        fit = root(self.evaluate, seed, jac=self.jacobian, tol=2e-13)
        assert norm(fit.fun) < 1e-11 and norm(fit.x) > .01
        return fit.x

    def dimensions(self, x):
        return eigenvalues(2 * np.eye(len(x)) - self.jacobian(x))


def eigenvalues(matrix):
    values = np.linalg.eigvals(matrix)
    assert max(abs(values.imag)) < 1e-9
    return np.sort(values.real)


def charge(beta, x, ultraviolet, metric, *, endpoint_tails, max_step, max_time):
    """Follow the unique attractive direction backwards from the IR zero."""
    size = len(x)
    values, vectors = np.linalg.eig(beta.jacobian(x))
    stable = np.flatnonzero(values.real < 0)
    assert len(stable) == 1 and abs(values[stable[0]].imag) < 1e-9
    direction = vectors[:, stable[0]].real
    direction *= np.sign(x @ direction) / norm(direction)
    epsilon = 1e-7
    tail = -3 * epsilon**2 * values[stable[0]].real if endpoint_tails else 0.

    def derivative(_, state):
        point = state[:size]
        velocity = beta.evaluate(point)
        return np.r_[-velocity, 6 * (velocity @ velocity),
                     6 * (velocity @ (metric @ point) @ velocity)]

    def arrive(_, state):
        return norm(state[:size]) - 1e-9

    def leave(_, state):
        return norm(state[:size]) - 2 * norm(x)

    arrive.terminal = leave.terminal = True
    initial = np.r_[x - epsilon * direction, tail, tail * (direction @ (metric @ x) @ direction)]
    result = solve_ivp(derivative, (0., max_time), initial, method='DOP853',
                       events=(arrive, leave), rtol=1e-11, atol=1e-15, max_step=max_step)
    assert result.success and len(result.t_events[0]) == 1, 'The path must reach the UV neighborhood'
    flat, correction = result.y[-2:, -1]
    if endpoint_tails:
        flat += 3 * (beta.y @ result.y[:size, -1]**2)
    return float(ultraviolet - flat), float(ultraviolet - flat - correction)


def positive_pf5_root(beta, start):
    """Continue the positive quadratic branch by pseudo-arclength to full cubic strength."""
    point = np.r_[start, 0.]
    tangent = np.eye(len(point))[-1]

    def extended_jacobian(state):
        x, scale = state[:-1], state[-1]
        return np.column_stack((beta.jacobian(x, scale), beta.B @ x @ x @ x))

    for _ in range(600):
        x, scale = point[:-1], point[-1]
        direction = np.linalg.svd(extended_jacobian(point))[2][-1]
        tangent = direction * np.sign(direction @ tangent)

        def augmented(state):
            return np.r_[beta.evaluate(state[:-1], state[-1]), tangent @ (state - guess)]

        def jacobian(state):
            return np.vstack((extended_jacobian(state), tangent))

        step = .025
        while step > 1e-7:
            guess = point + step * tangent
            update = root(augmented, guess, jac=jacobian, tol=1e-12)
            if norm(update.fun) < 1e-11 and norm(update.x - guess) < .25 * step:
                candidate = update.x
                if candidate[-1] < 1:
                    point = candidate
                    break
                seed = x + (candidate[:-1] - x) * (1 - scale) / (candidate[-1] - scale)
                fit = root(beta.evaluate, seed, jac=beta.jacobian, tol=1e-13)
                if norm(fit.fun) < 1e-11 and norm(fit.x - seed) < .25 * step:
                    return fit.x
            step *= .5
        else:
            raise RuntimeError('PF5 cubic continuation stalled')
    raise RuntimeError('PF5 cubic continuation exceeded the step limit')


def pf5_metric(y, coefficients):
    """Analytic finite part of the linear metric, including exact resonances."""
    def ratio(value):
        return gamma(value) / gamma(1 - value)

    weights = np.rint(y * 35).astype(int)
    metric = np.zeros_like(coefficients)
    for i, j, k in np.argwhere(coefficients != 0):
        a = weights[j] + weights[k] - weights[i]
        b = weights[i] + weights[k] - weights[j]
        exponent = weights[k] / 35
        if not a or not b:
            value = 1 / exponent + 2 * np.euler_gamma + digamma(exponent) + digamma(1 - exponent)
        else:
            p, q = a / 70, b / 70
            value = 1 / p + 1 / q - ratio(p) * ratio(q) / ratio(exponent)
        metric[i, j, k] = coefficients[i, j, k] * value
    assert np.isfinite(metric).all() and np.allclose(metric, metric.swapaxes(0, 1))
    return metric


def rows(path):
    with (RESULTS / path).open(newline='', encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def same(actual, expected):
    np.testing.assert_allclose(actual, np.asarray(expected, dtype=float), atol=1e-9, rtol=0)


def replay_c148():
    with np.load(HERE / 'c148.npz') as data:
        c, dimensions, C, B, metric, seed = [data[key] for key in ('c', 'd', 'C', 'B', 'G1', 'seed')]
    quadratic = Beta(dimensions, C, np.zeros_like(B))
    cubic = Beta(dimensions, C, B)
    x0 = quadratic.solve(seed)
    x = cubic.solve(seed)
    quadratic_spectrum = quadratic.dimensions(x0)
    cubic_spectrum = cubic.dimensions(x)
    quadratic_charge = c - quadratic.y @ (x0 * x0)
    charges = charge(cubic, x, c, metric, endpoint_tails=False, max_step=.55, max_time=320.)
    spectra = rows('C148_to_PF5C/spectrum.csv')
    nominal = next(row for row in rows('C148_to_PF5C/flows.csv')
                   if row['name'] == 'main' and row['method'] == 'rms'
                   and float(row['cut']) == 5 and row['branch'] == '1')
    same(x, [nominal[f'x{i}'] for i in range(1, 14)])
    same(charges, [nominal['c_flat'], nominal['c_linear']])
    same(quadratic_spectrum, [row['quadratic'] for row in spectra])
    same(cubic_spectrum, [row['branch1'] for row in spectra])
    error = cubic_spectrum - np.array([float(row['PF']) for row in spectra])
    print(f'C148 branch 1 charges (quadratic, cubic flat, cubic linear metric): '
          f'{quadratic_charge:.9f}, {charges[0]:.9f}, {charges[1]:.9f}')
    print('C148 branch 1 cubic dimensions:', np.round(cubic_spectrum, 8))
    print(f'C148 first four ranks, largest absolute error: {max(abs(error[:4])):.6f}')


def replay_pf5():
    with np.load(HERE / 'pf5.npz') as data:
        c, dimensions, C, B = [data[key] for key in ('c', 'd', 'C', 'B')]
    with np.load(HERE / 'pf5_twisted.npz') as data:
        twist_d, twist_C, twist_B, even = [data[key] for key in ('d', 'C', 'B', 'even')]
    same(dimensions[:7], even)
    even_C, even_B = C[:7, :7, :7], B[:7, :7, :7, :7]
    quadratic = Beta(even, even_C, np.zeros_like(even_B))
    cubic = Beta(even, even_C, even_B)
    # Positive sign choice of the three-field seed for the quadratic zero.
    exponents = quadratic.y[4:]
    seed = np.r_[np.zeros(4), np.sqrt(np.prod(exponents) / exponents) / 2.4]
    x0 = quadratic.solve(seed)
    x = positive_pf5_root(cubic, x0)
    metric = pf5_metric(quadratic.y, even_C)
    references = rows('PF5/flows.csv')
    levels = rows('PF5/spectrum.csv')
    spectra = {}
    for name, beta, point, scale in [('quadratic', quadratic, x0, 0), ('B', cubic, x, 1)]:
        even_dimensions = beta.dimensions(point)
        odd_matrix = np.diag(dimensions[7:]) + 2 * (C[7:, 7:, :7] @ point)
        odd_matrix -= 3 * scale * (B[7:, 7:, :7, :7] @ point @ point)
        odd_dimensions = eigenvalues(odd_matrix)
        spectra[name] = eigenvalues(np.diag(twist_d) + 2 * (twist_C @ point)
                                    - 3 * scale * (twist_B @ point @ point))
        charges = charge(beta, point, c, metric, endpoint_tails=True, max_step=.65, max_time=400.)
        reference = next(row for row in references if row['model'] == name and row['branch'] == '1')
        same(point, [reference[f'x{i}'] for i in range(1, 8)])
        same(charges, [reference['c_flat'], reference['c_linear']])
        for sector, spectrum in [('even', even_dimensions), ('odd', odd_dimensions)]:
            same(spectrum, [row['dimension'] for row in levels
                            if row['model'] == name and row['branch'] == '1' and row['sector'] == sector])
        print(f'PF5 branch 1 {name} charges (flat, linear metric): {charges[0]:.9f}, {charges[1]:.9f}')
        print(f'PF5 branch 1 {name} even and odd dimensions:', np.round(even_dimensions, 8),
              np.round(odd_dimensions, 8))
    twisted = [row for row in rows('PF5/both-flows.csv') if row['sector'] == 'twisted']
    same(spectra['B'], [row['cubic_ir'] for row in twisted])
    error = spectra['B'] - np.array([float(row['bootstrap']) for row in twisted])
    print('PF5 orbifold quadratic twist dimensions:', np.round(spectra['quadratic'], 8))
    print('PF5 orbifold cubic twist dimensions:', np.round(spectra['B'], 8))
    print('PF5 orbifold cubic twist minus bootstrap:', np.round(error, 8))


if __name__ == '__main__':
    replay_c148()
    replay_pf5()
    print('All flow comparisons passed.')
