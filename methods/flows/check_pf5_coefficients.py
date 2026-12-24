"""Rebuild the nominal PF5 and orbifold coefficients using the original quadrature."""

import sys
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'pf5_source'
sys.path[:0] = [str(SOURCE / 'twisted'), str(SOURCE / 'cubic')]
from integrate import Mixed
from tensor import Cluster, D, pf
from twist import C, E, T


def compare(name, expected, actual):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)
    print(f'{name}, maximum coefficient difference: {np.max(abs(actual - expected)):.3g}')


def main():
    with np.load(HERE / 'pf5.npz') as data:
        compare('PF5 dimensions', data['d'], D)
        compare('PF5 quadratic', data['C'], pf.C)
        compare('PF5 cubic', data['B'], Cluster().compute()[0])
    with np.load(HERE / 'pf5_twisted.npz') as data:
        compare('Orbifold even dimensions', data['even'], E)
        compare('Orbifold twisted dimensions', data['d'], T)
        compare('Orbifold mixed quadratic', data['C'], C)
        compare('Orbifold mixed cubic', data['B'], Mixed(N=62, R=.35, n=13, nr=10, nt=18).mixed()[0])


if __name__ == '__main__':
    main()
