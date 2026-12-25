"""Argument-principle count of zeros of A_N in [eps, 1-eps] x [t0, T] with adaptive boundary sampling."""
import numpy as np
from lib import logA, primes_upto_count
from task3 import wrap


def edge_winding(z0, z1, ps, n=200000, maxit=20):
    x = np.linspace(0, 1, n)
    ph = np.imag(logA(z0 + (z1 - z0) * x, ps))
    for _ in range(maxit):
        bad = np.nonzero(np.abs(wrap(np.diff(ph))) > 0.3)[0]
        if len(bad) == 0:
            break
        xm = 0.5 * (x[bad] + x[bad + 1])
        x = np.insert(x, bad + 1, xm)
        ph = np.insert(ph, bad + 1, np.imag(logA(z0 + (z1 - z0) * xm, ps)))
    return np.sum(wrap(np.diff(ph)))


def boundary_count(N, eps, t0=0.1, T=40.0):
    ps = primes_upto_count(max(N, 1))[:N]
    a, b = eps, 1 - eps
    c = [a + 1j * t0, b + 1j * t0, b + 1j * T, a + 1j * T, a + 1j * t0]
    return sum(edge_winding(c[k], c[k + 1], ps) for k in range(4)) / (2 * np.pi)
