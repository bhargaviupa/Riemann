"""Numpy helpers for the symmetrised models (float64, vectorised).

Z_N(s) = P_N(s) + chi(s) P_N(conj s),   A_N(s) = P_N(s) + chi(s) P_N(1-s),
P_N(s) = prod_{p <= p_N} 1/(1 - p^-s)  (first N primes, closed-form factors).
chi(s) = pi^(s-1/2) Gamma((1-s)/2) / Gamma(s/2)  (same function as series_euler.chi).
"""
import numpy as np
from scipy.special import loggamma

LOGPI = np.log(np.pi)


def primes_upto_count(n):
    """First n primes (sieve)."""
    lim = max(30, int(n * (np.log(n + 2) + np.log(np.log(n + 3))) + 20))
    while True:
        s = np.ones(lim + 1, bool)
        s[:2] = False
        for p in range(2, int(lim ** 0.5) + 1):
            if s[p]:
                s[p * p::p] = False
        ps = np.nonzero(s)[0]
        if len(ps) >= n:
            return ps[:n].astype(np.int64)
        lim *= 2


def theta(t):
    """Riemann-Siegel theta, continuous branch: Im log Gamma(1/4 + i t/2) - (t/2) log pi."""
    t = np.asarray(t, float)
    return np.imag(loggamma(0.25 + 0.5j * t)) - 0.5 * t * LOGPI


def logchi(s):
    """Continuous log chi(s) in the strip 0 < Re s < 1 (principal loggamma, no branch cut there)."""
    s = np.asarray(s, complex)
    return (s - 0.5) * LOGPI + loggamma((1 - s) / 2) - loggamma(s / 2)


def logP(s, primes):
    """log P_N(s) = -sum log(1 - p^-s) for Re s > 0 (each term on its principal, continuous branch)."""
    s = np.asarray(s, complex)
    out = np.zeros(s.shape, complex)
    for p in primes:
        out -= np.log1p(-np.exp(-s * np.log(float(p))))
    return out


def Phi_line(t, primes):
    """Phi_N(t) = theta(t) + arg P_N(1/2+it) (continuous). Z_N(1/2+it) = 2|P_N| e^{-i theta} cos Phi_N."""
    t = np.asarray(t, float)
    return theta(t) + np.imag(logP(0.5 + 1j * t, primes))


def log1pexp(z):
    """log(1 + e^z) for complex z, stable for large Re z (branch: continuous where 1+e^z stays off 0)."""
    z = np.asarray(z, complex)
    out = np.empty_like(z)
    big = z.real > 0
    out[big] = z[big] + np.log1p(np.exp(-z[big]))
    out[~big] = np.log1p(np.exp(z[~big]))
    return out


def logZ_parts(s, primes):
    """For Z_N: returns (log|P_N(s)|, r=|chi(s)|, phi = arg chi(s) - 2 arg P_N(s)).
    |Z_N(s)| = |P_N(s)| * |1 + r e^{i phi}|  (exact, since P_N(conj s) = conj P_N(s))."""
    lp = logP(s, primes)
    lc = logchi(s)
    return lp.real, np.exp(lc.real), lc.imag - 2 * lp.imag


def absZ(s, primes):
    lpr, r, phi = logZ_parts(s, primes)
    return np.exp(lpr) * np.abs(1 + r * np.exp(1j * phi))


def logA(s, primes):
    """log A_N(s), A_N(s) = P_N(s) + chi(s) P_N(1-s), as log P_N(s) + log(1 + exp(L)) (overflow-safe)."""
    s = np.asarray(s, complex)
    lps = logP(s, primes)
    L = logchi(s) + logP(1 - s, primes) - lps
    return lps + log1pexp(L)
