"""The set |chi(s)| = 1 in the strip and the zeros of Z_N on it off the critical line.

Z_N(s) = P_N(s) + chi(s) conj(P_N(s))  (P_N has real coefficients).  So Z_N(s) = 0  <=>
|chi(s)| = 1 and phi_N(s) := arg chi(s) - 2 arg P_N(s) = pi (mod 2 pi).
|chi| = 1 in 0 <= sigma <= 1, t > 0:  the line sigma = 1/2, plus two arcs joining (1/2, C0) to
(1, t_b) and (0, t_b), where theta'(C0) = 0 and t_b = 2 pi coth(pi t_b / 2)  (|chi(1+it)|^2 = (2pi/t) coth(pi t/2)).
"""
import numpy as np
from scipy.optimize import brentq
from lib import logchi, logP

C0 = 6.28983598883690277966509010082


def _lc(sig, t):
    return float(np.real(logchi(sig + 1j * t)))


T_B = brentq(lambda t: _lc(1.0, t), 6.2, C0 - 1e-12, xtol=1e-15)


U0 = 2e-3   # below |sigma - 1/2| = U0 float64 cannot resolve log|chi|; use t = C0 - KAPPA u^2 there
_tU0 = brentq(lambda t: _lc(0.5 + U0, t), 6.2, C0, xtol=1e-15, rtol=1e-15)
KAPPA = (C0 - _tU0) / U0 ** 2


def arc_t(sig):
    """t on the arc |chi(sig+it)| = 1 (same t for sig and 1-sig); sig = 1/2 gives the junction C0."""
    u = abs(sig - 0.5)
    if u < U0:
        return C0 - KAPPA * u * u
    return brentq(lambda t: _lc(0.5 + u, t), 6.2, C0, xtol=1e-15, rtol=1e-15)


def arc_grid(n=4000):
    """Points of the right arc, sigma in (1/2, 1], denser near 1/2 (t - C0 ~ -(sigma-1/2)^2)."""
    x = np.linspace(0, 1, n + 1)
    sig = 0.5 + 0.5 * x ** 2          # starts at the junction (1/2, C0)
    return sig, np.array([arc_t(s) for s in sig])


def phi_on(sig, t, primes):
    """phi_N = arg chi - 2 arg P_N at sigma + i t (continuous branches, not wrapped)."""
    s = sig + 1j * t
    return np.imag(logchi(s)) - 2 * np.imag(logP(s, primes))


def zeros_on_arcs(primes, grid=None, maxref=12):
    """Zeros of Z_N on both off-line arcs, as list of (sigma, t). Adaptive refinement where phi jumps."""
    sig_r, t_r = grid if grid is not None else arc_grid()
    out = []
    for side in ('right', 'left'):
        sig = sig_r if side == 'right' else 1 - sig_r
        t = t_r.copy()
        ph = phi_on(sig, t, primes)
        for _ in range(maxref):
            # phases are continuous branches; but resolve rapid variation by inserting midpoints
            bad = np.nonzero(np.abs(np.diff(ph)) > 0.5)[0]
            if len(bad) == 0:
                break
            ms = 0.5 * (sig[bad] + sig[bad + 1])
            mt = np.array([arc_t(m) for m in ms])
            mph = phi_on(ms, mt, primes)
            sig = np.insert(sig, bad + 1, ms)
            t = np.insert(t, bad + 1, mt)
            ph = np.insert(ph, bad + 1, mph)
        k = np.floor((ph - np.pi) / (2 * np.pi))
        idx = np.nonzero(np.diff(k))[0]
        for i in idx:
            lev = np.pi + 2 * np.pi * max(k[i], k[i + 1])
            f = lambda x: phi_on(np.array([x]), np.array([arc_t(x)]), primes)[0] - lev
            a, b = sig[i], sig[i + 1]
            try:
                x = brentq(f, a, b, xtol=1e-14) if f(a) * f(b) < 0 else 0.5 * (a + b)
            except ValueError:
                x = 0.5 * (a + b)
            out.append((side, x, arc_t(x)))
    return out


def scan_counts(Nmax, primes, n=20000):
    """Number of zeros of Z_N on each off-line arc for N = 0..Nmax (primes added one at a time).
    Fixed grid, phases accumulated incrementally; N whose phase jumps exceed 0.5 rad between grid points are
    recounted with the adaptive routine zeros_on_arcs.  Returns list of (N, n_left, n_right, recounted)."""
    x = np.linspace(0, 1, n + 1)
    sr = 0.5 + 0.5 * x ** 2
    tt = np.array([arc_t(s) for s in sr])
    sides = {'right': sr + 1j * tt, 'left': (1 - sr) + 1j * tt}
    lc = {k: np.imag(logchi(v)) for k, v in sides.items()}
    argP = {k: np.zeros(len(x)) for k in sides}
    out = []
    for N in range(Nmax + 1):
        if N > 0:
            lp = np.log(float(primes[N - 1]))
            for k, v in sides.items():
                argP[k] -= np.imag(np.log1p(-np.exp(-v * lp)))
        cnt, ok = {}, True
        for k in sides:
            ph = lc[k] - 2 * argP[k]
            if np.max(np.abs(np.diff(ph))) > 0.5:
                ok = False
            m = np.floor((ph - np.pi) / (2 * np.pi))
            cnt[k] = int(np.sum(np.abs(np.diff(m))))
        if not ok:
            z = zeros_on_arcs(primes[:N])
            cnt = {'left': sum(q[0] == 'left' for q in z), 'right': sum(q[0] == 'right' for q in z)}
        out.append((N, cnt['left'], cnt['right'], not ok))
    return out
