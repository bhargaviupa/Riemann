"""Task 3: zeros of the analytic variant A_N(s) = P_N(s) + chi(s) P_N(1-s) in 0<sigma<1, 0<t<40.

A_N is holomorphic in the open strip (poles of P_N(s) lie on sigma = 0, those of P_N(1-s) on sigma = 1),
A_N(1-s) = chi(1-s) A_N(s), and A_N has real coefficients, so zeros are symmetric under sigma -> 1-sigma.
On sigma = 1/2, A_N = Z_N.  Zeros located by the argument principle on every cell of a grid
(cell winding = sum of wrapped phase increments on its 4 edges), then refined by Newton (mpmath).
"""
import os as _os
REPO = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
HERE_O7 = _os.path.dirname(_os.path.abspath(__file__))
import sys
import numpy as np
from mpmath import mp, mpc, findroot, fabs
sys.path.insert(0, REPO + '/src')
import series_euler as se
from lib import primes_upto_count, logA

mp.dps = 30


def wrap(x):
    return (x + np.pi) % (2 * np.pi) - np.pi


def cell_windings(ps, s_lo=0.0, s_hi=1.0, T=40.0, h=0.005, ht=None):
    ht = ht or h
    # sigma nodes symmetric about 1/2 and never on it: 1/2 +- (k + 1/2) h
    k = np.arange(int((0.5 - s_lo) / h - 0.5) + 1)
    right = 0.5 + (k + 0.5) * h
    right = right[right < s_hi]
    sig = np.concatenate([1 - right[::-1], right])
    t = np.arange(0, T + ht / 2, ht)
    S, TT = np.meshgrid(sig, t)                      # shape (nt, ns)
    ph = np.imag(logA(S + 1j * TT, ps))
    dS = wrap(np.diff(ph, axis=1))                   # along sigma, shape (nt, ns-1)
    dT = wrap(np.diff(ph, axis=0))                   # along t, shape (nt-1, ns)
    # counter-clockwise: bottom (sigma up), right (t up), top (sigma down), left (t down)
    w = dS[:-1, :] + dT[:, 1:] - dS[1:, :] - dT[:, :-1]
    W = np.rint(w / (2 * np.pi)).astype(int)
    suspicious = int(np.sum(np.abs(dS) > 2.0) + np.sum(np.abs(dT) > 2.0))
    return sig, t, W, suspicious


def A_mp(s, N, ps):
    return se.partial_product(s, N, primes=ps) + se.chi(s) * se.partial_product(1 - s, N, primes=ps)


def newton(s0, ps, steps=30):
    """Float Newton on A_N (derivative by central differences). Returns (z, |A_N(z)|/|P_N(z)|)."""
    A = lambda s: np.exp(logA(np.array([s]), ps)[0])
    s = complex(s0)
    for _ in range(steps):
        a = A(s)
        d = (A(s + 1e-6) - A(s - 1e-6)) / 2e-6
        if d == 0 or not np.isfinite(d):
            break
        step = a / d
        if abs(step) > 0.05:
            step *= 0.05 / abs(step)
        s -= step
        if abs(step) < 1e-14:
            break
    lp = logA(np.array([s]), ps)[0]
    from lib import logP
    return s, float(np.exp(lp.real - logP(np.array([s]), ps)[0].real))


def zeros(N, h=0.005, T=40.0, s_lo=0.0, s_hi=1.0):
    ps = primes_upto_count(max(N, 1))[:N]
    sig, t, W, sus = cell_windings(ps, s_lo, s_hi, T, h)
    out = []
    for i, j in zip(*np.nonzero(W)):
        sc = 0.5 * (sig[j] + sig[j + 1])
        tc = 0.5 * (t[i] + t[i + 1])
        zc, res = newton(complex(sc, tc), ps)
        ok = abs(zc.real - sc) < 2 * h and abs(zc.imag - tc) < 2 * h and res < 1e-8
        out.append(dict(cell=(sc, tc), w=int(W[i, j]), z=zc, res=res, newton_ok=ok))
    return out, sus, int(np.sum(np.abs(W)))


if __name__ == '__main__':
    import time
    for N in (0, 1, 2, 3, 5, 10, 20, 50, 100):
        t0 = time.time()
        zs, sus, tot = zeros(N)
        bad = [q for q in zs if not q['newton_ok']]
        zs = [q for q in zs if q['newton_ok']]
        on = [q for q in zs if abs(q['z'].real - 0.5) < 1e-8]
        off = [q for q in zs if abs(q['z'].real - 0.5) >= 1e-8]
        print('   unconfirmed cells (winding, centre):', [(q['w'], np.round(q['cell'], 4)) for q in bad][:12])
        print(f"N={N:4d} cells with winding: {len(zs)} (sum|w|={tot}), on line: {len(on)}, off line: {len(off)}, "
              f"suspicious edges: {sus}, newton fails: {sum(not q['newton_ok'] for q in zs)}  {time.time()-t0:.1f}s")
        print('   on-line t:', np.round(sorted(q['z'].imag for q in on), 4))
        for q in sorted(off, key=lambda q: q['z'].imag):
            print('   off: sigma=%.6f t=%.6f w=%d' % (q['z'].real, q['z'].imag, q['w']))
