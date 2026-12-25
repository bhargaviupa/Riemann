"""Task 1: zeros of Z_N(1/2+it) = P_N(1/2+it) + chi(1/2+it) P_N(1/2-it), t in (0, 60].

On the line chi(1/2+it) = e^{-2 i theta(t)}, so Z_N(1/2+it) = 2|P_N| e^{-i theta} cos Phi_N(t) with
Phi_N(t) = theta(t) + arg P_N(1/2+it).  Zeros <=> Phi_N(t) = pi/2 (mod pi).  |P_N| > 0, so this is exact.
Primes are added one at a time; Phi_N is updated incrementally on a grid of step 0.0005.
"""
import os as _os
REPO = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
HERE_O7 = _os.path.dirname(_os.path.abspath(__file__))
import numpy as np
from scipy.optimize import brentq
from lib import primes_upto_count, theta, Phi_line

T, STEP = 60.0, 0.0005
C0 = 6.289835988  # theta'(C0) = 0 (computed in task 4)


def load_gammas(T=60.0):
    g = np.loadtxt(REPO + '/data/zeros_1000.txt')
    return g[g <= T]


def crossings(t, Phi):
    """Grid crossings of Phi through pi/2 + k pi (vectorised). Returns (zeros, levels, #multi-jumps)."""
    m = np.floor((Phi - np.pi / 2) / np.pi)
    d = np.diff(m)
    idx = np.nonzero(d)[0]
    multi = int(np.sum(np.abs(d[idx]) > 1))
    lev = np.pi / 2 + np.pi * np.maximum(m[idx], m[idx + 1])
    f = (lev - Phi[idx]) / (Phi[idx + 1] - Phi[idx])
    return t[idx] + f * (t[idx + 1] - t[idx]), lev, multi


def phi_scalar(x, a, lp):
    """Phi_N at one t, vectorised over primes (a = p^-1/2, lp = log p)."""
    w = x * lp
    return float(theta(x)) - float(np.sum(np.arctan2(a * np.sin(w), 1 - a * np.cos(w))))


def refine(zg, levs, primes):
    lp = np.log(np.asarray(primes, float)); a = np.exp(-0.5 * lp)
    out = []
    for z, lev in zip(zg, levs):
        lo, hi = z - STEP, z + STEP
        fa = phi_scalar(lo, a, lp) - lev
        fb = phi_scalar(hi, a, lp) - lev
        if fa * fb < 0:
            out.append(brentq(lambda x: phi_scalar(x, a, lp) - lev, lo, hi, xtol=1e-13))
        else:
            out.append(z)
    return np.array(out)


def match(zeros, gam):
    """Pair zeros >= C0 with zeta zeros in order if counts agree; also nearest-zero distances."""
    hi = zeros[zeros >= C0]
    near = np.array([np.min(np.abs(hi - g)) if len(hi) else np.inf for g in gam])
    return hi, near


def run(Nmax=10000, record=(0, 1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000), verbose=True):
    gam = load_gammas(T)
    ps = primes_upto_count(Nmax)
    t = np.arange(1, int(round(T / STEP)) + 1) * STEP
    Phi = theta(t)
    track = []          # per N: (N, n_low, n_high, max near-dist n<=10, max near-dist n<=13, multi)
    rec = {}
    signed = []     # per N: signed (nearest zero - gamma_n), grid accuracy
    for N in range(0, Nmax + 1):
        if N > 0:
            p = float(ps[N - 1])
            a, w = p ** -0.5, t * np.log(p)
            Phi -= np.arctan2(a * np.sin(w), 1 - a * np.cos(w))
        zg, levs, multi = crossings(t, Phi)
        hi, near = match(zg, gam)
        track.append((N, int(np.sum(zg < C0)), len(hi), near[:10].max(), near.max(), multi))
        hiz = zg[zg >= C0]
        signed.append([hiz[np.argmin(np.abs(hiz - g))] - g for g in gam])
        if N in record:
            zr = refine(zg, levs, ps[:N])
            hi, near = match(zr, gam)
            rec[N] = dict(zeros=zr, low=zr[zr < C0], high=hi, near=near, multi=multi,
                          inorder=(len(hi) == len(gam)),
                          err=(hi - gam) if len(hi) == len(gam) else None)
            if verbose:
                print(f"N={N:6d} low={np.round(zr[zr < C0], 4)} #high={len(hi)} "
                      f"maxnear10={near[:10].max():.5f} maxnear13={near.max():.5f} multi={multi}", flush=True)
    return gam, np.array(track), np.array(signed), rec


if __name__ == '__main__':
    import time
    t0 = time.time()
    gam, track, signed, rec = run()
    print('time', time.time() - t0)
    np.save('track1.npy', track); np.save('signed1.npy', signed)
    for N in (2000, 10000):
        h = rec[N]['high']; print(N, 'zeros in [C0,60]:', np.round(h, 3))
    for N in (20, 100, 1000):
        print(N, 'signed err', np.round(rec[N]['err'], 4))
