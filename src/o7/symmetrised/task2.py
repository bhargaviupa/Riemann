"""Task 2: Z_N(sigma_N + it) along the user's series sigma_N -> 1/2.

Exact facts used (see results.md):
  |Z_N(s)| = |P_N(s)| |1 + r e^{i phi}|,  r = |chi(s)|,  phi = arg chi(s) - 2 arg P_N(s).
  => |Z_N(s)| >= |P_N(s)| |1 - r|, with equality where phi = pi (mod 2 pi).
  => a zero at sigma_N != 1/2 needs r = 1, i.e. (sigma_N, t) on an arc, t = arc_t(sigma_N) in [t_b, C0).
"""
import os as _os
REPO = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
HERE_O7 = _os.path.dirname(_os.path.abspath(__file__))
import sys
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from mpmath import mp, mpf, mpc, im, re, fabs, conj, sqrt as msqrt
sys.path.insert(0, REPO + '/src')
import series_euler as se
from lib import primes_upto_count, theta, logchi
from arcs import arc_t, C0, zeros_on_arcs, arc_grid
from task1 import load_gammas, phi_scalar

mp.dps = 50
GAM = load_gammas(60.0)[:10]


def series_defs():
    """name -> (function N -> sigma_N as mpf, list of N, description)."""
    geoN = list(range(1, 31))
    slowN = [1, 2, 3, 4, 5, 10, 20, 50, 100, 200, 500, 1000]
    return {
        'a: sum 3^-k (left, fast)': (lambda N: (1 - mpf(3) ** -N) / 2, geoN),
        'b: 1/2 - 1/(2 sqrt N) (left, slow)': (lambda N: mpf(1) / 2 - 1 / (2 * msqrt(N)), slowN),
        'c: 1/X_N, X_N = 1+1/2+..+2^(1-N) (right, fast)': (lambda N: 1 / (2 - mpf(2) ** (1 - N)), geoN),
        'd: 1/X_N, X_N = 2 - 1/N (right, slow)': (lambda N: mpf(N) / (2 * N - 1), slowN),
    }


def phi_f(sig, t, lp):
    """float phi_N(sig+it), vectorised over primes (lp = log p array)."""
    s = sig + 1j * t
    return float(np.imag(logchi(s))) + 2 * float(np.sum(np.imag(np.log1p(-np.exp(-s * lp)))))


def line_zero(n, lp):
    """Zero of Z_N(1/2+it) nearest gamma_n (level pi/2 + k pi crossing), by grid + brentq."""
    a = np.exp(-0.5 * lp)
    g = GAM[n - 1]
    ts = np.arange(g - 1.0, g + 1.0, 0.002)
    ph = np.array([phi_scalar(x, a, lp) for x in ts])
    m = np.floor((ph - np.pi / 2) / np.pi)
    idx = np.nonzero(np.diff(m))[0]
    best = None
    for i in idx:
        lev = np.pi / 2 + np.pi * max(m[i], m[i + 1])
        z = brentq(lambda x: phi_scalar(x, a, lp) - lev, ts[i], ts[i + 1], xtol=1e-14)
        if best is None or abs(z - g) < abs(best[0] - g):
            best = (z, lev)
    return best


def min_near(sig, n, ps, lp, use_mp):
    """min over t near the n-th line zero of |Z_N(sig+it)|: at phi = pi (mod 2 pi) |Z| = |P||1-r|."""
    z, lev = line_zero(n, lp)
    target = -2 * lev                      # continuous branch of phi at sigma = 1/2
    sf = float(sig)
    f = lambda t: phi_f(sf, t, lp) - target
    lo, hi = z - 0.3, z + 0.3
    ts = np.linspace(lo, hi, 61)
    fs = np.array([f(x) for x in ts])
    j = np.nonzero(np.diff(np.sign(fs)))[0]
    jj = j[np.argmin(np.abs(ts[j] - z))]
    tstar = brentq(f, ts[jj], ts[jj + 1], xtol=1e-15)
    if use_mp:
        N = len(ps)
        def g(t):
            s = mpc(sig, t)
            P = se.partial_product(s, N, primes=ps)
            return im(se.chi(s) * conj(P) / P)
        tstar_m = mp.findroot(g, mpf(tstar))
        s = mpc(sig, tstar_m)
        Z = se.symmetrised(s, N, primes=ps)
        P = se.partial_product(s, N, primes=ps)
        return float(tstar_m), float(fabs(Z)), float(fabs(P)), float(fabs(se.chi(s))), z
    s = sf + 1j * tstar
    lpv = -np.sum(np.log1p(-np.exp(-s * lp)))
    lc = logchi(s)
    r = np.exp(lc.real)
    absP = np.exp(lpv.real)
    Zabs = absP * abs(1 + r * np.exp(1j * (lc.imag - 2 * lpv.imag)))
    return tstar, Zabs, absP, r, z


def check_true_min(sig, tstar, lp, width=0.05):
    """Brute local minimisation of |Z_N(sig+it)| in t (float), to confirm phi = pi is the minimum."""
    def absZ(t):
        s = sig + 1j * t
        lpv = -np.sum(np.log1p(-np.exp(-s * lp)))
        lc = logchi(s)
        return np.exp(lpv.real) * abs(1 + np.exp(lc.real) * np.exp(1j * (lc.imag - 2 * lpv.imag)))
    r = minimize_scalar(absZ, bounds=(tstar - width, tstar + width), method='bounded', options={'xatol': 1e-12})
    return r.x, r.fun


def arc_value(sig, ps, lp):
    """At the only t where a zero with this sigma (!= 1/2) could be: (t*, |Z|/|P| = 2|cos(phi/2)|)."""
    if abs(float(sig) - 0.5) < 1e-300:
        return None
    N = len(ps)
    t = arc_t(float(sig))
    s = mpc(sig, t)
    if N == 0:
        val = fabs(1 + se.chi(s))
    else:
        val = fabs(se.symmetrised(s, N, primes=ps)) / fabs(se.partial_product(s, N, primes=ps))
    return t, float(val)


def run(verbose=True):
    allps = [int(p) for p in primes_upto_count(1000)]
    out = {}
    grid = arc_grid(2000)
    for name, (sfun, Ns) in series_defs().items():
        rows = []
        for N in Ns:
            sig = sfun(N)
            ps = allps[:N]
            lp = np.log(np.array(ps, float))
            u = float(sig - mpf(1) / 2)
            row = dict(N=N, sigma=float(sig), u=u)
            row['arc'] = arc_value(sig, ps, lp)
            arcz = zeros_on_arcs(np.array(ps), grid)
            row['n_arc_zeros'] = len(arcz)
            row['dist_arc_zero'] = min([abs(q[1] - float(sig)) for q in arcz], default=None)
            if float(sig) > 0:
                mins = []
                for n in range(1, 11):
                    tstar, Zm, absP, r, z = min_near(sig, n, ps, lp, use_mp=abs(u) < 1e-6)
                    mins.append((n, z, tstar, Zm, absP, r))
                row['mins'] = mins
            rows.append(row)
            if verbose:
                ms = row.get('mins')
                txt = '' if ms is None else ' min|Z| near g1=%.3e g10=%.3e  max_n=%.3e  ratio(min|Z|/(|P||1-r|))=%.6f' % (
                    ms[0][3], ms[9][3], max(m[3] for m in ms), ms[0][3] / (ms[0][4] * abs(1 - ms[0][5])) if abs(1 - ms[0][5]) > 0 else np.nan)
                print(f"{name[:2]} N={N:5d} sigma={row['sigma']:.15f} u={u:+.3e} arc|Z|/|P|={row['arc'][1] if row['arc'] else None}"
                      f" #arcZeros={row['n_arc_zeros']}" + txt, flush=True)
        out[name] = rows
    return out


if __name__ == '__main__':
    import time
    t0 = time.time()
    out = run()
    print('time', time.time() - t0)
