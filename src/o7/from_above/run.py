"""O7.9: series converging to 1/2 FROM ABOVE (every partial sum > 1/2), in all four settings of O7:

  (i)   full Euler product      P_N(s)  = prod_{k<=N} 1/(1 - p_k^-s)                      (O7.3)
  (ii)  one term per step       F_N(s)  = (1+2^-s)(1+3^-s)... prime powers 2,3,4,5,7,8,9,... (O7.8)
  (iii) moved to 1/2            G_N(s)  = F_N(s - 1/2), zeros exactly on Re s = 1/2        (O7.8c)
  (iv)  symmetrised             Z_N(s)  = P_N(s) + chi(s) P_N(conj s), zeros on Re s = 1/2 for t >= C0 (O7.5)

For each step: min over t in (0, 60] of |.| at s = s_N + it (for (iv): t in [C0, 60]), and where it is."""
import math, sys, os
import numpy as np
from scipy.special import loggamma
from scipy.optimize import minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(HERE, '..', 'powers'))   # first on the path, so 'run' below is powers/run.py
from series_euler import first_primes
from run import exponents
from alternating import min_over_t as min_axis
from series_euler import symmetrised
from mpmath import mp, mpf, mpc, fabs
mp.dps = 40

T, C0 = 60.0, 6.28983598883690
NMAX = 30
PR = np.array(first_primes(NMAX), float)

G1 = 14.134725141734693


def logP(sig, t, N):                      # (i)
    s = sig + 1j * np.asarray(t)
    return -np.sum(np.log(np.abs(1 - PR[:N, None] ** (-s[None, :] if np.ndim(s) else -s))), axis=0) if np.ndim(s) else \
        -sum(math.log(abs(1 - p ** -s)) for p in PR[:N])


def logF(sig, t, N, shift=0.0):           # (ii), (iii)
    s = (sig - shift) + 1j * np.asarray(t, dtype=float)
    out = 0.0
    for p, k in exponents(N).items():
        x = p ** (-s)
        out = out + np.log(np.abs(sum(x ** j for j in range(k + 1))))
    return out


def logchi(s):                            # log chi(s), chi(s) = 2^s pi^(s-1) sin(pi s/2) Gamma(1-s)
    return s * np.log(2) + (s - 1) * np.log(np.pi) + np.log(np.sin(np.pi * s / 2)) + loggamma(1 - s)


def logZ(sig, t, N):                      # (iv)
    t = np.asarray(t, dtype=float)
    s = sig + 1j * t
    lp = -np.sum(np.log(1 - PR[:N, None] ** (-s[None, :] if np.ndim(t) else -s)), axis=0) if np.ndim(t) else \
        -sum(np.log(1 - p ** -s) for p in PR[:N])
    lpc = np.conj(lp)                     # log P_N(conj s) = conj(log P_N(s))
    return np.log(np.abs(np.exp(lp) + np.exp(logchi(s) + lpc)))


def refine_Z(sig, N, t0, w=2e-3, iters=160):
    """Golden-section search of |Z_N(sig + it)| in 40-digit arithmetic around t0 (float values bottom out near 1e-7)."""
    f = lambda t: fabs(symmetrised(mpc(sig, t), N))
    a, b = mpf(t0) - w, mpf(t0) + w
    g = (mp.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    for _ in range(iters):
        if fc < fd: b, d, fd = d, c, fc; c = b - g * (b - a); fc = f(c)
        else: a, c, fc = c, d, fd; d = a + g * (b - a); fd = f(d)
    return float((a + b) / 2), float(min(fc, fd))


def minimise(fun, lo, hi, dt=0.001):
    ts = np.arange(lo + dt, hi, dt)
    y = fun(ts)
    i = int(np.argmin(y))
    r = minimize_scalar(lambda t: float(fun(np.array([t]))[0]), bounds=(ts[max(i - 1, 0)], ts[min(i + 1, len(ts) - 1)]),
                        method="bounded", options={"xatol": 1e-12})
    return (r.x, math.exp(r.fun)) if r.fun < y[i] else (ts[i], math.exp(y[i]))


SERIES = {
    "A: 1 - 1/3 - 1/9 - 1/27 - ...   (s_N = 1/2 + 1/(2*3^(N-1)))": [mpf(1) / 2 + mpf(1) / (2 * mpf(3) ** (N - 1)) for N in range(1, NMAX + 1)],
    "B: 1/X_N, X_N = 1 + 1/2 + 1/4 + ... -> 2   (s = 1, 2/3, 4/7, 8/15, ...)": [1 / (2 - mpf(2) ** (1 - N)) for N in range(1, NMAX + 1)],
    "C: slow, s_N = 1/2 + 1/(2 sqrt N)": [mpf(1) / 2 + 1 / (2 * mp.sqrt(N)) for N in range(1, NMAX + 1)],
}

if __name__ == "__main__":
    for name, S in SERIES.items():
        print(f"\n{name}")
        print(f"{'N':>3} {'s_N':>10} {'(i) full product':>22} {'(ii) one term/step':>22} {'(iii) moved to 1/2':>22} {'(iv) symmetrised':>22}")
        for N in range(1, NMAX + 1):
            sx = S[N - 1]; sg = float(sx)
            r1 = minimise(lambda t: logP(sg, t, N), 0, T)
            r2 = minimise(lambda t: logF(sg, t, N), 0, T)
            if N not in (1, 2, 3, 4, 5, 7, 10, 15, 20, 25, 30):
                continue
            r3 = min_axis(float(sx - mpf(1) / 2), N, -1)      # grid + the exact zero heights of the brackets
            r4 = minimise(lambda t: logZ(sg, t, N), C0, T)
            r4 = refine_Z(sx, N, r4[0])
            cell = lambda r: f"{r[1]:.3g} @ {r[0]:.3f}"
            if N in (1, 2, 3, 4, 5, 7, 10, 15, 20, 25, 30):
                print(f"{N:>3} {mp.nstr(sx, 6):>10} {cell(r1):>22} {cell(r2):>22} {cell(r3):>22} {cell(r4):>22}")
    # sanity: (iv) on the line itself has exact zeros
    t4 = minimise(lambda t: logZ(0.5, t, 10), 13.5, 14.8)[0]
    print("\ncheck (iv): at sigma = 1/2 exactly, N = 10, min |Z| near gamma_1: %.1e (an exact zero)" % refine_Z(mpf(1) / 2, 10, t4)[1])
    # real values: all positive
    print("real values at s_N, series A, N = 1..5, full product:", [round(math.exp(logP(float(S), 0.0, N)), 4) for S, N in
                                                                 zip(SERIES[list(SERIES)[0]][:5], range(1, 6))])
