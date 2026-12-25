"""O7.8b: the one-term-per-step products of run.py along ALTERNATING series, started from zero.

Every zero of every step lies on Re s = 0 (run.py), so a step has an exact zero iff s_N = 0 exactly.
Partial sums are kept as exact fractions where possible so that s_N = 0 is detected exactly."""
import math
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import minimize_scalar
from run import exponents, zeros_on_axis, floor_bound, F
from mpmath import mp, mpf, mpc, fabs, pi

T = 60.0


def logabs(sigma, t, N, e=-1):
    out = 0.0
    for p, k in exponents(N).items():
        x = p ** (e * sigma) * np.exp(1j * e * t * math.log(p))
        out += np.log(np.abs(sum(x ** j for j in range(k + 1))))
    return out


def min_over_t(sigma, N, e=-1):
    """min over t in (0, T] of |F_N(sigma + it)|: grid, plus the axis-zero heights (where the dips are
    when sigma is small), then a local refinement."""
    ts = np.arange(0.002, T, 0.002)
    cand = list(ts) + [z[0] for z in zeros_on_axis(N, T)]
    cand = np.array(cand)
    y = logabs(sigma, cand, N, e)
    t0 = cand[int(np.argmin(y))]
    r = minimize_scalar(lambda t: logabs(sigma, t, N, e), bounds=(max(1e-6, t0 - 0.01), t0 + 0.01), method="bounded",
                        options={"xatol": 1e-12})
    return (r.x, math.exp(r.fun)) if r.fun < y.min() else (t0, math.exp(y.min()))


def partial_sums_from_zero(terms):
    s, out = 0, [0]
    for a in terms:
        s += a
        out.append(s)
    return out


SERIES = {
    "A: 2/3 - 2/9 + 2/27 - ...  -> 1/2": partial_sums_from_zero([Fr(2, 3) * Fr(-1, 3) ** k for k in range(40)]),
    "B: (2/pi)(1 - 1/3 + 1/5 - ...)  -> 1/2": partial_sums_from_zero([2 / math.pi * (-1) ** k / (2 * k + 1) for k in range(40)]),
    "C: alternating harmonic / (2 ln 2)  -> 1/2": partial_sums_from_zero([(-1) ** k / (k + 1) / (2 * math.log(2)) for k in range(40)]),
    "E: 1/2 - 1/2 + 1/4 - 1/4 + 1/8 - 1/8 + ...  -> 0 (back to 0 every other step)": partial_sums_from_zero(
        [x for k in range(1, 21) for x in (Fr(1, 2 ** k), -Fr(1, 2 ** k))]),
    "F: 1/2 - 1/2 + 1/2 - 1/2 + 1/4 + 1/8 + 1/16 + ...  -> 1/2 (back to 0 twice)": partial_sums_from_zero(
        [Fr(1, 2), Fr(-1, 2), Fr(1, 2), Fr(-1, 2), Fr(1, 4)] + [Fr(1, 2 ** k) for k in range(3, 40)]),
}

if __name__ == "__main__":
    for name, S in SERIES.items():
        print(f"\n{name}")
        print(f"{'N':>3} {'s_N':>12} {'exact zero?':>12} {'min_t |F_N|, p^-s':>26} {'min_t |F_N|, p^s':>26} {'floor':>10}")
        for N in range(1, 31):
            s = S[N - 1]
            sf = float(s)
            if s == 0:
                z = zeros_on_axis(N, T)
                chk = float(fabs(F(mpc(0, z[0][0]), N, -1)))
                print(f"{N:>3} {'0':>12} {'YES':>12} {f'0 at t={z[0][0]:.4f} (|F|={chk:.0e})':>26} {'0, same points':>26} {'0':>10}")
                continue
            ta, va = min_over_t(sf, N, -1)
            tb, vb = min_over_t(sf, N, +1)
            fl = float(floor_bound(mpf(sf), N, -1))
            print(f"{N:>3} {sf:>12.6g} {'no':>12} {f'{va:.4g} at t={ta:.4f}':>26} {f'{vb:.4g} at t={tb:.4f}':>26} {fl:>10.3g}")
