"""O7.10: series whose partial sums oscillate around 1/2 (from both sides), in the four settings of O7.9:
(i) full Euler product, (ii) one term per step, (iii) brackets moved to 1/2, (iv) symmetrised P_N + chi P_N(conj s).
Reuses the functions of src/o7/from_above/run.py."""
import os, importlib.util
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("from_above_run", os.path.join(HERE, "..", "from_above", "run.py"))
fa = importlib.util.module_from_spec(spec); spec.loader.exec_module(fa)
from mpmath import mp, mpf
import numpy as np

NMAX = 30
ROWS = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 29, 30)


def psums(terms):
    s, out = Fr(0), []
    for a in terms:
        s += a; out.append(s)
    return out


def touch_terms():
    """1/2, then +1/2, -1/2, -1/4, +1/4, +1/8, -1/8, -1/16, +1/16, ... : partial sums 1/2, 1, 1/2, 1/4, 1/2, 5/8, 1/2, 7/16, ...
    above and below 1/2 in turn, and exactly 1/2 at every odd step."""
    out, k, sign = [Fr(1, 2)], 1, 1
    while len(out) < NMAX:
        out += [sign * Fr(1, 2 ** k), -sign * Fr(1, 2 ** k)]
        k += 1; sign = -sign
    return out[:NMAX]


SERIES = {
    "O1: 2/3 - 2/9 + 2/27 - ...  (gap shrinks x3 per step, sides alternate)": [mpf(x.numerator) / x.denominator for x in psums([Fr(2, 3) * Fr(-1, 3) ** k for k in range(NMAX)])],
    "O2: (2/pi)(1 - 1/3 + 1/5 - ...)  (gap ~ 1/(pi N))": [sum(2 / mp.pi * (-1) ** k / (2 * k + 1) for k in range(N)) for N in range(1, NMAX + 1)],
    "O3: s_N = 1/2 + (-1)^N / (2 sqrt N)  (very slow)": [mpf(1) / 2 + (-1) ** N / (2 * mp.sqrt(N)) for N in range(1, NMAX + 1)],
    "O4: 1/2 + 1/2 - 1/2 - 1/4 + 1/4 + 1/8 - 1/8 - ...  (both sides, exactly 1/2 at odd steps)": [mpf(x.numerator) / x.denominator for x in psums(touch_terms())],
}

if __name__ == "__main__":
    half = mpf(1) / 2
    for name, S in SERIES.items():
        print(f"\n{name}")
        print(f"{'N':>3} {'s_N':>11} {'side':>5} {'(i) full product':>22} {'(ii) one term/step':>22} {'(iii) moved to 1/2':>24} {'(iv) symmetrised':>24}")
        for N in ROWS:
            sx = S[N - 1]; sg = float(sx)
            side = "=" if sx == half else ("above" if sx > half else "below")
            r1 = fa.minimise(lambda t: fa.logP(sg, t, N), 0, fa.T)
            with np.errstate(divide="ignore"):
                r2 = fa.min_axis(sg, N, -1) if sx == 0 else fa.minimise(lambda t: fa.logF(sg, t, N), 0, fa.T)
                r3 = fa.min_axis(float(sx - half), N, -1)
            if sx == half:      # exact zeros on the line: report the zero of Z_N nearest gamma_1
                r4 = fa.refine_Z(sx, N, fa.minimise(lambda t: fa.logZ(sg, t, N), 13.0, 15.3)[0])
            else:
                r4 = fa.refine_Z(sx, N, fa.minimise(lambda t: fa.logZ(sg, t, N), fa.C0, fa.T)[0])
            cell = lambda r: f"{r[1]:.3g} @ {r[0]:.3f}"
            zero = lambda r: f"{r[1]:.0e}=0 @ {r[0]:.3f}"
            c2 = zero(r2) if sx == 0 else cell(r2)
            c3 = zero(r3) if sx == half else cell(r3)
            c4 = zero(r4) if sx == half else cell(r4)
            print(f"{N:>3} {mp.nstr(sx, 7):>11} {side:>5} {cell(r1):>22} {c2:>22} {c3:>24} {c4:>24}")
