"""Numerical sanity checks for claims in docs/. Not proofs."""
from mpmath import (mp, mpf, mpc, zeta, gamma, pi, exp, quad, inf, nsum, log,
                    zetazero, sqrt, siegelz, floor)

mp.dps = 30

def psi(x):
    return nsum(lambda n: exp(-pi * n * n * x), [1, inf])

def lhs(s):
    return pi ** (-s / 2) * gamma(s / 2) * zeta(s)

def rhs(s):
    f = lambda x: psi(x) * (x ** (s / 2 - 1) + x ** (-(s + 1) / 2))
    return 1 / (s * (s - 1)) + quad(f, [1, 2, 5, inf])

def xi(s):
    return s * (s - 1) / 2 * lhs(s)

def check_theta_inversion():
    x = mpf("0.37")
    th = lambda y: 1 + 2 * psi(y)
    return abs(th(1 / x) - sqrt(x) * th(x))

def check_theorem1():  # eq. (2), valid for ALL s, including outside Re s>1
    return max(abs(lhs(s) - rhs(s)) for s in
               [mpc(2, 3), mpc(3, 0), mpc(0.5, 14.1347), mpc(-1.3, 2), mpc(0.2, -5)])

def check_xi_symmetry():
    return max(abs(xi(s) - xi(1 - s)) for s in [mpc(0.3, 2), mpc(2, 7), mpc(-1, 0.5)])

def check_xi_real_on_line():
    return max(abs(xi(mpc(0.5, t)).imag) for t in [1, 5, 14.13, 30])

def N_riemann_mangoldt(T):
    t = mpf(T) / (2 * pi)
    return t * log(t) - t + mpf(7) / 8

def check_zero_counting(T=100):
    # count zeros with 0<Im<=T via zetazero
    n = 0
    while zetazero(n + 1).imag <= T:
        n += 1
    return n, N_riemann_mangoldt(T)

def check_zeros_on_line(n=20):
    return max(abs(zetazero(k).real - mpf(1) / 2) for k in range(1, n + 1))

if __name__ == "__main__":
    print("theta inversion error   :", check_theta_inversion())
    print("Theorem 1 eq.(2) error  :", check_theorem1())
    print("xi(s)-xi(1-s) error     :", check_xi_symmetry())
    print("Im xi on critical line  :", check_xi_real_on_line())
    print("N(100) actual, RvM approx:", check_zero_counting())
    print("max |Re rho - 1/2|, first 20 zeros:", check_zeros_on_line())


# ---------------- file 02 checks ----------------
from mpmath import euler, diff, mpf, mpc, log, exp, pi
from functools import lru_cache
import mpmath

zetazero = lru_cache(maxsize=None)(mpmath.zetazero)

def check_growth(points=((5, 3), (20, 10), (60, -40), (-30, 25), (0.5, 100))):
    """max over points of log|xi(s)| / (4|s|log|s|); Theorem 2 says <= ~1."""
    out = []
    for a, b in points:
        s = mpc(a, b)
        out.append(log(abs(xi(s))) / (4 * abs(s) * log(abs(s))))
    return max(out)

def B_closed():
    return -(1 + euler / 2 - log(4 * pi) / 2)          # = -sum Re(1/rho)

def B_numeric():
    return diff(lambda s: log(xi(s)), 0)                # xi'/xi(0)

def sum_re_inv_rho(nzeros=150):
    """sum over first nzeros pairs (rho, conj rho) of Re(1/rho) + tail estimate."""
    tot = mpf(0)
    for k in range(1, nzeros + 1):
        r = zetazero(k)
        tot += 2 * (1 / r).real
    T = r.imag
    tail = (log(T / (2 * pi)) + 1) / (2 * pi * T)       # int_T^inf N'(t)/t^2 dt, N'(t)=log(t/2pi)/2pi
    return tot, tot + tail

def hadamard_ratio(t, nzeros=150):
    """xi(1/2+it)/xi(1/2) vs prod(1 - t^2/alpha^2) (alpha=gamma real here)."""
    prod = mpf(1)
    for k in range(1, nzeros + 1):
        g = zetazero(k).imag
        prod *= 1 - mpf(t) ** 2 / g ** 2
    T = g
    tail = exp(-mpf(t) ** 2 * (log(T / (2 * pi)) + 1) / (2 * pi * T))
    return xi(mpc(0.5, t)) / xi(mpf(1) / 2), prod, prod * tail

if __name__ == "__main__":
    print("\n-- file 02 --")
    print("max log|xi|/(4|s|log|s|)  :", check_growth())
    print("B closed form, xi'/xi(0)  :", B_closed(), B_numeric())
    raw, corr = sum_re_inv_rho()
    print("sum Re(1/rho) vs 0.0230957:", raw, corr)
    for t in (1, 3, 7):
        print("Hadamard ratio t=%d       :" % t, hadamard_ratio(t))


# ---------------- files 03, 04 checks ----------------
from mpmath import cos as _cos, arg as _arg

def check_mertens(sigmas=(1.05, 1.2, 2.0), ts=(0.7, 3.0, 14.13, 21.02)):
    """min over tested points of |z(s)|^3 |z(s+it)|^4 |z(s+2it)|  (>=1 by (*))"""
    return min(abs(zeta(mpf(s))) ** 3 * abs(zeta(mpc(s, t))) ** 4 * abs(zeta(mpc(s, 2 * t)))
               for s in sigmas for t in ts)

def check_trig_identity():
    import math
    return max(abs(3 + 4 * math.cos(x) + math.cos(2 * x) - 2 * (1 + math.cos(x)) ** 2)
               for x in [0.1 * k for k in range(63)])

def check_real_zeta_negative():
    return max(zeta(mpf(x) / 100) for x in range(1, 100))      # must be < 0

def S_via_path(T, steps=4000):
    """pi*S(T) = arg zeta(2+iT) (principal, since Re>0) + unwrapped change of arg along sigma:2->1/2"""
    prev = _arg(zeta(mpc(2, T))); total = prev
    for k in range(1, steps + 1):
        s = mpc(2 - 1.5 * k / steps, T)
        a = _arg(zeta(s)); d = a - prev
        while d > mp.pi: d -= 2 * mp.pi
        while d < -mp.pi: d += 2 * mp.pi
        total += d; prev = a
    return total / mp.pi

def S_via_count(T):
    n = 0
    while zetazero(n + 1).imag <= T: n += 1
    return n - (T / (2 * pi) * log(T / (2 * pi)) - T / (2 * pi) + mpf(7) / 8)

def check_RvM(Ts=(30.0, 60.5, 100.3)):
    return [(T, float(S_via_path(mpf(T))), float(S_via_count(mpf(T)))) for T in Ts]

if __name__ == "__main__":
    print("\n-- files 03/04 --")
    print("3+4cos+cos2 = 2(1+cos)^2 err:", check_trig_identity())
    print("min |z|^3|z|^4|z| (>=1)      :", check_mertens())
    print("max zeta(x), x in (0,1) (<0) :", check_real_zeta_negative())
    print("(T, S via contour path, S via zero count; differ by O(1/T)):")
    for row in check_RvM(): print("  ", row)
