"""Checks of statements in S. M. Gonek, "Finite Euler products and the Riemann Hypothesis"
(arXiv:0704.3448v1, 2007); see docs/O5-gonek-finite-euler-products.md.

zeta_X(s) = P_X(s) + chi(s) P_X(conj s),  P_X(s) = exp(sum_{n<=X^2} Lambda_X(n) / (n^s log n)).
On the critical line its zeros are the solutions of F_X(t) = pi (mod 2 pi), with
F_X(t) = -arg chi(1/2+it) + 2 arg P_X(1/2+it) = 2 theta(t) - 2 f_X(t).
Sanity-level numerics only.
"""
import math
from mpmath import mp, mpf, mpc, siegeltheta, zetazero, findroot, expint, pi, zeta, gamma, power, exp, log

mp.dps = 20


def prime_powers(limit):
    """[(n, log p)] for prime powers n = p^k <= limit."""
    sieve = bytearray([1]) * (limit + 1)
    out = []
    for p in range(2, limit + 1):
        if sieve[p]:
            for m in range(p * p, limit + 1, p):
                sieve[m] = 0
            q = p
            while q <= limit:
                out.append((q, math.log(p)))
                q *= p
    return sorted(out)


def weights(X, smooth=True):
    """[(log n, Lambda_X(n)/log n)]; Gonek's weights if smooth, sharp cutoff at X otherwise."""
    if not smooth:
        return [(math.log(n), lp / math.log(n)) for n, lp in prime_powers(int(X))]
    L = math.log(X)
    out = []
    for n, lp in prime_powers(int(X * X)):
        ln = math.log(n)
        w = lp if n <= X else lp * (2 - ln / L)
        out.append((ln, w / ln))
    return out


def f_X(t, W):
    """f_X(t) = -arg P_X(1/2+it) = sum Lambda_X(n) sin(t log n) / (sqrt(n) log n)."""
    t = float(t)
    return sum(w * math.sin(t * ln) * math.exp(-ln / 2) for ln, w in W)


def F2(z):
    E2 = lambda w: expint(2, w) / w
    return 2 * E2(2 * z) - E2(z)


def half_phase(t, W, X=None, star=False):
    """F_X(t)/2 (or F*_X(t)/2 with Gonek's pole correction)."""
    v = siegeltheta(t) - f_X(t, W)
    if star:
        v -= F2(mpc(-0.5, t) * math.log(X)).imag
    return v


def zeros_near(X, count=10, smooth=True, star=False):
    """Differences (zero of zeta_X) - (zero of zeta) for the first `count` zeros."""
    W = weights(X, smooth)
    out = []
    for k in range(1, count + 1):
        g = zetazero(k).imag
        target = (k - mpf(3) / 2) * pi          # F/2 = pi/2 (mod pi), branch of the k-th zero
        r = findroot(lambda t: half_phase(t, W, X, star) - target, g, solver="secant", tol=1e-10)
        out.append(float(r - g))
    return out


def chi(s):
    return power(pi, s - mpf(1) / 2) * gamma((1 - s) / 2) / gamma(s / 2)


def chi_modulus_check():
    """Lemma: |chi(sigma+it)| = 1 in the strip, t large, only on sigma = 1/2."""
    rows = []
    for t in (6.3, 10, 50):
        rows.append((t, [float(abs(chi(mpc(s, t)))) for s in (0.3, 0.5, 0.7)]))
    return rows


def zeta_X_abs(t, X):
    """|zeta_X(1/2+it)| = |P_X| |1 + exp(-i F_X)|, to compare with 2|zeta(1/2+it)|."""
    W = weights(X)
    logP = sum(w * math.cos(t * ln) * math.exp(-ln / 2) for ln, w in W)
    F = 2 * half_phase(t, W)
    return float(exp(logP) * abs(1 + exp(-1j * F))), float(2 * abs(zeta(mpc(0.5, t))))


if __name__ == "__main__":
    print("|chi(sigma+it)| at sigma = 0.3, 0.5, 0.7:")
    for t, r in chi_modulus_check():
        print("  t=%5.1f  " % t + "  ".join("%.4f" % x for x in r))
    for label, kw in (("sharp cutoff at X", dict(smooth=False)),
                      ("Gonek weights", dict(smooth=True)),
                      ("Gonek weights + pole correction", dict(smooth=True, star=True))):
        print("zeros of zeta_X minus zeros of zeta, first 10, " + label)
        for X in (3, 10, 30, 100, 300):
            d = zeros_near(X, **kw)
            print("  X=%4d  max|d|=%.4f  mean|d|=%.4f" % (X, max(map(abs, d)), sum(map(abs, d)) / len(d)))
    print("|zeta_X(1/2+it)| against 2|zeta(1/2+it)| at X=300:")
    for t in (16.0, 18.0, 23.0, 27.5, 114.0):
        a, b = zeta_X_abs(t, 300)
        print("  t=%6.1f  %.4f  %.4f" % (t, a, b))
