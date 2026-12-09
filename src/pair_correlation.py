"""Checks for docs/Q2 (Montgomery 1973).
(1) Explicit formula (RH form), x>=1, t real:
  2 sum_gamma x^{i gamma}/(1+(t-gamma)^2) = -x^{-1/2}[sum_{n<=x} L(n)(x/n)^{-1/2+it} + sum_{n>x} L(n)(x/n)^{3/2+it}]
        - x^{-1+it} zeta'/zeta(-1/2+it) + x^{1/2} K(1/2-it) - x^{-1/2} sum_k x^{-2k} K(-2k-1/2-it),   K(w)=2/(1-w^2).
(2) F(alpha) = ((T/2pi) log T)^{-1} sum_{0<gamma,gamma'<=T} T^{i alpha (gamma-gamma')} w(gamma-gamma'), w(u)=4/(4+u^2),
    against alpha + T^{-2 alpha} log T."""
import math, cmath, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import zeros_data
from orbit_sum import lambda_table

def K(w): return 2 / (1 - w * w)

def explicit_sides(x, t, g, nmax=400000):
    import mpmath as mp
    lhs = 2 * sum(2 * (cmath.exp(1j * gm * math.log(x)) / (1 + (t - gm) ** 2)
                       + cmath.exp(-1j * gm * math.log(x)) / (1 + (t + gm) ** 2)) / 2 for gm in g)
    L = lambda_table(nmax)
    B = sum(L[n] * (x / n) ** (-0.5 + 1j * t) for n in range(2, int(x) + 1) if L[n]) \
      + sum(L[n] * (x / n) ** (1.5 + 1j * t) for n in range(int(x) + 1, nmax) if L[n])
    s = mp.mpc(-0.5, t)
    zl = complex(mp.diff(mp.zeta, s) / mp.zeta(s))
    rhs = -x ** -0.5 * B - x ** (-1 + 1j * t) * zl + x ** 0.5 * K(0.5 - 1j * t) \
          - x ** -0.5 * sum(x ** (-2 * k) * K(-2 * k - 0.5 - 1j * t) for k in range(1, 40))
    return lhs, rhs

def F(alpha, g):
    T = g[-1]; lt = math.log(T); n = len(g); s = 0.0
    for i in range(n):
        gi = g[i]
        for j in range(i + 1, n):
            d = g[j] - gi
            if d > 400: break
            s += 2 * math.cos(alpha * lt * d) * 4 / (4 + d * d)
    return (s + n) / (T / (2 * math.pi) * lt)

if __name__ == "__main__":
    g = zeros_data.load(1000)
    for x, t in ((7.5, 30.0), (50.5, 100.0)):
        l, r = explicit_sides(x, t, g)
        print(f"x={x} t={t}: zero side {l:.5f}  prime side {r:.5f}")
    T = g[-1]
    for a in (0.0, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.0, 1.5, 2.0):
        print(f"alpha={a}: F={F(a, g):.4f}  alpha + T^(-2a) log T = {a + T ** (-2 * a) * math.log(T):.4f}")

def F_predicted(alpha, T):
    """finite-T form of the main terms in the proof: [x^-2 int_0^T log^2(tau/2pi) dt + (T/x) sum b_n^2] / (T log T)"""
    x = T ** alpha; L = lambda_table(int(60 * x) + 10)
    sb = sum(L[n] ** 2 * (n / x if n <= x else (x / n) ** 3) for n in range(2, len(L)))
    N = 4000; m2 = sum(math.log(((k + 0.5) * T / N + 2) / (2 * math.pi)) ** 2 for k in range(N)) * T / N
    return (m2 / x ** 2 + T * sb / x) / (T * math.log(T))
