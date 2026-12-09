"""Checks for docs/S2 (Gutzwiller), Q3 (Berry-Keating), Q4 (Keating-Snaith).
(1) Gutzwiller on the Bolza surface: Gaussian-smoothed density of states in r from closed geodesics.
(2) Berry-Keating: mean of N(T) - N_BK(T) over the first 1000 zeros (expected -1/8).
(3) CUE moments: Toeplitz determinants (exact rationals) vs prod Gamma(j)Gamma(j+2k)/Gamma(j+k)^2.
(4) zeta: second and fourth moments against the leading terms."""
import math, sys, pathlib
from fractions import Fraction
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

# ------------------------------------------------------------------ (1)
def bolza_smoothed_density(rs, s=0.8, Lmax=8.0):
    """sum_j [G(r_j - r) + G(r_j + r)], G(x)=exp(-x^2/(2 s^2)); returns (geometric side, spectral side from
    lambda = 0, 3.8388873 (x3), 5.353601 (x4), 8.249554 (x2), 14.726 (x4), 15.049 (x3)  [literature, from memory])."""
    import selberg_trace as st, mpmath as mp
    ell, chord = st.geodesics_through_F(Lmax)
    out = []
    lits = [(0.0, 1), (3.8388873, 3), (5.353601, 4), (8.249554, 2), (14.726, 4), (15.049, 3)]
    for r in rs:
        h = lambda x: mp.exp(-(x - r) ** 2 / (2 * s * s)) + mp.exp(-(x + r) ** 2 / (2 * s * s))
        ident = 2 * float(mp.quad(lambda x: h(x) * x * mp.tanh(mp.pi * x), [0, 2, 6, 12]))     # Area/4pi = 1
        g = (s / math.sqrt(2 * math.pi)) * 2 * np.cos(r * ell) * np.exp(-s * s * ell ** 2 / 2)
        geo = float((chord * g / (2 * np.sinh(ell / 2))).sum())
        spec = sum(m * complex(h(mp.sqrt(mp.mpf(lam) - 0.25))).real for lam, m in lits)
        out.append((r, ident + geo, spec))
    return out

# ------------------------------------------------------------------ (2)
def bk_constant():
    z = np.loadtxt(HERE.parent / "data" / "zeros_1000.txt")
    z = z[:, -1] if z.ndim > 1 else z
    n = np.arange(1, len(z) + 1)
    nbk = z / (2 * math.pi) * (np.log(z / (2 * math.pi)) - 1) + 1
    return float(np.mean(n - 0.5 - nbk))

# ------------------------------------------------------------------ (3)
def toeplitz_moment(N, k):
    """E_{U(N)} |det(1-U)|^{2k} = det[ c_{i-j} ],  c_j = (-1)^j binom(2k, k+j)  (Heine)."""
    c = lambda j: Fraction((-1) ** abs(j) * math.comb(2 * k, k + j)) if abs(j) <= k else Fraction(0)
    A = [[c(i - j) for j in range(N)] for i in range(N)]
    det = Fraction(1)
    for i in range(N):
        piv = next(r for r in range(i, N) if A[r][i] != 0)
        if piv != i: A[i], A[piv] = A[piv], A[i]; det = -det
        det *= A[i][i]
        for r in range(i + 1, N):
            f = A[r][i] / A[i][i]
            if f: A[r] = [a - f * b for a, b in zip(A[r], A[i])]
    return det

def ks_formula(N, k):
    num = den = 1
    for j in range(1, N + 1):
        num *= math.factorial(j - 1) * math.factorial(j + 2 * k - 1); den *= math.factorial(j + k - 1) ** 2
    return Fraction(num, den)

def f_k(k):
    num = den = 1
    for j in range(k): num *= math.factorial(j); den *= math.factorial(j + k)
    return Fraction(num, den)

# ------------------------------------------------------------------ (4)
def zeta_moments(T, step=0.02):
    from mean_square import _Z
    ts = np.arange(T, 2 * T, step) + step / 2
    z2 = np.array([_Z(t) ** 2 for t in ts])
    return float(z2.mean()), float((z2 ** 2).mean())

if __name__ == "__main__":
    for r, geo, spec in bolza_smoothed_density([0.0, 0.5, 1.0, 1.5, 2.0]):
        print(f"Bolza smoothed density at r={r}: from geodesics {geo:.5f}   from literature eigenvalues {spec:.5f}")
    print(f"Berry-Keating: mean of N - N_BK over 1000 zeros = {bk_constant():.5f}  (expected -0.125)")
    ok = all(toeplitz_moment(N, k) == ks_formula(N, k) for N in range(1, 9) for k in range(1, 5))
    print("Toeplitz determinant = Keating-Snaith product for N<=8, k<=4:", ok, "; e.g. N=5,k=2:", toeplitz_moment(5, 2))
    print("f(k) * (k^2)! for k=1..4:", [int(f_k(k) * math.factorial(k * k)) for k in range(1, 5)])
    for T in (2000, 20000):
        m2, m4 = zeta_moments(T)
        L = math.log(T)
        print(f"T={T}: mean |zeta|^2 on [T,2T] = {m2:.3f} (log T = {L:.3f});  mean |zeta|^4 = {m4:.1f},  log^4 T/(2 pi^2) = {L**4/(2*math.pi**2):.1f}")
