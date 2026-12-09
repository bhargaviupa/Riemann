"""Checks for docs/O2-hilbert-polya-and-bbm.md and docs/O3-moments-lower-bound.md."""
import math
import mpmath as mp

# ---------------------------------------------------------------- Bender-Brody-Mueller, formal identities
def bbm_checks(dps=30):
    """psi_z(x) = -zeta(z, x+1).  (i) psi(x) - psi(x-1) = x^{-z};  (ii) psi_z(0) = -zeta(z);
    (iii) psi_z(x) (z-1) x^{z-1} -> -1 as x -> infinity, so |psi|^2 ~ x^{2-2 Re z}/|z-1|^2 (not in L^2 for Re z <= 3/2);
    (iv) at a trivial zero z = -2 the boundary value psi(0) vanishes too and the formal eigenvalue i(2z-1) = -5i is not real."""
    mp.mp.dps = dps
    psi = lambda z, x: -mp.zeta(z, x + 1)
    out = {}
    z = mp.zetazero(1); zs = (z, mp.mpc(0.3, 2.0), mp.mpf(-2))
    out["difference"] = max(abs(psi(w, x) - psi(w, x - 1) - mp.power(x, -w)) for w in zs for x in (mp.mpf("1.5"), mp.mpf(7), mp.mpf("123.25")))
    out["boundary_at_zero_of_zeta"] = abs(psi(z, 0)); out["boundary_at_trivial_zero"] = abs(psi(mp.mpf(-2), 0))
    x = mp.mpf(10) ** 8
    out["growth"] = max(abs(psi(w, x) * (w - 1) * mp.power(x, w - 1) + 1) for w in (z, mp.mpc(0.3, 2.0)))
    # (x p + p x) x^{-z} = -i (2 x d/dx + 1) x^{-z} = i (2z - 1) x^{-z}
    x = mp.mpf(3); f = lambda y: mp.power(y, -z)
    out["xp_eigen"] = abs(-1j * (2 * x * mp.diff(f, x) + f(x)) - 1j * (2 * z - 1) * f(x))
    out["formal_eigenvalue_trivial_zero"] = 1j * (2 * (-2) - 1)
    return out

# ---------------------------------------------------------------- lower bound for moments (Theorem ML)
def d_trunc(k, N):
    """beta(b) = number of k-tuples (n_1..n_k), n_i <= N, with product b."""
    cur = {1: 1}
    for _ in range(k):
        nxt = {}
        for b, c in cur.items():
            for n in range(1, N + 1): nxt[b * n] = nxt.get(b * n, 0) + c
        cur = nxt
    return cur

_CACHE = {}
def _zeta_grid(T, step):
    """zeta(1/2+it) on the midpoint grid of [T, 2T], from Z(t) (Riemann-Siegel, mean_square._Z) and theta(t)."""
    import numpy as np, sys, pathlib
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    from mean_square import _Z
    if (T, step) not in _CACHE:
        ts = np.arange(T, 2 * T, step) + step / 2
        th = np.array([float(mp.siegeltheta(t)) for t in ts])
        _CACHE[(T, step)] = (ts, np.array([_Z(t) for t in ts]) * np.exp(-1j * th))
    return _CACHE[(T, step)]

def moment_chain(T, k, N, step=0.05):
    """Returns (I, S1, S2, main1, main2):  I = int_T^2T |zeta|^{2k},  S1 = int zeta A^{k-1} conj(A)^k,  S2 = int |A|^{2k},
    A(t) = sum_{n<=N} n^{-1/2-it};  main1 = T sum_b beta(b)/b sum_{a|b} alpha(a),  main2 = T sum_b beta(b)^2/b.
    Hoelder: I >= |S1|^{2k} / S2^{2k-1}."""
    import numpy as np
    mp.mp.dps = 15
    ts, zeta = _zeta_grid(T, step)
    A = sum(n ** -0.5 * np.exp(-1j * ts * math.log(n)) for n in range(1, N + 1))
    I = float((abs(zeta) ** (2 * k)).sum() * step)
    S1 = complex((zeta * A ** (k - 1) * np.conj(A) ** k).sum() * step)
    S2 = float((abs(A) ** (2 * k)).sum() * step)
    beta, alpha = d_trunc(k, N), d_trunc(k - 1, N)
    main1 = T * sum(c / b * sum(ca for a, ca in alpha.items() if b % a == 0) for b, c in beta.items())
    main2 = T * sum(c * c / b for b, c in beta.items())
    return I, S1, S2, main1, main2

def binomial_injection(kmax=5, amax=8):
    """d_k(p^a)^2 <= d_{k^2}(p^a):  C(a+k-1, a)^2 <= C(a+k^2-1, a)."""
    return all(math.comb(a + k - 1, a) ** 2 <= math.comb(a + k * k - 1, a) for k in range(1, kmax + 1) for a in range(amax + 1))

if __name__ == "__main__":
    for key, v in bbm_checks().items(): print(f"BBM {key}: {mp.nstr(v, 4)}")
    print("d_k(p^a)^2 <= d_{k^2}(p^a) for k<=5, a<=8:", binomial_injection())
    for T, k, N in ((2000, 1, 3), (2000, 2, 3), (2000, 3, 2), (2000, 3, 3), (2000, 3, 6)):
        I, S1, S2, m1, m2 = moment_chain(T, k, N)
        lb = abs(S1) ** (2 * k) / S2 ** (2 * k - 1)
        print(f"T={T} k={k} N={N}: I={I:.4g}  |S1|={abs(S1):.4g} (diagonal {m1:.4g})  S2={S2:.4g} (diagonal {m2:.4g})  "
              f"Hoelder lower bound {lb:.4g} = {lb / I:.3f} of I")
