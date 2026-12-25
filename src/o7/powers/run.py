"""O7.8: add ONE prime-power term per step, in the order 2, 3, 4, 5, 7, 8, 9, 11, 13, 16, ...

  step 1: (1+2^s)
  step 2: (1+2^s)(1+3^s)
  step 3: (1+2^s+2^2s)(1+3^s)
  step 4: (1+2^s+2^2s)(1+3^s)(1+5^s)   ...

F_N(s) = prod_p (1 + p^(e s) + ... + p^(k_p e s)), with p^k_p the largest power of p among the first N
prime powers. e = +1 is the form as written (p^s); e = -1 the zeta form (p^-s). The exponent at step N is
the partial sum of a series that starts from zero: s_1 = 0, s_N = a_1 + ... + a_(N-1).
"""
import math
import numpy as np
from mpmath import mp, mpf, mpc, power, fabs

mp.dps = 30
GAMMA = [14.134725, 21.022040, 25.010858, 30.424876, 32.935062, 37.586178, 40.918719, 43.327073, 48.005151, 49.773832]


def prime_powers(count):
    out, n = [], 2
    while len(out) < count:
        f = [p for p in range(2, n + 1) if n % p == 0 and all(p % q for q in range(2, int(p ** .5) + 1))]
        if len(f) == 1:
            p = f[0]; k = round(math.log(n, p)); out.append((n, p, k))
        n += 1
    return out


PP = prime_powers(200)


def exponents(N):
    """{p: k_p} after N steps."""
    d = {}
    for n, p, k in PP[:N]:
        d[p] = k
    return d


def F(s, N, e=-1):
    out = mpf(1)
    for p, k in exponents(N).items():
        x = power(p, e * s)
        out *= sum(power(x, j) for j in range(k + 1))
    return out


def floor_bound(sigma, N, e=-1):
    """|1+x+...+x^k| = |1-x^(k+1)|/|1-x| >= |1-r^(k+1)|/(1+r), r = p^(e sigma); > 0 unless sigma = 0."""
    out = mpf(1)
    for p, k in exponents(N).items():
        r = power(p, e * sigma)
        out *= fabs(1 - r ** (k + 1)) / (1 + r)
    return out


def zeros_on_axis(N, T):
    """All zeros of F_N with 0 < Im s <= T. They lie on Re s = 0 (for e = +1 and e = -1 alike):
    1+x+...+x^k = 0 iff x^(k+1) = 1, x != 1, so |x| = 1, i.e. Re s = 0, and t = 2 pi j / ((k+1) log p)."""
    z = []
    for p, k in exponents(N).items():
        step = 2 * math.pi / ((k + 1) * math.log(p))
        j = 1
        while j * step <= T:
            if j % (k + 1):
                z.append((j * step, p, k))
            j += 1
    return sorted(z)


def min_on_line(sigma, N, e=-1, T=60.0, dt=0.002):
    ts = np.arange(dt, T, dt)
    y = np.zeros_like(ts)
    for p, k in exponents(N).items():
        x = p ** (e * sigma) * np.exp(1j * e * ts * math.log(p))
        y += np.log(np.abs(sum(x ** j for j in range(k + 1))))
    i = int(np.argmin(y))
    return ts[i], math.exp(y[i])


if __name__ == "__main__":
    print("order of terms:", ", ".join(f"{p}^{k}s" if k > 1 else f"{p}^s" for n, p, k in PP[:16]), "...")
    print("\nbrackets at each step:")
    for N in range(1, 9):
        print(f"  step {N}: " + "".join(f"(1+" + "+".join(f"{p}^{j}s" if j > 1 else f"{p}^s" for j in range(1, k + 1)) + ")"
                                        for p, k in exponents(N).items()))

    terms = [mpf(1) / 3 ** k for k in range(1, 40)]
    S = [mpf(0)] + [sum(terms[:m]) for m in range(1, 39)]      # starts from zero
    print("\nseries 1/3 + 1/9 + ... starting from zero: s_1 = 0, s_2 = 1/3, s_3 = 4/9, ...")
    print(f"{'N':>3} {'last term':>9} {'s_N':>9} {'F_N(s_N), p^s':>16} {'F_N(s_N), p^-s':>16} "
          f"{'min_t|F_N(s_N+it)|, p^-s':>26} {'floor':>10} {'zeros with t<=60, all on Re s=0':>32}")
    for N in range(1, 31):
        n, p, k = PP[N - 1]
        s = S[N - 1]
        a, b = F(s, N, +1), F(s, N, -1)
        if s == 0:
            z = zeros_on_axis(N, 60)
            mn = "0 (exact zeros)"; fl = "0"
        else:
            t0, v = min_on_line(float(s), N, -1)
            mn = f"{v:.4g} at t={t0:.3f}"; fl = mp.nstr(floor_bound(s, N, -1), 4)
        nz = len(zeros_on_axis(N, 60))
        print(f"{N:>3} {str(p)+'^'+str(k) if k > 1 else str(p):>9} {mp.nstr(s, 6):>9} {mp.nstr(a, 8):>16} {mp.nstr(b, 8):>16} "
              f"{mn:>26} {fl:>10} {nz:>32}")

    print("\nstep 1 at s = 0 + it (the series starts from zero): zeros of 1+2^s at t = (2j+1) pi / log 2:",
          [round(t, 4) for t, p, k in zeros_on_axis(1, 60)])
    print("check |F_1(i t)| at the first one:", mp.nstr(fabs(F(mpc(0, mp.pi / mp.log(2)), 1, +1)), 3))

    print("\nzeros on Re s = 0 at step 30 nearest each zeta ordinate (no relation expected):")
    Z = zeros_on_axis(30, 60)
    for g in GAMMA[:6]:
        t, p, k = min(Z, key=lambda z: abs(z[0] - g))
        print(f"  gamma = {g:9.4f}: nearest axis zero t = {t:8.4f} (bracket of {p}, k = {k}), gap {t - g:+.4f};"
              f"  mean spacing of axis zeros near there {60 / len(Z):.3f}")

    print("\nsame step structure with brackets 1 + p^(1/2-s) + p^(2(1/2-s)) + ...: zeros are exactly on Re s = 1/2,")
    print("at s = 1/2 + 2 pi i j/((k+1) log p); e.g. step 1 (1 + 2^(1/2-s)) vanishes at 1/2 + i pi/log 2 =",
          mp.nstr(fabs(1 + power(2, mpf(1) / 2 - mpc(0.5, mp.pi / mp.log(2)))), 3))
