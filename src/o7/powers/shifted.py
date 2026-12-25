"""O7.8c: the one-term-per-step products with every bracket moved to 1/2:

  (1 + 2^(1/2-s)),  (1 + 2^(1/2-s))(1 + 3^(1/2-s)),  (1 + 2^(1/2-s) + 2^(2(1/2-s)))(1 + 3^(1/2-s)), ...

G_N(s) = F_N(s - 1/2) with F_N the p^-s products of run.py, so every zero of every step lies on Re s = 1/2,
at s = 1/2 + 2 pi i j/((k+1) log p), (k+1) not dividing j.  A step has an exact zero iff s_N = 1/2."""
import math
from fractions import Fraction as Fr
from mpmath import mp, mpf, mpc, fabs
from run import exponents, zeros_on_axis, floor_bound, F, PP
from alternating import min_over_t, partial_sums_from_zero

T = 60.0
GAMMA = [14.134725, 21.022040, 25.010858, 30.424876, 32.935062, 37.586178]
HALF = Fr(1, 2)


def G(s, N):
    return F(s - mpf(1) / 2, N, -1)


SERIES = {
    "S1: 1/2 + (1/2 - 1/2 + 1/4 - 1/4 + 1/8 - 1/8 + ...)  -> 1/2": [HALF + e for e in partial_sums_from_zero(
        [x for k in range(1, 21) for x in (Fr(1, 2 ** k), -Fr(1, 2 ** k))])],
    "S2: 1/3 + 1/9 + 1/27 + ... (the original example)  -> 1/2": partial_sums_from_zero([Fr(1, 3 ** k) for k in range(1, 40)]),
    "S3: 2/3 - 2/9 + 2/27 - ...  -> 1/2": partial_sums_from_zero([Fr(2, 3) * Fr(-1, 3) ** k for k in range(40)]),
}

if __name__ == "__main__":
    for name, S in SERIES.items():
        print(f"\n{name}")
        print(f"{'N':>3} {'term added':>10} {'s_N':>12} {'exact zero?':>11} {'min over t of |G_N(s_N+it)|':>34} {'G_N(s_N), real':>15}")
        for N in range(1, 31):
            s = S[N - 1]
            n, p, k = PP[N - 1]
            term = f"{p}^{k}" if k > 1 else str(p)
            real = float(G(mpf(s.numerator) / s.denominator, N))
            if s == HALF:
                t0 = zeros_on_axis(N, T)[0][0]
                chk = float(fabs(G(mpc(0.5, t0), N)))
                print(f"{N:>3} {term:>10} {'1/2':>12} {'YES':>11} {f'0 at t={t0:.4f} (|G|={chk:.0e})':>34} {real:>15.6g}")
            else:
                t0, v = min_over_t(float(s) - 0.5, N, -1)
                print(f"{N:>3} {term:>10} {float(s):>12.6g} {'no':>11} {f'{v:.4g} at t={t0:.4f}':>34} {real:>15.6g}")

    print("\nzeros of G_30 on Re s = 1/2 nearest the zeta ordinates:")
    Z = zeros_on_axis(30, T)
    for g in GAMMA:
        t, p, k = min(Z, key=lambda z: abs(z[0] - g))
        print(f"  gamma = {g:9.4f}: nearest zero 1/2 + {t:.4f} i (from the bracket of {p}), gap {t - g:+.4f}")
    print(f"  {len(Z)} zeros with t <= {T:.0f}; mean spacing {T / len(Z):.3f}; zeta has 13 zeros there")

    print("\nwhat the brackets tend to as more powers are added: for Re s > 1/2, 1 + x + ... + x^k -> 1/(1 - x)")
    print("with x = p^(1/2-s), so the full product is the Euler product of zeta(s - 1/2), whose zeros are at")
    print("1/2 + rho = 1 + i gamma (real part 1), not on Re s = 1/2. Check: |G_N(1 + 14.1347 i)| for growing N:")
    for N in (10, 50, 100, 200):
        print(f"  N = {N:>3}: |G_N(1 + i gamma_1)| = {float(fabs(G(mpc(1, GAMMA[0]), N))):.4f}")
