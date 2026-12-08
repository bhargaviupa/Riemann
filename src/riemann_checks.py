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
