"""Numerical checks for docs/H8-levinson.md (Levinson's theorem in M. Young's form; P(x)=x, Q(x)=1-x).
(1) line identity:  Re( e^{i theta(t)} G(1/2+it) ) = Z(t)/2,   G = zeta - zeta'/f,  f = chi'/chi.
(2) the constant c(R,theta): Young's double integral  vs  the operators (1+d_a/L)(1+d_b/L) applied to
    c(a,b) = 1 + (1/theta) int_0^1 T^{-v(a+b)} dv * int_0^1 (1-a l u)(1-b l u) du   at a=b=-R/L.
(3) the arithmetic sum  S(a,b) = sum_{h,k<=M} mu(h)mu(k)P[h]P[k] g^{1+a+b} h^{-1-b} k^{-1-a}
    vs  (1/l) int_0^1 (1+a l u)(1+b l u) du,   l = log M.
(4) finite T: (1/T) int_T^2T |V psi(sigma0+it)|^2 dt  vs the main term with the exact finite sums S."""
import math, sys, pathlib
import mpmath as mp
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from mollifier import mobius


def f_chi(s):                       # chi'/chi(s)
    return mp.log(mp.pi) - mp.digamma((1 - s) / 2) / 2 - mp.digamma(s / 2) / 2


def line_identity(t):
    s = mp.mpf(1) / 2 + 1j * t
    G = mp.zeta(s) - mp.zeta(s, derivative=1) / f_chi(s)
    W = mp.exp(1j * mp.siegeltheta(t)) * G
    return float(W.real), float(mp.siegelz(t)) / 2, float(W.imag), float(-mp.siegelz(t, derivative=1) / (2 * mp.diff(mp.siegeltheta, t)))


def c_young(R, th):
    """1 + (1/th) int int e^{2Rv} ( d/dx [ e^{R th x} P(x+u) Q(v+th x) ]_{x=0} )^2 du dv,  P=x, Q=1-x."""
    def integrand(u, v):
        d = R * th * u * (1 - v) + (1 - v) - th * u
        return mp.exp(2 * R * v) * d * d
    return float(1 + mp.quad(integrand, [0, 1], [0, 1]) / th)


def c_ab(a, b, th, L):
    l = th * L; s = a + b
    iv = (1 - mp.exp(-s * L)) / (s * L) if abs(s) > 1e-30 else 1
    return 1 + (1 - (a + b) * l / 2 + a * b * l * l / 3) * iv / th


def c_operators(R, th, L=mp.mpf(1000)):
    a0 = -R / L
    F = lambda a, b: c_ab(a, b, th, L)
    Fa = lambda a, b: mp.diff(lambda x: F(x, b), a)
    Fb = lambda a, b: mp.diff(lambda y: F(a, y), b)
    Fab = mp.diff(lambda x: mp.diff(lambda y: F(x, y), a0), a0)
    return float(F(a0, a0) + (Fa(a0, a0) + Fb(a0, a0)) / L + Fab / L ** 2)


def kappa(R, th):
    return 1 - math.log(c_young(R, th)) / R


def S_sum(M, a, b):
    """exact finite sum; a, b real or complex python numbers."""
    mu = mobius(M); l = math.log(M)
    hs = [(h, mu[h] * math.log(M / h) / l) for h in range(1, M + 1) if mu[h]]
    tot = 0
    for h, ch in hs:
        for k, ck in hs:
            g = math.gcd(h, k)
            tot += ch * ck * g ** (1 + a + b) * h ** (-1 - b) * k ** (-1 - a)
    return tot


def S_pred(M, a, b):
    l = math.log(M)
    return (1 + (a + b) * l / 2 + a * b * l * l / 3) / l


def mollified_direct(T, M, R, step=0.05):
    """(1/T) int_T^2T |V psi(sigma0+it)|^2 dt,  V = zeta + zeta'/L,  sigma0 = 1/2 - R/L."""
    mp.mp.dps = 15
    L = math.log(T); s0 = 0.5 - R / L
    mu = mobius(M); l = math.log(M)
    co = [(math.log(h), mu[h] * math.log(M / h) / l / math.sqrt(h)) for h in range(1, M + 1) if mu[h]]
    n = int(T / step); tot = 0.0
    for j in range(n):
        t = T + (j + 0.5) * step
        s = mp.mpc(s0, t)
        V = complex(mp.zeta(s) + mp.zeta(s, derivative=1) / L)
        psi = sum(c * complex(math.cos(t * lh), -math.sin(t * lh)) for lh, c in co)
        tot += abs(V * psi) ** 2
    return tot * step / T


def mollified_main(T, M, R):
    """(1/T) int_T^2T (1+d_a/L)(1+d_b/L)[ zeta(1+a+b) S(a,b) + (t/2pi)^{-a-b} zeta(1-a-b) S(-b,-a) ] dt at a=b=-R/L."""
    mp.mp.dps = 25
    L = mp.log(T); a0 = -R / L
    mu = mobius(M); l = mp.log(M)
    hs = [(h, mu[h] * mp.log(mp.mpf(M) / h) / l) for h in range(1, M + 1) if mu[h]]

    def S(a, b):
        return mp.fsum(ch * ck * mp.mpf(math.gcd(h, k)) ** (1 + a + b) * mp.mpf(h) ** (-1 - b) * mp.mpf(k) ** (-1 - a)
                       for h, ch in hs for k, ck in hs)

    def Xbar(s):                                   # (1/T) int_T^2T (t/2pi)^{-s} dt
        return 2 * mp.pi * ((2 * T / (2 * mp.pi)) ** (1 - s) - (T / (2 * mp.pi)) ** (1 - s)) / ((1 - s) * T)

    def H(a, b):
        return mp.zeta(1 + a + b) * S(a, b) + Xbar(a + b) * mp.zeta(1 - a - b) * S(-b, -a)
    Ha = mp.diff(lambda x: H(x, a0), a0); Hb = mp.diff(lambda y: H(a0, y), a0)
    Hab = mp.diff(lambda x: mp.diff(lambda y: H(x, y), a0), a0)
    return float(H(a0, a0) + (Ha + Hb) / L + Hab / L ** 2)


if __name__ == "__main__":
    for t in (20.0, 100.3, 1000.7):
        print("t=%.1f  Re W=%.8f  Z/2=%.8f   Im W=%.8f  -Z'/(2theta')=%.8f" % ((t,) + line_identity(t)))
    for R, th in ((1.3, 0.5), (1.3, 0.49), (1.2, 0.5), (1.4, 0.5)):
        print(f"R={R} theta={th}: c(Young)={c_young(R, th):.5f}  c(operators)={c_operators(R, th):.5f}  kappa>={kappa(R, th):.5f}")
    for M in (100, 1000, 3000):
        l = math.log(M)
        for a, b in ((0.0, 0.0), (-1.3 / (2 * l), -1.3 / (2 * l)), (0.5 / l, -1.0 / l)):
            print(f"M={M} a*l={a*l:+.2f} b*l={b*l:+.2f}:  l*S={l*S_sum(M, a, b):.4f}   predicted {l*S_pred(M, a, b):.4f}")
    for T, M in ((500, 3),):
        print(f"T={T} M={M} R=1.3: direct {mollified_direct(T, M, 1.3):.4f}   main term {mollified_main(T, M, 1.3):.4f}")
