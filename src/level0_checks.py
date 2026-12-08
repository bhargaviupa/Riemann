"""Numerical sanity checks for Level 0 (docs/L0-*.md). Not proofs; they catch typos."""
import cmath, math
import mpmath as mp
from mpmath import mpf, mpc, pi, log, exp, gamma, zeta, euler, nsum, inf, quad, sin, cos

mp.mp.dps = 25

# ---------- L0.1 Abel / Euler-Maclaurin ----------
def frac_integral(s, N=100000):
    """int_1^inf {t} t^{-s-1} dt: exact per-interval sums to N, tail ~ (1/2) N^{-s}/s (avg of {t})."""
    s = mp.mpmathify(s)
    if s == 1:
        term = lambda n: log(1 + mpf(1) / n) - mpf(1) / (n + 1)
    else:
        term = lambda n: ((n + 1) ** (1 - s) - n ** (1 - s)) / (1 - s) - n * (n ** -s - (n + 1) ** -s) / s
    tot = mp.fsum(term(mpf(n)) for n in range(1, N))
    return tot + mpf(N) ** (-s) / (2 * s)

def check_A3(s):
    return abs(zeta(s) - (s / (s - 1) - s * frac_integral(s)))

def check_A4():
    return abs(euler - (1 - frac_integral(mpf(1))))

def check_EM2(f=lambda t: mp.log(1 + t), df=lambda t: 1 / (1 + t), d2f=lambda t: -1 / (1 + t) ** 2, a=0, b=40):
    """A2.2 on [0,40] for f=log(1+t)."""
    B1 = lambda t: (t - mp.floor(t)) - mpf(1) / 2
    P2 = lambda t: ((t - mp.floor(t)) ** 2 - (t - mp.floor(t))) / 2
    lhs = sum(f(n) for n in range(a + 1, b + 1))
    integ = quad(f, [a, b])
    corr = quad(lambda t: P2(t) * d2f(t), list(range(a, b + 1)))
    rhs = integ - B1(b) * f(b) + B1(a) * f(a) + P2(b) * df(b) - P2(a) * df(a) - corr
    return abs(lhs - rhs)

# ---------- L0.2 Euler ----------
def primes_upto(n):
    sv = bytearray([1]) * (n + 1); sv[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
    return [i for i in range(n + 1) if sv[i]]

def check_euler_product(s=mpf(2), N=200000):
    pr = 1
    for p in primes_upto(N): pr *= 1 / (1 - mpf(p) ** (-s))
    return abs(pr - zeta(s))

def check_vonMangoldt(s=mpf(3), N=200000):
    tot = mpf(0)
    for p in primes_upto(N):
        q = p
        while q <= N: tot += log(p) * mpf(q) ** (-s); q *= p
    return abs(tot + mp.diff(zeta, s) / zeta(s))

# ---------- L0.3 Poisson ----------
def check_poisson_cauchy(c=mpf(1)):
    return abs(nsum(lambda n: 1 / (n * n + c * c), [-inf, inf]) - pi / c * mp.coth(pi * c))

def check_gauss_ft(xi=mpf("0.7")):
    ft = quad(lambda y: exp(-pi * y * y) * cos(2 * pi * y * xi), [-inf, 0, inf])
    return abs(ft - exp(-pi * xi * xi))

# ---------- L0.4 Gamma ----------
def check_gauss_limit(s=mpc("0.3", "2"), n=10 ** 5):
    P = mp.factorial(n) * mpf(n) ** s / mp.rf(s, n + 1)
    return abs(P - gamma(s)) / abs(gamma(s))          # O(1/n)

def check_weierstrass(s=mpc("-1.3", "0.8"), N=20000):
    prod = s * exp(euler * s)
    for n in range(1, N + 1): prod *= (1 + s / n) * exp(-s / n)
    return abs(prod - 1 / gamma(s))

def check_digamma_half():
    return abs(mp.digamma(mpf(1) / 2) - (-euler - 2 * log(2)))

def check_reflection_duplication(s=mpc("0.37", "1.9")):
    r = abs(gamma(s) * gamma(1 - s) - pi / sin(pi * s))
    d = abs(gamma(s) * gamma(s + mpf(1) / 2) - 2 ** (1 - 2 * s) * mp.sqrt(pi) * gamma(2 * s))
    return max(r, d)

def check_sine_product(s=mpf("0.37"), N=200000):
    prod = pi * s
    for n in range(1, N + 1): prod *= 1 - s * s / (n * n)
    return abs(prod - sin(pi * s))

def check_stirling():
    """max over test points of |R(s)| * 8 cos^2(theta/2) |s|  (G7 says <= 1)."""
    worst = 0
    for s in [mpc(3, 0), mpc(1, 1), mpc(-3, 2), mpc(0.5, 30), mpc(-10, 0.5), mpc(2, -40), mpc(-20, 5)]:
        th = mp.arg(s)
        R = mp.loggamma(s) - ((s - 0.5) * log(s) - s + log(2 * pi) / 2)
        worst = max(worst, abs(R) * 8 * cos(th / 2) ** 2 * abs(s))
    return worst

def check_G8(s=mpc("0.5", "60")):
    t = s.imag; sg = s.real
    mod = abs(gamma(s)) / (mp.sqrt(2 * pi) * t ** (sg - 0.5) * exp(-pi * t / 2))
    ph = (mp.im(mp.loggamma(s)) - (t * log(t) - t + (sg - 0.5) * pi / 2))
    return abs(mod - 1), abs(ph)

# ---------- L0.5 Perron ----------
def perron_I(y, c=2, T=200):
    f = lambda t: (mpf(y) ** mpc(c, t) / mpc(c, t)).real
    return quad(f, mp.linspace(-T, T, 41)) / (2 * pi)

def check_perron_kernel(c=2, T=200):
    out = []
    for y in (0.5, 0.9, 1.1, 2.0):
        delta = 1 if y > 1 else 0
        err = abs(perron_I(y, c, T) - delta)
        bound = mpf(y) ** c * min(1, 1 / (pi * T * abs(log(mpf(y)))))
        out.append((y, float(err), float(bound)))
    return out

# ---------- L0.7 Jensen / Borel-Caratheodory ----------
def check_jensen():
    zs = [0.4, -0.3j]; R = 1.5
    f = lambda z: (z - 0.4) * (z + 0.3j) * (z - 2) * cmath.exp(z / 2)
    M = 20000
    mean = sum(math.log(abs(f(R * cmath.exp(2j * math.pi * k / M)))) for k in range(M)) / M
    lhs = math.log(abs(f(0)))
    rhs = -sum(math.log(R / abs(a)) for a in zs) + mean
    return abs(lhs - rhs)

def check_borel_caratheodory(R=2.0, r=1.0):
    f = lambda z: cmath.exp(z) + z * z
    th = [2 * math.pi * k / 4000 for k in range(4000)]
    A = max(f(R * cmath.exp(1j * t)).real for t in th)
    Mr = max(abs(f(r * cmath.exp(1j * t))) for t in th)
    bound = 2 * r / (R - r) * A + (R + r) / (R - r) * abs(f(0))
    return Mr, bound

# ---------- L0.8 Hadamard (1/Gamma is order 1; check via G3 done above) ----------

if __name__ == "__main__":
    print("A3 zeta via fractional part (s=2, 1.5+2i, 0.8+1i):",
          [mp.nstr(check_A3(s), 3) for s in (mpf(2), mpc(1.5, 2), mpc(0.8, 1))])
    print("A4 gamma_E = 1-int{t}t^-2:", mp.nstr(check_A4(), 3))
    print("A2.2 Euler-Maclaurin err :", mp.nstr(check_EM2(), 3))
    print("Euler product err (N=2e5):", mp.nstr(check_euler_product(), 3))
    print("-zeta'/zeta vs sum Lambda :", mp.nstr(check_vonMangoldt(), 3))
    print("Poisson sum 1/(n^2+1)     :", mp.nstr(check_poisson_cauchy(), 3))
    print("Gaussian FT               :", mp.nstr(check_gauss_ft(), 3))
    print("Gauss limit rel err n=1e5 :", mp.nstr(check_gauss_limit(), 3))
    print("Weierstrass 1/Gamma       :", mp.nstr(check_weierstrass(), 3))
    print("digamma(1/2)              :", mp.nstr(check_digamma_half(), 3))
    print("reflection/duplication    :", mp.nstr(check_reflection_duplication(), 3))
    print("sine product N=2e5        :", mp.nstr(check_sine_product(), 3))
    print("Stirling max ratio (<=1)  :", mp.nstr(check_stirling(), 3))
    print("G8 |mod-1|, phase err     :", [mp.nstr(x, 3) for x in check_G8()])
    print("Perron (y, err, bound)    :", check_perron_kernel())
    print("Jensen err                :", check_jensen())
    print("Borel-Caratheodory M(r)<=bound:", check_borel_caratheodory())
