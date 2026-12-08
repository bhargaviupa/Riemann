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
from mpmath import cos as _cos, arg as _arg, cos, cosh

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


# ---------------- file 05 checks ----------------
from mpmath import zetazero as _zz

def Psi0(x):
    tot = mpf(0)
    for n in range(2, int(x) + 1):
        for p in primes_upto_small(n):
            q = p
            while q <= n:
                if q == n: tot += log(p)
                q *= p
    return tot

def primes_upto_small(n):
    return [p for p in range(2, n + 1) if all(p % d for d in range(2, int(p ** .5) + 1)) and n % p == 0]

def Psi_direct(x):
    s = mpf(0); n = 2
    while n < x:
        for p in range(2, n + 1):
            if n % p == 0:
                m = n
                while m % p == 0: m //= p
                if m == 1: s += log(p)
                break
        n += 1
    return s

def explicit(x, nzeros):
    x = mpf(x)
    zs = sum(2 * ((x ** zetazero(k)) / zetazero(k)).real for k in range(1, nzeros + 1))
    return x - zs - log(2 * pi) - log(1 - x ** -2) / 2

def check_explicit(xs=(10.5, 30.3, 100.7), counts=(25, 100, 200)):
    out = []
    for x in xs:
        exact = Psi_direct(x)
        out.append((x, float(exact), [float(abs(explicit(x, k) - exact)) for k in counts]))
    return out

def check_zeta_logderiv_at_0():
    return abs(mp.diff(zeta, 0) / zeta(0) - log(2 * pi)), abs(zeta(0) + mpf(1) / 2)

def check_asym_FE(s=mpc("0.3", "2.5")):
    return abs(zeta(1 - s) - 2 * (2 * pi) ** (-s) * mp.cos(pi * s / 2) * gamma(s) * zeta(s))

def check_partial_fractions(t=60.0, sig=0.3):
    s = mpc(sig, t)
    lhs = mp.diff(zeta, s) / zeta(s)
    k = 1; part = mpc(0)
    while True:
        r = zetazero(k)
        if r.imag > t + 1: break
        if r.imag > t - 1: part += 1 / (s - r) + 1 / (s - r.conjugate())  # both rho and rho-bar if near
        k += 1
    # only zeros with 0<gamma give |t-gamma|<1; conjugates have gamma<0 so |t-(-gamma)|>1 for t>2
    part = sum(1 / (s - zetazero(j)) for j in range(1, k) if abs(t - zetazero(j).imag) < 1)
    return abs(lhs - part), float(log(t))

if __name__ == "__main__":
    print("\n-- file 05 --")
    print("zeta'/zeta(0)-log2pi, zeta(0)+1/2:", check_zeta_logderiv_at_0())
    print("asymmetric FE error     :", check_asym_FE())
    print("partial fractions |diff|, log t:", check_partial_fractions())
    print("explicit formula (x, Psi0(x), |err| with 25/100/200 zeros):")
    for r in check_explicit(): print("  ", r)


# ---------------- files 06, H1, H2 checks ----------------
def sieve_theta(N):
    sv = bytearray([1]) * (N + 1); sv[0:2] = b"\x00\x00"
    for i in range(2, int(N ** .5) + 1):
        if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
    return [i for i in range(2, N + 1) if sv[i]]

def check_PNT(N=2_000_000):
    import math
    pr = sieve_theta(N)
    th = 0.0; integ = 0.0; prev = 1.0; ratios = {}
    marks = {10**4, 10**5, 10**6}
    cnt = 0
    for p in pr:
        integ += th * (1 / prev - 1 / p) - math.log(p / prev)
        th += math.log(p); prev = float(p); cnt += 1
    E = sum(math.log(p) / (p * (p - 1)) for p in pr)
    pred = -1 - float(euler) - E
    x = pr[-1]
    return {"theta/x": th / x, "pi*log/x": cnt * math.log(x) / x, "int (theta-x)/x^2 to N": integ, "predicted -1-gamma-E": pred}

def check_chebyshev(N=200000):
    import math
    pr = sieve_theta(N); th = 0.0; worst = 0.0
    for p in pr:
        th += math.log(p); worst = max(worst, th / p)
    return worst, 2 * math.log(4)

def check_ReXiPrimeOverXi(s=mpc("1.5", "5"), nz=200):
    lhs = mp.diff(lambda z: log(xi(z)), s).real
    rhs = mpf(0)
    for k in range(1, nz + 1):
        r = zetazero(k)
        rhs += (1 / (s - r)).real + (1 / (s - r.conjugate())).real
    T = r.imag
    tail = 2 * (s.real - mpf(1) / 2) * (log(T / (2 * pi)) + 1) / (2 * pi * T)   # sum_{gamma>T} 2(sigma-1/2)/gamma^2
    return lhs, rhs, rhs + tail

def check_3_4_1_logderiv():
    d = lambda s: -mp.diff(zeta, s) / zeta(s)
    vals = []
    for sg in (1.05, 1.3):
        for t in (0.5, 5.0, 14.13, 33.3):
            vals.append(3 * d(mpf(sg)).real + 4 * d(mpc(sg, t)).real + d(mpc(sg, 2 * t)).real)
    return min(vals)

def Phi_real(u, N=12):
    u = mpmathify(u)
    return mp.fsum((4 * pi ** 2 * n ** 4 * exp(9 * u / 2) - 6 * pi * n ** 2 * exp(5 * u / 2)) * exp(-pi * n ** 2 * exp(2 * u)) for n in range(1, N))

mpmathify = mp.mpmathify

def check_Xi_integral(ts=(0, 5, 14.134725141734693)):
    return [(t, float(abs(2 * quad(lambda u: Phi_real(u) * cos(t * u), [0, 1, 3]) - xi(mpc(0.5, t)).real))) for t in ts]

def check_Phi_ialpha(alphas=(0.3, 0.6)):
    out = []
    for a in alphas:
        lhs = Phi_real(mpc(0, a))
        rhs = quad(lambda t: xi(mpc(0.5, t)).real * mp.cosh(a * t), [0, 10, 25, 60]) / pi
        out.append((a, complex(lhs), float(rhs)))
    return out

def Phi_boundary(a, N=400):
    return abs(Phi_real(mpc(0, a), N=N))

def check_Z_real(ts=(10.0, 50.0, 123.4)):
    return max(abs((exp(1j * (mp.im(mp.loggamma(mpc(0.25, t / 2))) - t / 2 * log(pi))) * zeta(mpc(0.5, t))).imag) for t in ts)

if __name__ == "__main__":
    print("\n-- files 06 / H1 / H2 --")
    print("PNT data:", check_PNT())
    print("Chebyshev max theta(p)/p vs 2log4:", check_chebyshev())
    print("Re xi'/xi vs sum Re 1/(s-rho):", check_ReXiPrimeOverXi())
    print("min of 3-4-1 log-derivative combo (>=0):", check_3_4_1_logderiv())
    print("Xi integral errors:", check_Xi_integral())
    print("Phi(i alpha) vs (1/pi) int Xi cosh:", check_Phi_ialpha())
    print("|Phi(i alpha)| near pi/4 (should -> 0):", [(a, float(Phi_boundary(a))) for a in (0.5, 0.65, 0.72, 0.76, 0.775)])
    print("Im Z(t) (should be 0):", check_Z_real())


# ---------------- file E1 checks (Li coefficients) ----------------
def li_from_zeros(nmax=5, nz=200):
    lam1 = 1 + euler / 2 - log(4 * pi) / 2
    zs = [zetazero(k) for k in range(1, nz + 1)]
    out = []
    for n in range(1, nmax + 1):
        tot = mpf(0)
        for r in zs:
            for rho in (r, r.conjugate()):
                w = 1 - 1 / rho
                tot += (1 - w ** n - n * (1 - w)).real
        out.append(n * lam1 + tot)
    T = zs[-1].imag
    tail = 2 * (log(T / (2 * pi)) + 1) / (2 * pi * T)          # sum over gamma>T of 2/gamma^2
    out = [v + mp.binomial(n + 1, 2) * tail for n, v in enumerate(out)]   # tail of -C(n,2) Re(1/rho^2)
    return out, T

def li_from_derivative(n):
    xi_safe = lambda s: mpf(1) / 2 if s == 1 else xi(s)       # removable singularity: xi(1)=1/2
    f = lambda s: s ** (n - 1) * log(xi_safe(s))
    return mp.diff(f, 1, n) / mp.factorial(n - 1)

def check_Li(nmax=5):
    a, T = li_from_zeros(nmax)
    b = [li_from_derivative(n) for n in range(1, nmax + 1)]
    return [(n + 1, float(a[n]), float(b[n].real)) for n in range(nmax)], float(T)

if __name__ == "__main__":
    print("\n-- file E1 --")
    print("(n, lambda_n from 200 zeros, lambda_n from derivative formula), height T:", check_Li())


# ---------------- file 05b checks ----------------
from mpmath import li as _li, ei as _ei, quad as _quad

def mobius(n):
    r, m, p = 1, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            r = -r
        p += 1
    return -r if m > 1 else r

def J_exact(x):
    s = mpf(0)
    for n in range(2, int(x) + 1):
        for p in range(2, n + 1):
            if n % p == 0:
                m = n
                while m % p == 0: m //= p
                if m == 1:
                    k = 0; q = 1
                    while q < n: q *= p; k += 1
                    s += mpf(1) / k
                break
    return s

_zlist = None
def zeros_list(N):
    global _zlist
    if _zlist is None or len(_zlist) < N:
        import zeros_data
        g = zeros_data.load(1000)
        _zlist = [mpc(0.5, v) for v in g]
    return _zlist[:N]

def J_riemann(x, N):
    x = mpf(x)
    zs = zeros_list(N)
    tail = _quad(lambda t: 1 / (t * (t * t - 1) * log(t)), [x, 2 * x, mp.inf]) if x > 1 else 0
    return _li(x) - 2 * sum(_ei(r * log(x)).real for r in zs) - log(2) + tail

def C0_check(N=1000):
    zs = zeros_list(N)
    S = 2 * sum((_ei(r * log(2)) - 2 ** r / (r * log(2))).real for r in zs)
    C0 = -_li(2) + (2 - log(2 * pi) - log(mpf(3) / 4) / 2) / log(2) + S
    I = _quad(lambda t: 1 / (t * (t * t - 1) * log(t)), [2, 4, mp.inf])
    return C0 - I, -log(2)

def pi_riemann(x, N):
    return sum(mpf(mobius(n)) / n * J_riemann(mpf(x) ** (mpf(1) / n), N) for n in range(1, int(mp.log(x, 2)) + 1))

def pi_exact(x):
    return sum(1 for n in range(2, int(x) + 1) if all(n % d for d in range(2, int(n ** .5) + 1)))

def check_truncated(xs=(50.5, 200.3), Ts=(30, 100, 400)):
    out = []
    for x in xs:
        ex = Psi_direct(x)
        for T in Ts:
            zs = [r for r in zeros_list(1000) if r.imag < T]
            val = x - 2 * sum(((mpf(x) ** r) / r).real for r in zs) - log(2 * pi) - log(1 - mpf(x) ** -2) / 2
            out.append((x, T, float(abs(val - ex)), float(x * log(x * T) ** 2 / T)))
    return out

if __name__ == "__main__":
    print("\n-- file 05b --")
    print("Truncated formula (x, T, |error|, x log^2(xT)/T):")
    for r in check_truncated(): print("  ", r)
    print("C0 - int_2^inf vs -log 2 (1000 zeros):", C0_check())
    for x in (100.5, 1000.5):
        print("x=", x, " J exact", float(J_exact(x)), " J Riemann (N=0,100,1000):", [float(J_riemann(x, N)) for N in (0, 100, 1000)])
    for x in (100.5, 1000.5, 10000.5):
        print("x=", x, " pi exact", pi_exact(x), " pi_Riemann (N=0,50,300,1000):", [float(pi_riemann(x, N)) for N in (0, 50, 300, 1000)], " li:", float(_li(x)))


# ---------------- files H4, E2 checks ----------------
def check_convexity(Ts=(50, 200, 800, 3000), step=0.25):
    """sup over t in [T/2, T] of |zeta(1/2+it)| / t^(1/4) (convexity says bounded; Lindelof says -> 0 like t^(-1/4+eps))."""
    out = []
    for T in Ts:
        m = 0.0; t = T / 2
        while t <= T:
            m = max(m, float(abs(zeta(mpc(0.5, t))) / mpf(t) ** 0.25)); t += step
        out.append((T, round(m, 4)))
    return out

def check_chi_size(sig=-0.1, ts=(10.0, 100.0, 1000.0)):
    chi = lambda s: pi ** (s - 0.5) * gamma((1 - s) / 2) / gamma(s / 2)
    return [float(abs(chi(mpc(sig, t))) / mpf(t / (2 * pi)) ** (0.5 - sig)) for t in ts]   # -> 1

def mertens_table(N=10**6):
    mu = [1] * (N + 1); isp = bytearray([1]) * (N + 1)
    for p in range(2, N + 1):
        if isp[p]:
            for m in range(p, N + 1, p):
                isp[m] = 0 if m > p else 1; mu[m] = -mu[m]
            pp = p * p
            for m in range(pp, N + 1, pp): mu[m] = 0
    M = 0; worst = (0.0, 0); 
    for n in range(1, N + 1):
        M += mu[n]
        if n > 200 and abs(M) / n ** 0.5 > worst[0]: worst = (abs(M) / n ** 0.5, n)
    return M, worst

def check_logzeta_small(sig=0.75, ts=(100.0, 1000.0, 10000.0)):
    """|log zeta(sigma+it)| / log t at a few heights (E2.2 under RH: -> 0)."""
    return [float(abs(log(zeta(mpc(sig, t)))) / log(mpf(t))) for t in ts]

if __name__ == "__main__":
    print("\n-- files H4 / E2 --")
    print("sup |zeta(1/2+it)| t^-1/4 over [T/2,T]:", check_convexity())
    print("|chi(-0.1+it)| / (t/2pi)^0.6 -> 1:", check_chi_size())
    print("M(10^6), max |M(n)|/sqrt(n) for 200<n<=10^6:", mertens_table())
    print("|log zeta(0.75+it)|/log t:", check_logzeta_small())


# ---------------- file 07 checks ----------------
def V_weight(s, y):
    f = lambda v: (gamma((s + mpc(3, v)) / 2) / gamma(s / 2) * (mp.sqrt(pi) * y) ** (-mpc(3, v)) * exp(mpc(3, v) ** 2) / mpc(3, v))
    return quad(f, [-7, -3, 0, 3, 7]) / (2 * pi)

def check_smooth_AFE(t=40.0, nmax=60):
    s = mpc(0.5, t)
    chi = pi ** (s - 0.5) * gamma((1 - s) / 2) / gamma(s / 2)
    S1 = sum(mpf(n) ** (-s) * V_weight(s, n) for n in range(1, nmax + 1))
    S2 = sum(mpf(n) ** (s - 1) * V_weight(1 - s, n) for n in range(1, nmax + 1))
    R = -(exp((1 - s) ** 2) / (1 - s) + exp(s ** 2) / s) / (pi ** (-s / 2) * gamma(s / 2))
    return abs(zeta(s) - (S1 + chi * S2 + R)), [float(abs(V_weight(s, y))) for y in (1, 2, 4, 8, 16, 32)]

def rs_theta(t): return mp.im(mp.loggamma(mpc(0.25, t / 2))) - t / 2 * log(pi)

def check_riemann_siegel(ts=(100.0, 1000.3, 12345.6)):
    out = []
    for t in ts:
        t = mpf(t); a = mp.sqrt(t / (2 * pi)); N = int(mp.floor(a)); p = a - N
        th = rs_theta(t)
        main = 2 * sum(mp.cos(th - t * log(n)) / mp.sqrt(n) for n in range(1, N + 1))
        C0 = mp.cos(2 * pi * (p * p - p - mpf(1) / 16)) / mp.cos(2 * pi * p)
        corr = (-1) ** (N - 1) * (t / (2 * pi)) ** (-0.25) * C0
        Z = mp.siegelz(t)
        out.append((float(t), float(abs(Z - main)), float(abs(Z - main - corr)), float(t ** -0.75)))
    return out

if __name__ == "__main__":
    print("\n-- file 07 --")
    print("smooth AFE |error|, |V_s(y)| for y=1,2,4,...,32 at t=40:", check_smooth_AFE())
    print("Riemann-Siegel (t, |Z-main|, |Z-main-C0 term|, t^-3/4):", check_riemann_siegel())


def check_exact_smooth_identity(t=40.0):
    """Lambda(s) = I(s) + I(1-s) - e^{(1-s)^2}/(1-s) - e^{s^2}/s with I(s) = (1/2 pi i) int_(3) Lambda(s+u) e^{u^2} du/u."""
    s = mpc(0.5, t)
    Lam = lambda w: pi ** (-w / 2) * gamma(w / 2) * zeta(w)
    I = lambda w: quad(lambda v: Lam(w + mpc(3, v)) * exp(mpc(3, v) ** 2) / mpc(3, v), [-8, -4, 0, 4, 8]) / (2 * pi)
    lhs = Lam(s)
    rhs = I(s) + I(1 - s) - exp((1 - s) ** 2) / (1 - s) - exp(s ** 2) / s
    return abs(lhs - rhs) / abs(lhs)

def check_J_constant(s=3, N=1000):
    """Theorem 11': (a) transform lemma for one zero; (b) identity (I) at real s>1 with K=-log 2:
    log zeta(s) = [2^-s li(2)+E1((s-1)L)] - sum_rho[2^-s Ei(rho L)+E1((s-rho)L)] - log2*2^-s + sum_n[2^-s E1(2nL)-E1((s+2n)L)]."""
    L = log(2); s = mpf(s); r = zeros_list(1)[0]
    lhs = s * _quad(lambda u: _ei(r * u) * mp.exp(-s * u), mp.linspace(L, L + 40, 161))        # x=e^u
    a = abs(lhs - (2 ** (-s) * _ei(r * L) + mp.e1((s - r) * L)))
    zsum = 2 * sum((2 ** (-s) * _ei(r * L) + mp.e1((s - r) * L)).real for r in zeros_list(N))
    nsum = sum(2 ** (-s) * mp.e1(2 * n * L) - mp.e1((s + 2 * n) * L) for n in range(1, 60))
    rhs = 2 ** (-s) * _li(2) + mp.e1((s - 1) * L) - zsum - L * 2 ** (-s) + nsum
    return a, log(mp.zeta(s)), rhs
