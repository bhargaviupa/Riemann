"""Small checks of statements in the body of M. O. Rubinstein, 'An outline of the shortened proof
of the Riemann hypothesis' (v1.5.15, 11 Dec 2026).  Each function tests one displayed statement on
small or toy data.  They check algebra and classical facts; they verify nothing about the proof.
See docs/P3-rubinstein-outline.md."""
import math
import random
from fractions import Fraction as F

import mpmath as mp

from lemniscate_shadow import lemniscate_derivatives


# ---- Section 2: the example prime -------------------------------------------------------------
def legendre(a, p):
    r = pow(a % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def inert_prime_example(d=9239, p=21121, Q=18480):
    """p is inert in Q(sqrt(-d)), p = 2641 mod Q, and p^3 = 1 mod Q (so p^3 is counted, p is not)."""
    return legendre(-d, p), p % Q, pow(p, 3, Q)


# ---- Lemma 6.1: the partner residue -----------------------------------------------------------
def _mul(x, y, q, d):
    """Product in Z[zeta, sqrt(-d)], zeta a primitive q-th root of unity, q a power of 2
    (zeta^(q/2) = -1).  Elements: lists of q/2 pairs (u, v) meaning u + v sqrt(-d)."""
    n = q // 2
    out = [[0, 0] for _ in range(n)]
    for i, (a, b) in enumerate(x):
        if a == 0 and b == 0: continue
        for j, (c, e) in enumerate(y):
            k, s = (i + j) % n, (-1 if i + j >= n else 1)
            out[k][0] += s * (a * c - d * b * e)
            out[k][1] += s * (a * e + b * c)
    return [tuple(t) for t in out]


def _frob(x, p, q):
    """F_p: zeta -> zeta^p, sqrt(-d) -> -sqrt(-d)."""
    n = q // 2
    out = [[0, 0] for _ in range(n)]
    for i, (a, b) in enumerate(x):
        e = (i * p) % q
        k, s = e % n, (-1 if e >= n else 1)
        out[k][0] += s * a; out[k][1] -= s * b
    return [tuple(t) for t in out]


def partner_congruence(d=7, q=16, primes=(3, 5, 13), trials=20, seed=1):
    """alpha^p - F_p(alpha) is divisible by p in Z[zeta_q, sqrt(-d)] for p inert, p not dividing q."""
    rng = random.Random(seed)
    for p in primes:
        assert legendre(-d, p) == -1 and q % p
        for _ in range(trials):
            al = [(rng.randint(-9, 9), rng.randint(-9, 9)) for _ in range(q // 2)]
            pw = al
            for _ in range(p - 1): pw = _mul(pw, al, q, d)
            fr = _frob(al, p, q)
            if any((a - c) % p or (b - e) % p for (a, b), (c, e) in zip(pw, fr)):
                return False
    return True


# ---- Proposition 6.4 and Remark 6.5: lemniscate congruences ----------------------------------
def lemniscate_congruences(N=420):
    A = lemniscate_derivatives(N)
    first = [A[1], A[5], A[9], A[13]]
    ok = True
    for p in (3, 5, 7, 11, 13, 17, 29, 37):
        if p % 4 == 1:
            r = (p - 1) // 4
            Ap = (-1) ** r * math.comb((p - 1) // 2, r)
        else:
            Ap = 0
        ok &= (A[p] - Ap) % p == 0
        ok &= all((A[a + p - 1] - A[p] * A[a]) % p == 0 for a in range(1, N - p + 2))
    hits157 = [a for a in range(1, N + 1, 4) if A[a] % 157 == 0]
    small_split = [p for p in (5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101, 109, 113, 137, 149)
                   if any(A[a] % p == 0 for a in range(1, N + 1, 4))]
    return first, ok, hits157, small_split


# ---- Section 7: Lerch / Chowla-Selberg -------------------------------------------------------
def _chi(d):
    if d == 4: return lambda a: (0, 1, 0, -1)[a % 4]
    return lambda a: legendre(a, d)


def logderiv_L_direct(d, dps=30):
    """L'/L(1, chi) for the quadratic character of Q(sqrt(-d)), from the Laurent expansion of the
    Hurwitz zeta function at s = 1: zeta(s, x) = 1/(s-1) - psi(x) - gamma_1(x)(s-1) + ..."""
    mp.mp.dps = dps
    chi = _chi(d)
    xs = [(chi(a), mp.mpf(a) / d) for a in range(1, d) if chi(a)]
    L1 = -sum(c * mp.digamma(x) for c, x in xs) / d
    dL1 = -mp.log(d) * L1 - sum(c * mp.stieltjes(1, x) for c, x in xs) / d
    return dL1 / L1


def logderiv_L_gamma(d, eK, hK, dps=30):
    """Formula (7.11): gamma + log 2pi - (e_K / 2 h_K) sum chi(a) log Gamma(a/d)."""
    mp.mp.dps = dps
    chi = _chi(d)
    s = sum(chi(a) * mp.loggamma(mp.mpf(a) / d) for a in range(1, d))
    return mp.euler + mp.log(2 * mp.pi) - mp.mpf(eK) / (2 * hK) * s


def lemniscate_period_identity(dps=30):
    """(7.18) for Q(i), where omega_CS = 2 varpi: 4 varpi^2 = 2 pi^2 exp(gamma - L'/L(1, chi_4)),
    varpi = 2.62205... the lemniscate constant."""
    mp.mp.dps = dps
    varpi = mp.gamma(0.25) ** 2 / (2 * mp.sqrt(2 * mp.pi))
    return 4 * varpi ** 2, 2 * mp.pi ** 2 * mp.exp(mp.euler - logderiv_L_direct(4, dps))


# ---- Proposition 9.2: the two-scale identity --------------------------------------------------
def two_scale_identity(d=7, Q=8, q=32, x=40, x1=400, b=6, c1=F(3, 7), cd=F(-5, 11)):
    """Checks rem = a [ B0 (R(x) - R(x1)) + A0 R1(x1) ] exactly on a toy configuration.
    log p is replaced by an arbitrary rational weight per prime (the identity is linear in the
    weights), and log x, log x1, log a by independent rationals: the identity is pure bookkeeping."""
    rng = random.Random(3)
    a = x * b
    wt = {}
    def lam(n):
        if n == 1: return F(0)
        m, p = n, 2
        while p * p <= m and m % p: p += 1
        if m % p: p = m
        h = 0
        while m % p == 0: m //= p; h += 1
        if m != 1: return F(0)
        if p == d: w = 1
        elif legendre(-d, p) == -1 if p > 2 else False: w = 2 if h % 2 else 0
        else: w = 0
        if w == 0: return F(0)
        if p not in wt: wt[p] = F(rng.randint(1, 50), rng.randint(1, 50))
        return w * wt[p]
    units = [t for t in range(1, q) if math.gcd(t, q) == 1]
    f, phiQ = len(units), len([t for t in range(1, Q) if math.gcd(t, Q) == 1])
    Phi_a = [t for t in units if t % Q == 1]
    Phi_b = [t for t in units if t % Q == Q - 1][:2]
    A0, B0 = len(Phi_a), len(Phi_b)
    kappa = lambda t: F(a, x) if t % q in Phi_b else F(a, x1)
    Lx, Lx1, La = F(37, 10), F(61, 10), F(59, 11)      # stand-ins for log x, log x1, log a
    logk = lambda t: (La - Lx) if t % q in Phi_b else (La - Lx1)
    lams = {n: lam(n) for n in range(1, x1 + 1) if math.gcd(n, q) == 1}
    sfin = lambda t: sum(l * max(F(a, n) - kappa(-n * t), 0) for n, l in lams.items())
    smain = a * (La - sum(logk(t) for t in units) / f + c1)
    rem = sum(sfin(t) - smain for t in Phi_a)
    R = lambda y, Ly: sum(l * (F(1, n) - F(1, y)) for n, l in lams.items() if n <= y and n % Q == 1) - Ly / phiQ - cd
    R1 = lambda y, Ly: sum(l * (F(1, n) - F(1, y)) for n, l in lams.items() if n <= y) - Ly - c1
    rhs = a * (B0 * (R(x, Lx) - R(x1, Lx1)) + A0 * R1(x1, Lx1))
    return rem, rhs, (f, phiQ, A0, B0)


# ---- Section 9: the cancellation of the main term ---------------------------------------------
def cancellation(trials=2000, seed=5):
    """From log H <= n(h - m rem + E) and D(h - 3E) <= c + 2 delta with D/2 <= n <= D, h >= 0:
    m rem <= 7E + 4 delta / D.  Random test of the deduction (9.14)-(9.17)."""
    rng = random.Random(seed)
    worst = -math.inf
    for _ in range(trials):
        D = rng.randint(2, 10 ** 6); n = rng.randint((D + 1) // 2, D)
        h = rng.uniform(0, 1e9); E = rng.uniform(0, 1e3); delta = rng.uniform(0, 1e6)
        mrem = (n * h + n * E + 2 * delta - D * (h - 3 * E)) / n      # the largest value allowed
        worst = max(worst, mrem - (7 * E + 4 * delta / D))
    return worst


# ---- Section 6: the two counts behind 5040 = lcm(80, 63) --------------------------------------
def places_count():
    """Every prime p != 2, 5 has p^4 = 1 mod 80, and every p != 3, 7 has p^6 = 1 mod 63."""
    ok80 = all(pow(p, 4, 80) == 1 for p in range(1, 80) if math.gcd(p, 80) == 1)
    ok63 = all(pow(p, 6, 63) == 1 for p in range(1, 63) if math.gcd(p, 63) == 1)
    phi = lambda n: sum(1 for t in range(1, n) if math.gcd(t, n) == 1)
    return ok80, ok63, phi(80) // 4, phi(63) // 6, math.lcm(80, 63)


if __name__ == "__main__":
    print("inert example (legendre, p mod Q, p^3 mod Q):", inert_prime_example())
    print("partner congruence (Lemma 6.1), d=7, q=16:", partner_congruence())
    first, ok, hits, split = lemniscate_congruences()
    print("A_1, A_5, A_9, A_13:", first)
    print("Prop 6.4 congruences hold:", ok, "| 157 divides A_a for a =", hits, "| small split primes dividing some A_a:", split)
    for d, eK, hK in ((4, 4, 1), (7, 2, 1), (23, 2, 3)):
        print("d=%d  L'/L(1) direct %s  gamma-formula %s" % (d, mp.nstr(logderiv_L_direct(d), 20), mp.nstr(logderiv_L_gamma(d, eK, hK), 20)))
    print("lemniscate period identity:", [mp.nstr(v, 20) for v in lemniscate_period_identity()])
    rem, rhs, info = two_scale_identity()
    print("two-scale identity: rem == rhs:", rem == rhs, "| (f, phi(Q), A0, B0) =", info, "| rem =", float(rem))
    print("cancellation: max of (m rem - bound) over random cases:", cancellation())
    print("places count:", places_count())
