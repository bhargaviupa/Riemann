"""The 'one number' shadow of the announced proof of RH, with objects from Gauss's time.
Reproduces Appendix A.1-A.2 of M. O. Rubinstein, 'An outline of the shortened proof of the
Riemann hypothesis' (v1.5.15, 11 Dec 2026).  Numerical illustration only: it proves nothing.
See docs/P2-lemniscate-shadow.md."""
import math
from fractions import Fraction as F


def lemniscate_derivatives(N):
    """A_n = n-th derivative of the lemniscate sine at 0, n <= N (integers; zero unless n = 1 mod 4).
    Uses sl'' = -2 sl^3, sl(z) = z + ..."""
    c = [F(0)] * (N + 1); c[1] = F(1)
    for n in range(2, N + 1):
        deg = n - 2
        sq = [F(0)] * (deg + 1)
        for i in range(1, deg + 1):
            if c[i]:
                for j in range(1, deg + 1 - i):
                    if c[j]: sq[i + j] += c[i] * c[j]
        cube = sum((sq[i] * c[deg - i] for i in range(2, deg) if sq[i] and c[deg - i]), F(0))
        c[n] = -2 * cube / (n * (n - 1))
    out = []
    for n in range(N + 1):
        a = c[n] * math.factorial(n); assert a.denominator == 1
        out.append(a.numerator)
    return out


def lam(k):
    """Lambda(k) (1 - chi_4(k)): 2 log p at odd powers of primes p = 3 mod 4, log 2 at powers of 2, else 0."""
    for p in range(2, k + 1):
        if k % p == 0:
            m, h = k, 0
            while m % p == 0: m //= p; h += 1
            if m != 1: return 0.0
            if p == 2: return math.log(2)
            return 2 * math.log(p) if (p % 4 == 3 and h % 2 == 1) else 0.0
    return 0.0


def vp(x, p):
    x, k = abs(x), 0
    while x and x % p == 0: x //= p; k += 1
    return k


def size_and_ramp(n, A):
    """size(n) = log(A_n^2/n!), ramp(n) = sum_k lam(k) (n/k - 1)_+, and the geometric term 2n log(2/pi)."""
    size = 2 * math.log(abs(A[n])) - math.lgamma(n + 1)
    ramp = sum(lam(k) * (n / k - 1) for k in range(2, n + 1))
    return size, ramp, 2 * n * math.log(2 / math.pi)


def det_int(M):
    """Exact integer determinant (Bareiss)."""
    M = [row[:] for row in M]; n = len(M); sign, prev = 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for r in range(k + 1, n):
                if M[r][k]: M[k], M[r] = M[r], M[k]; sign = -sign; break
            else: return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[-1][-1]


def gram_example(a=5, size=8):
    """det X for X = (A_{a+4i+4j}); returns its factorisation over primes < 100 and the cofactor."""
    A = lemniscate_derivatives(a + 8 * (size - 1))
    D = abs(det_int([[A[a + 4 * i + 4 * j] for j in range(size)] for i in range(size)]))
    fac = {}
    for p in [q for q in range(2, 100) if all(q % r for r in range(2, q))]:
        e = vp(D, p)
        if e: fac[p] = e; D //= p ** e
    return fac, D


if __name__ == "__main__":
    A = lemniscate_derivatives(201)
    for n in (101, 201):
        s, r, g = size_and_ramp(n, A)
        print(f"n={n}: size {s:.2f}  ramp {r:.2f}  2n log(2/pi) {g:.2f}  left over {s - r - g:.2f}")
        print("   exponent of p in A_n vs floor(np/(p^2-1)):", [(p, vp(A[n], p), n * p // (p * p - 1)) for p in (3, 7, 11, 19, 23)],
              "| primes 1 mod 4:", [(p, vp(A[n], p)) for p in (5, 13, 17, 29)])
    fac, cof = gram_example()
    print("8x8 determinant, a=5:", fac, "cofactor", cof)
