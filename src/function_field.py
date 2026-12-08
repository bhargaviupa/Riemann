"""Function-field analogue: RH for the elliptic curve E: y^2 = x^3 + a x + b over F_p (Hasse), tested by point counting.
Z(E/F_p, T) = (1 - a_p T + p T^2) / ((1-T)(1-pT));  zeros have |T| = p^(-1/2)  <=>  a_p^2 <= 4p  <=>  Re s = 1/2 (T = p^-s)."""
import math

def primes(n):
    sv = bytearray([1]) * (n + 1); sv[0:2] = b"\x00\x00"
    for i in range(2, int(n ** .5) + 1):
        if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
    return [i for i in range(n + 1) if sv[i]]

def a_p(a, b, p):
    """a_p = p + 1 - #E(F_p) = - sum_x legendre(x^3+ax+b)."""
    tot = 0
    for x in range(p):
        v = (x * x * x + a * x + b) % p
        if v: tot += 1 if pow(v, (p - 1) // 2, p) == 1 else -1
    return -tot

def frob_roots(ap, p):
    disc = ap * ap - 4 * p
    return complex(ap / 2, math.sqrt(-disc) / 2), disc   # root alpha of X^2 - a_p X + p (if disc<0)

def experiment(a=1, b=1, pmax=3000):
    bad = {2, 3} | {q for q in primes(200) if (4 * a ** 3 + 27 * b ** 2) % q == 0}
    rows = []
    for p in primes(pmax):
        if p in bad: continue
        ap = a_p(a, b, p)
        rows.append((p, ap, ap / (2 * math.sqrt(p))))
    return rows

def sato_tate_cdf(x):   # density (2/pi) sqrt(1-x^2) on [-1,1]
    return 0.5 + (x * math.sqrt(1 - x * x) + math.asin(x)) / math.pi

if __name__ == "__main__":
    rows = experiment()
    worst = max(abs(r[2]) for r in rows)
    print(f"curve y^2=x^3+x+1, {len(rows)} good primes < 3000: max |a_p|/(2 sqrt p) = {worst:.4f}  (Hasse: <= 1)")
    for p, ap, _ in rows[:6]:
        al, disc = frob_roots(ap, p)
        print(f"  p={p:3d} a_p={ap:3d}  #E={p+1-ap:4d}  |alpha|={abs(al):.4f}  sqrt(p)={math.sqrt(p):.4f}  => zeros of Z on Re s = {math.log(abs(al))/math.log(p):.4f}")
    xs = sorted(r[2] for r in rows); n = len(xs)
    ks = max(max(abs((i + 1) / n - sato_tate_cdf(x)), abs(i / n - sato_tate_cdf(x))) for i, x in enumerate(xs))
    ks_unif = max(max(abs((i + 1) / n - (x + 1) / 2), abs(i / n - (x + 1) / 2)) for i, x in enumerate(xs))
    print(f"distribution of a_p/(2 sqrt p): KS distance to Sato-Tate semicircle {ks:.4f}; to uniform {ks_unif:.4f}")
