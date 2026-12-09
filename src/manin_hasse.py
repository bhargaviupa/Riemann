"""Check of Manin's proof of Hasse's theorem (docs/F3-hasse-manin.md).  Self-contained arithmetic in F_p(t).
E: y^2 = x^3 + a x + b over F_p.  Twist over K = F_p(t):  lam*y^2 = x^3 + a x + b,  lam = t^3 + a t + b.
Q = (t, 1),  P_0 = (t^p, lam^((p-1)/2)),  P_n = P_0 + nQ,  d_n = degree of the numerator of x(P_n) in lowest terms.
Claims checked: (i) d_n = n^2 + (p + 1 - N) n + p,  N = #E(F_p) (with the point at infinity);
(ii) x(P+Q) x(P-Q) = R/S and x(P+Q) + x(P-Q) = 2U/S with X = x(P) = f/g,
     R = (f t - a g)^2 - 4 b g (f + t g),  S = (f - t g)^2,  U = (f t + a g)(f + t g) + 2 b g^2."""

def _trim(a):
    while a and a[-1] == 0: a.pop()
    return a

class Field:
    """Rational functions over F_p as reduced pairs of coefficient lists (low degree first), monic denominator."""
    def __init__(self, p): self.p = p
    def padd(self, a, b):
        n = max(len(a), len(b)); a = a + [0] * (n - len(a)); b = b + [0] * (n - len(b))
        return _trim([(x + y) % self.p for x, y in zip(a, b)])
    def pneg(self, a): return [(-x) % self.p for x in a]
    def pmul(self, a, b):
        if not a or not b: return []
        r = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % self.p
        return _trim(r)
    def pdivmod(self, a, b):
        a = a[:]; q = [0] * max(len(a) - len(b) + 1, 0); inv = pow(b[-1], -1, self.p)
        while len(a) >= len(b):
            c = a[-1] * inv % self.p; k = len(a) - len(b); q[k] = c
            for i, y in enumerate(b): a[i + k] = (a[i + k] - c * y) % self.p
            _trim(a)
        return _trim(q), a
    def pgcd(self, a, b):
        while b: a, b = b, self.pdivmod(a, b)[1]
        return a
    def rat(self, n, d=None):
        d = [1] if d is None else d
        g = self.pgcd(n, d) if n else d
        n, d = self.pdivmod(n, g)[0], self.pdivmod(d, g)[0]
        c = pow(d[-1], -1, self.p)
        return ([x * c % self.p for x in n], [x * c % self.p for x in d])
    def add(self, u, v): return self.rat(self.padd(self.pmul(u[0], v[1]), self.pmul(v[0], u[1])), self.pmul(u[1], v[1]))
    def neg(self, u): return (self.pneg(u[0]), u[1])
    def sub(self, u, v): return self.add(u, self.neg(v))
    def mul(self, u, v): return self.rat(self.pmul(u[0], v[0]), self.pmul(u[1], v[1]))
    def div(self, u, v): return self.rat(self.pmul(u[0], v[1]), self.pmul(u[1], v[0]))

def manin_degrees(p, a, b, nmax=3):
    """Returns ({n: d_n}, N, identities_ok)."""
    F = Field(p)
    T = F.rat([0, 1]); lam = F.rat(_trim([b % p, a % p, 0, 1])); const = lambda c: F.rat(_trim([c % p]))
    def add(pt, s):
        """pt = (X, Y) or None (= O); returns pt + s*Q with Q = (t, 1), s = +-1."""
        if pt is None: return (T, const(s))
        X, Y = pt
        dx = F.sub(X, T)
        if not dx[0]:
            if not F.add(Y, const(s))[0]: return None                       # pt = -sQ
            m = F.div(F.rat(_trim([a % p, 0, 3 % p])), F.mul(const(2 * s), lam))   # tangent at sQ
        else:
            m = F.div(F.sub(Y, const(s)), dx)
        x3 = F.sub(F.sub(F.mul(lam, F.mul(m, m)), X), T)
        y3 = F.neg(F.add(Y, F.mul(m, F.sub(x3, X))))
        return (x3, y3)
    lam_pow = [1]
    for _ in range((p - 1) // 2): lam_pow = F.pmul(lam_pow, lam[0])
    P0 = (F.rat([0] * p + [1]), F.rat(lam_pow))
    pts = {0: P0}
    for n in range(1, nmax + 2): pts[n] = add(pts[n - 1], 1)
    for n in range(1, nmax + 2): pts[-n] = add(pts[-n + 1], -1)
    deg = lambda pt: 0 if pt is None else len(pt[0][0]) - 1
    on_curve = all(pt is None or F.mul(lam, F.mul(pt[1], pt[1])) ==
                   F.add(F.add(F.mul(pt[0], F.mul(pt[0], pt[0])), F.mul(const(a), pt[0])), const(b)) for pt in pts.values())
    ident = on_curve
    for n in range(-nmax, nmax + 1):
        if pts[n] is None or pts[n - 1] is None or pts[n + 1] is None or not F.sub(pts[n][0], T)[0]: continue
        f, g = pts[n][0]; t = [0, 1]
        ft, ag, tg = F.pmul(f, t), F.pmul([a % p], g), F.pmul(t, g)
        R = F.padd(F.pmul(F.padd(ft, F.pneg(ag)), F.padd(ft, F.pneg(ag))), F.pneg(F.pmul(F.pmul([4 * b % p], g), F.padd(f, tg))))
        S = F.pmul(F.padd(f, F.pneg(tg)), F.padd(f, F.pneg(tg)))
        U = F.padd(F.pmul(F.padd(ft, ag), F.padd(f, tg)), F.pmul([2 * b % p], F.pmul(g, g)))
        ident &= F.mul(pts[n - 1][0], pts[n + 1][0]) == F.rat(R, S)
        ident &= F.add(pts[n - 1][0], pts[n + 1][0]) == F.rat(F.pmul([2], U), S)
        ident &= len(F.pgcd(F.pgcd(R, S), U)) == 1                           # gcd(R, S, U) = 1
    N = 1 + sum(1 for x in range(p) for y in range(p) if (y * y - x ** 3 - a * x - b) % p == 0)
    return {n: deg(pts[n]) for n in range(-nmax, nmax + 1)}, N, ident

def product_identity_check(trials=200, seed=1):
    """Exact integer test of V^2 - 4*lam*A = (X-t)^2 * ((X t - a)^2 - 4 b (X + t)),
    V = t X^2 + t^2 X + a X + a t + 2 b,  A = X^3 + a X + b,  lam = t^3 + a t + b  (degree <= 6 in each variable)."""
    import random
    rnd = random.Random(seed)
    for _ in range(trials):
        X, t, a, b = (rnd.randint(-10 ** 6, 10 ** 6) for _ in range(4))
        V = t * X * X + t * t * X + a * X + a * t + 2 * b
        if V * V - 4 * (t ** 3 + a * t + b) * (X ** 3 + a * X + b) != (X - t) ** 2 * ((X * t - a) ** 2 - 4 * b * (X + t)): return False
        if (t * t - a) ** 2 - 8 * b * t != (3 * t * t + a) ** 2 - 8 * t * (t ** 3 + a * t + b): return False
    return True

CURVES = ((5, 1, 1), (7, 1, 1), (7, 0, 1), (11, 1, 6), (13, 2, 3), (17, 3, 5), (19, 0, 2))

if __name__ == "__main__":
    print("polynomial identities (product formula, duplication numerator):", product_identity_check())
    for p, a, b in CURVES:
        assert (4 * a ** 3 + 27 * b ** 2) % p, "singular"
        d, N, ident = manin_degrees(p, a, b)
        ok = all(d[n] == n * n + (p + 1 - N) * n + p for n in d)
        print(f"p={p:2d} y^2=x^3+{a}x+{b}: N={N:2d}, trace={p + 1 - N:+d}, d_n (n=-3..3) = {[d[n] for n in range(-3, 4)]}, "
              f"formula: {ok}, sum/product identities & gcd=1: {ident}, |trace|<=2sqrt(p): {(p + 1 - N) ** 2 <= 4 * p}")
