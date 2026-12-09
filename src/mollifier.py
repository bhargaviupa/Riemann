"""Checks for docs/H7: twisted second moment and the mollified mean square.
(1) I(h,k) = int_T^2T (h/k)^(-it) |zeta(1/2+it)|^2 dt  vs  (h'k')^(-1/2) int_T^2T (log(t/(2 pi h'k')) + 2 gamma) dt,
    h' = h/gcd, k' = k/gcd.
(2) Arithmetic sum S(y, Lc) = sum_{h,k<=y} mu(h)mu(k)P[h]P[k] (g/(hk)) (Lc - log(hk/g^2)),  P[h] = 1 - log h/log y,
    vs  Lc/log y + 1.
(3) Direct: (1/T) int_T^2T |zeta M|^2 dt with M(s) = sum_{h<=y} mu(h) P[h] h^-s."""
import math, sys, pathlib
EG = 0.5772156649015329

def mobius(n):
    mu = [1] * (n + 1); isp = [True] * (n + 1)
    for p in range(2, n + 1):
        if isp[p]:
            for m in range(p, n + 1, p):
                if m > p: isp[m] = False
                mu[m] = -mu[m]
            for m in range(p * p, n + 1, p * p): mu[m] = 0
    return mu

def twisted(T, h, k):
    import mpmath as mp
    mp.mp.dps = 15
    g = math.gcd(h, k); q = (h // g) * (k // g)
    lhs = mp.quad(lambda t: mp.exp(-1j * t * math.log(h / k)) * abs(mp.zeta(0.5 + 1j * t)) ** 2, mp.linspace(T, 2 * T, int(T) + 1))
    rhs = (2 * T * math.log(2 * T / (2 * math.pi * q)) - T * math.log(T / (2 * math.pi * q)) - T + 2 * EG * T) / math.sqrt(q)
    return complex(lhs), rhs

def S(y, Lc):
    mu = mobius(y); ly = math.log(y)
    hs = [(h, mu[h] * (1 - math.log(h) / ly) / h) for h in range(1, y + 1) if mu[h]]
    tot = 0.0
    for i, (h, ch) in enumerate(hs):
        lh = math.log(h)
        tot += ch * ch * h * Lc                                   # h = k: g = h
        for k, ck in hs[:i]:
            g = math.gcd(h, k)
            tot += 2 * ch * ck * g * (Lc - lh - math.log(k) + 2 * math.log(g))
    return tot

def mollified_direct(T, y, step=0.05):
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    from mean_square import _Z
    import cmath
    mu = mobius(y); ly = math.log(y)
    co = [(math.log(h), mu[h] * (1 - math.log(h) / ly) / math.sqrt(h)) for h in range(1, y + 1) if mu[h]]
    n = int(T / step); tot = 0.0
    for j in range(n):
        t = T + (j + 0.5) * step
        M = sum(c * cmath.exp(-1j * t * lh) for lh, c in co)
        tot += (_Z(t) * abs(M)) ** 2
    return tot * step / T

if __name__ == "__main__":
    for h, k in ((2, 3), (2, 4), (1, 5), (6, 10)):
        l, r = twisted(100, h, k)
        print(f"T=100 h={h} k={k}: integral {l.real:.3f}{l.imag:+.3f}i   main {r:.3f}")
    for y in (30, 100, 300, 1000, 3000):
        for Lc in (math.log(y) * 2, math.log(y) * 6):
            print(f"y={y} Lc/log y={Lc/math.log(y):.0f}: S={S(y, Lc):.4f}  Lc/log y + 1 = {Lc/math.log(y)+1:.4f}")
    for T, y in ((2000, 3), (20000, 5), (200000, 7)):
        Lc = math.log(T / (2 * math.pi)) + 2 * math.log(2) - 1 + 2 * EG     # average of log(t/2pi)+2gamma over [T,2T]
        print(f"T={T} y={y}: (1/T) int |zeta M|^2 = {mollified_direct(T, y):.4f};  S(y,Lc) = {S(y, Lc):.4f};  unmollified mean = {Lc:.3f}")
