"""Checks for docs/H5: shifted mean square of zeta on the critical line, and the Hardy-Littlewood quantities."""
import mpmath as mp
mp.mp.dps = 20

def X(t, a, b):            # chi(1/2+i(t+a)) chi(1/2-i(t+b)) = exp(-2i(theta(t+a)-theta(t+b)))
    return mp.exp(-2j * (mp.siegeltheta(t + a) - mp.siegeltheta(t + b)))

def main_term(t, a, b):
    al = a - b
    if abs(al) < 1e-12:
        return 2 * mp.euler + 2 * mp.diff(mp.siegeltheta, t)
    return mp.zeta(1 + 1j * al) + X(t, a, b) * mp.zeta(1 - 1j * al)

def shifted_moment(T, a, b, weight=None):
    """(integral over [T,2T] of w(t) zeta(1/2+i(t+a)) zeta(1/2-i(t+b)), same with the main term)"""
    w = weight or (lambda t: 1)
    pts = mp.linspace(T, 2 * T, int(T) + 1)
    lhs = mp.quad(lambda t: w(t) * mp.zeta(0.5 + 1j * (t + a)) * mp.zeta(0.5 - 1j * (t + b)), pts)
    rhs = mp.quad(lambda t: w(t) * main_term(t, a, b), pts)
    return lhs, rhs

def hl_quantities(T, H, n=40):
    """(1/T) int_T^2T |I|^2 and (1/T) int_T^2T |int_0^H zeta - H|^2, I(t)=int_0^H Z(t+a)da (Simpson in t)."""
    N = int(8 * T)
    def I(t): return mp.quad(lambda a: mp.siegelz(t + a), mp.linspace(0, H, 2 * int(H) + 3))
    def D(t): return mp.quad(lambda a: mp.zeta(0.5 + 1j * (t + a)), mp.linspace(0, H, 2 * int(H) + 3)) - H
    s1 = s2 = 0
    for k in range(N):
        t = T + (k + 0.5) * T / N
        s1 += abs(I(t)) ** 2; s2 += abs(D(t)) ** 2
    return s1 / N, s2 / N

if __name__ == "__main__":
    for T in (100,):
        for a, b in ((0, 0), (0.3, -0.5), (2.0, 0.0)):
            l, r = shifted_moment(T, a, b)
            print(f"T={T} a={a} b={b}: integral {mp.nstr(l, 8)}  main {mp.nstr(r, 8)}  diff/sqrt(T) {mp.nstr(abs(l - r) / mp.sqrt(T), 3)}")
        a, b = 1.0, 0.2
        E = lambda t: mp.exp(1j * (mp.siegeltheta(t + a) - mp.siegeltheta(t + b)))
        l, r = shifted_moment(T, a, b, E)
        print(f"T={T} weighted (Z(t+1)Z(t+0.2)): {mp.nstr(l, 8)} vs {mp.nstr(r, 8)}")

# ---- fast float check of H5.4 (A), (B) using the Riemann-Siegel formula with the first correction ----
import math, cmath
def _theta(t):
    return t / 2 * math.log(t / (2 * math.pi)) - t / 2 - math.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)
def _Z(t):
    tau = math.sqrt(t / (2 * math.pi)); N = int(tau); p = tau - N; th = _theta(t)
    s = 2 * sum(math.cos(th - t * math.log(n)) / math.sqrt(n) for n in range(1, N + 1))
    c0 = math.cos(2 * math.pi * (p * p - p - 1 / 16)) / math.cos(2 * math.pi * p) if abs(math.cos(2 * math.pi * p)) > 1e-6 else 0.0
    return s + (-1) ** (N - 1) * tau ** -0.5 * c0

def hl_fast(T, H, step=0.02):
    """returns ((1/T) int_T^2T |I|^2, (1/T) int_T^2T |D|^2) by the trapezoid rule on a grid."""
    n = int((T + H) / step) + 2; k = int(round(H / step))
    ts = [T + j * step for j in range(n)]
    z = [_Z(t) for t in ts]; ze = [zz * cmath.exp(-1j * _theta(t)) for zz, t in zip(z, ts)]
    cz = [0.0]; ce = [0j]
    for j in range(1, n):
        cz.append(cz[-1] + (z[j] + z[j - 1]) * step / 2); ce.append(ce[-1] + (ze[j] + ze[j - 1]) * step / 2)
    m = int(T / step)
    A = sum((cz[j + k] - cz[j]) ** 2 for j in range(m)) * step / T
    B = sum(abs(ce[j + k] - ce[j] - H) ** 2 for j in range(m)) * step / T
    nosign = sum(1 for j in range(m) if all(z[i] > 0 for i in range(j, j + k + 1)) or all(z[i] < 0 for i in range(j, j + k + 1))) / m
    return A, B, nosign

def hl_table():
    C3 = 4 * (sum(1 / (n * math.log(n) ** 2) for n in range(2, 10 ** 6)) + 1 / math.log(10 ** 6))
    rows = [(T, H) + hl_fast(T, H) for T in (2000, 20000) for H in (2, 6)]
    return C3, rows
