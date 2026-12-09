"""Checks for docs/H6 (Littlewood 1914). Under RH, for u = log x:
 mean of (Psi(y)-y) over y in [x e^-d, x e^d]  =  -2 sqrt(x) (d/sinh d) [S_d(u) + O(1)] + O(1),
 S_d(u) = sum_{gamma>0} (sin(gamma d)/(gamma d)) sin(gamma u)/gamma.
We compare the exact zero-sum form  -(1/(2x sinh d)) sum_rho x^(rho+1) 2 sinh(d(rho+1))/(rho(rho+1)) - log 2pi
with the mean computed directly from primes, and print S_d(d) against (1/4) log(1/d)."""
import math, cmath, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import zeros_data
from orbit_sum import lambda_table

def window_mean_direct(x, d):
    lo, hi = x * math.exp(-d), x * math.exp(d)
    L = lambda_table(int(hi) + 1)
    psi = 0.0; tot = 0.0; prev = lo                       # integrate Psi(y)-y exactly (Psi is a step function)
    for n in range(2, int(hi) + 1):
        if n > lo:
            tot += psi * (n - prev); prev = n
        psi += L[n]
    tot += psi * (hi - prev)
    return (tot - (hi * hi - lo * lo) / 2) / (hi - lo)

def window_mean_zeros(x, d, g):
    s = 0.0
    for gm in g:
        r = complex(0.5, gm)
        s += 2 * (x ** (r + 1) * 2 * cmath.sinh(d * (r + 1)) / (r * (r + 1))).real
    return -s / (2 * x * math.sinh(d)) - math.log(2 * math.pi)

def S(d, u, g):
    return sum(math.sin(gm * d) / (gm * d) * math.sin(gm * u) / gm for gm in g)

if __name__ == "__main__":
    g = zeros_data.load(1000)
    for x, d in ((10 ** 5, 0.05), (10 ** 6, 0.05), (10 ** 6, 0.02)):
        a, b = window_mean_direct(x, d), window_mean_zeros(x, d, g)
        print(f"x={x} d={d}: mean from primes {a:.3f}, from 1000 zeros {b:.3f}, -2 sqrt(x) (d/sinh d) S = {-2*math.sqrt(x)*d/math.sinh(d)*S(d, math.log(x), g):.3f}")
    for d in (0.1, 0.03, 0.01):
        print(f"d={d}: S_d(d) = {S(d, d, g):.4f}   (1/4) log(1/d) = {0.25*math.log(1/d):.4f}   (1000 zeros; tail not included)")
