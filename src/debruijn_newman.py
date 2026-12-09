"""de Bruijn-Newman flow. Xi_tau(x) = 2 int_0^inf exp(tau u^2) Phi(u) cos(xu) du  (Xi_0 = Xi; Polymath: H_t(z) = Xi_{t/4}(z/2)/8).
Backward heat equation d/dtau Xi = - d^2/dx^2 Xi  =>  zeros move by  dx_j/dtau = 2 sum_{k != j} 1/(x_j - x_k)."""
import sys, pathlib, math
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mpmath as mp
from mpmath import mpf, pi, exp, cos, quad, log
import zeros_data
mp.mp.dps = 25

def Phi(u, N=8):
    return mp.fsum((4 * pi ** 2 * n ** 4 * exp(9 * u / 2) - 6 * pi * n ** 2 * exp(5 * u / 2)) * exp(-pi * n ** 2 * exp(2 * u)) for n in range(1, N))

def Xi_tau(x, tau):
    return 2 * quad(lambda u: exp(tau * u * u) * Phi(u) * cos(x * u), mp.linspace(0, 2.5, 26))

def zero_near(x0, tau):
    return mp.findroot(lambda x: Xi_tau(x, tau), x0)

def predicted_velocity(j, g):
    xj = mpf(g[j]); s = 1 / xj
    for k, xk in enumerate(g):
        if k != j: s += 4 * xj / (xj ** 2 - mpf(xk) ** 2)
    T = g[-1]
    return s - 4 * xj * (log(T / (2 * pi)) + 1) / (2 * pi * T)   # tail of sum 1/x_k^2

if __name__ == "__main__":
    g = zeros_data.load(1000)
    print("zeros of Xi_tau (tau = t_Polymath/4):")
    for tau in (0, 0.05, 0.125, 0.25):
        print(f"  tau={tau:<6}", [mp.nstr(zero_near(g[j], tau), 10) for j in range(3)])
    h = mpf("0.002")
    for j in range(3):
        fd = (zero_near(g[j], h) - zero_near(g[j], -h)) / (2 * h)
        print(f"zero {j+1}: dx/dtau finite difference {mp.nstr(fd, 8)}   pairwise-repulsion prediction {mp.nstr(predicted_velocity(j, g), 8)}")


def strip_shrink_check(trials=200, deg=12, seed=1):
    """de Bruijn's lemma on random real polynomials with zeros in |Im z| <= Delta:
    g(z) = f(z+i lam) + f(z-i lam) has its zeros in |Im z| <= sqrt(max(Delta^2 - lam^2, 0)). Returns worst excess."""
    import numpy as np
    rng = np.random.RandomState(seed); worst = -1.0
    for _ in range(trials):
        Delta = rng.uniform(0.2, 2.0); lam = rng.uniform(0.05, 2.5)
        zs = []
        for _ in range(deg // 2):
            a = rng.uniform(-5, 5); b = rng.uniform(0, Delta); zs += [a + 1j * b, a - 1j * b]
        f = np.poly1d(np.poly(zs).real)
        shift = lambda c: np.poly1d(np.poly(np.array(zs) - c))        # f(z + c) has zeros z_k - c
        g = (shift(1j * lam) + shift(-1j * lam))
        r = g.roots
        bound = math.sqrt(max(Delta ** 2 - lam ** 2, 0.0))
        worst = max(worst, float(np.abs(r.imag).max() - bound))
    return worst
