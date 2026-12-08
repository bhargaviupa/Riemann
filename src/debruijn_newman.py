"""de Bruijn-Newman flow. Xi_tau(x) = 2 int_0^inf exp(tau u^2) Phi(u) cos(xu) du  (Xi_0 = Xi; Polymath: H_t(z) = Xi_{t/4}(z/2)/8).
Backward heat equation d/dtau Xi = - d^2/dx^2 Xi  =>  zeros move by  dx_j/dtau = 2 sum_{k != j} 1/(x_j - x_k)."""
import sys, pathlib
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
