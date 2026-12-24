"""Numerical experiment: the zeros of zeta read as damped oscillations (docs/O4).

Two parts, both sanity-level numerics, neither a proof of anything.

Part A (spiral).  The zeros of the truncated zeta function
    f_N(s) = sum_{n<=N} n^-s + N^(1-s)/(s-1)
approach the true zeros rho along a spiral: displacement ~ N^(-rho)/(2 zeta'(rho)).

Part B (operator from primes).  From primes alone build the signal
    g(tau) = (psi_1(x) - x^2/2 + x log 2pi) / x^(3/2),   x = e^tau,
with psi_1(x) = sum_{n<=x} Lambda(n)(x-n).  By the explicit formula g is a sum of modes
exp((rho - 1/2) tau) over the zeros rho, with weights -1/(rho(rho+1)), plus small terms.
The shift g(tau) -> g(tau + dt) acts linearly on the span of the modes; a standard
harmonic-inversion method (ESPRIT) estimates that shift as a finite matrix A from the
samples.  Eigenvalues of A are exp((rho - 1/2) dt): on the unit circle exactly when
Re rho = 1/2.  No zero is used as input.
"""
import math
import numpy as np

ZEROS = [14.134725142, 21.022039639, 25.010857580, 30.424876126, 32.935061588,
         37.586178159, 40.918719012, 43.327073281, 48.005150881, 49.773832478]


def psi1_samples(X, taus):
    """psi_1(e^tau) for each tau, from a sieve up to X."""
    sieve = np.ones(X + 1, bool)
    sieve[:2] = False
    for p in range(2, int(X ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p::p] = False
    primes = np.nonzero(sieve)[0]
    ns, ws = [], []
    for p in primes:
        if p * p > X:
            break
        q = p * p
        while q <= X:
            ns.append(q)
            ws.append(math.log(p))
            q *= p
    n = np.concatenate([primes, np.array(ns, dtype=np.int64)]).astype(np.float64)
    w = np.concatenate([np.log(primes.astype(np.float64)), np.array(ws)])
    order = np.argsort(n)
    n, w = n[order], w[order]
    cw, cnw = np.cumsum(w), np.cumsum(n * w)
    x = np.exp(taus)
    idx = np.searchsorted(n, x, side="right") - 1
    return x * cw[idx] - cnw[idx], x


def prime_signal(X, tau0=math.log(50), dt=0.02):
    taus = np.arange(tau0, math.log(X), dt)
    p1, x = psi1_samples(X, taus)
    return taus, (p1 - x * x / 2 + x * math.log(2 * math.pi)) / x ** 1.5


def shift_operator(g, M):
    """ESPRIT estimate of the shift on the span of the M strongest modes."""
    n = len(g)
    L = n // 2
    Y = np.array([g[i:i + n - L + 1] for i in range(L)])
    U, S, _ = np.linalg.svd(Y, full_matrices=False)
    U = U[:, :M]
    return np.linalg.pinv(U[:-1]) @ U[1:], S


def modes(g, dt, M):
    """Exponents mu with g ~ sum a exp(mu tau); for a zero rho, mu = rho - 1/2."""
    A, _ = shift_operator(g, M)
    return np.log(np.linalg.eigvals(A)) / dt


def recovered_zeros(X, M=60, dt=0.02, count=6):
    """(estimated Re rho, estimated Im rho) for the first `count` zeros, from primes <= X."""
    _, g = prime_signal(X, dt=dt)
    mu = modes(g, dt, M)
    out = []
    for t in ZEROS[:count]:
        k = int(np.argmin(abs(mu.imag - t)))
        out.append((0.5 + mu[k].real, mu[k].imag))
    return out


def control_off_line(X=10 ** 6, sigma=0.7, t=27.0, amp=0.002, M=60, dt=0.02):
    """Add a fake mode with real part sigma and check the method reports sigma, not 1/2."""
    taus, g = prime_signal(X, dt=dt)
    g = g + amp * np.exp((sigma - 0.5) * (taus - taus[0])) * np.cos(t * taus)
    mu = modes(g, dt, M)
    k = int(np.argmin(abs(mu.imag - t)))
    return 0.5 + mu[k].real, mu[k].imag


def spiral(Ns=(20, 40, 80, 160), k=1):
    """Zero of f_N near the k-th zeta zero: (N, offset in Re, offset in Im, |offset| sqrt N)."""
    from mpmath import mp, zetazero, findroot, power
    mp.dps = 20
    z = zetazero(k)
    rows = []
    for N in Ns:
        f = lambda s, N=N: sum(power(n, -s) for n in range(1, N + 1)) + power(N, 1 - s) / (s - 1)
        r = findroot(f, z, tol=1e-12, maxsteps=60)
        d = r - z
        rows.append((N, float(d.real), float(d.imag), float(abs(d) * N ** 0.5)))
    return rows


# ---- Part C: the norm (docs/O4.4) ------------------------------------------------------

def mean_square_predicted(nzeros=80):
    """Sum over all zeros of 1/|rho(rho+1)|^2, assuming RH and simple zeros (first nzeros pairs)."""
    from mpmath import zetazero
    tot = 0.0
    for k in range(1, nzeros + 1):
        t = float(zetazero(k).imag)
        tot += 2.0 / ((0.25 + t * t) * (2.25 + t * t))
    return tot


def mean_square_windows(X=10 ** 7, dt=0.002, width=2.0, sigma=0.5):
    """Mean of (remainder / x^(1+sigma))^2 over successive tau-windows of the given width."""
    taus, g = prime_signal(X, dt=dt)
    g = g * np.exp((0.5 - sigma) * taus)
    n = int(width / dt)
    return [(float(taus[i]), float(np.mean(g[i:i + n] ** 2))) for i in range(0, len(g) - n + 1, n)]


def critical_exponent(X=10 ** 7):
    """Exponent sigma at which the window mean squares neither grow nor decay (least squares)."""
    w = mean_square_windows(X)
    t = np.array([a for a, _ in w])
    y = np.log(np.array([b for _, b in w]))
    slope = np.polyfit(t, y, 1)[0]
    return 0.5 + slope / 2


def isometry_defect(X=10 ** 7, dt=0.02, L=40):
    """Gram matrix of delayed copies of g in the mean-square inner product; how far the shift
    is from preserving it, and the smallest eigenvalue (positivity)."""
    _, g = prime_signal(X, dt=dt)
    n = len(g) - L - 1
    V = np.array([g[j:j + n] for j in range(L + 1)])
    G = V @ V.T / n
    defect = np.linalg.norm(G[1:, 1:] - G[:-1, :-1]) / np.linalg.norm(G[:-1, :-1])
    return float(defect), float(np.linalg.eigvalsh(G).min()), float(G[0, 0])


def part_c():
    print("Part C: the mean-square norm")
    print("  predicted from zeros (RH, simple zeros): %.4e" % mean_square_predicted())
    for X in (10 ** 5, 10 ** 6, 10 ** 7):
        w = mean_square_windows(X)
        print("  X=%.0e window means: " % X + " ".join("%.3e" % b for _, b in w))
    print("  exponent with stationary mean square, X=1e7: %.4f" % critical_exponent())
    print("  shift isometry defect %.2e, smallest Gram eigenvalue %.2e, |g|^2 = %.4e" % isometry_defect())

if __name__ == "__main__":
    print("Part A: spiral of the first zero of the truncated zeta function")
    for row in spiral():
        print("  N=%4d  dRe=%+.4f  dIm=%+.4f  |d|*sqrt(N)=%.3f" % row)
    print("Part B: zeros recovered from primes alone (Re rho / Im rho)")
    for X in (10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7):
        print("  X=%.0e " % X + "  ".join("%.3f/%.3f" % z for z in recovered_zeros(X)))
    print("  max |Re rho - 1/2| over first 6, X=1e7: %.4f"
          % max(abs(s - 0.5) for s, _ in recovered_zeros(10 ** 7)))
    print("Control: fake mode with Re = 0.7 at height 27 is reported as %.3f / %.3f"
          % control_off_line())
    _, g = prime_signal(10 ** 6)
    A, S = shift_operator(g, 60)
    lam = np.linalg.eigvals(A)
    dev = abs(abs(lam) - 1)
    print("Shift matrix (60x60, X=1e6): %d of 60 eigenvalues within 0.001 of the unit circle; "
          "largest deviation %.2f (spurious modes)" % (int((dev < 1e-3).sum()), dev.max()))
    part_c()
