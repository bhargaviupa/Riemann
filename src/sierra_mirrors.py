"""Exact transfer-matrix test of Sierra's moving-mirror model (arXiv:1404.4252, 1601.01797).
Mirrors at l_n = sqrt(n), reflection amplitudes eps*mu(n)/sqrt(n); A_{n-1} = T_n A_n with
T_n = (1-r^2)^{-1} [[1+r^2, 2 r n^{-iE}], [2 r n^{iE}, 1+r^2]],  A_1 = (1, e^{i theta}).
The papers analyse this only to first order in eps.  Here the exact product is computed.
Numerical experiment only; see docs/Q5-spacetime-models.md."""
import numpy as np


def mobius(K):
    mu = np.ones(K + 1, dtype=np.int8); mu[0] = 0
    is_p = np.ones(K + 1, dtype=bool)
    for p in range(2, K + 1):
        if is_p[p]:
            is_p[2 * p::p] = False
            mu[p::p] *= -1
            mu[p * p::p * p] = 0
    return mu


def amplitudes(E, eps, theta, K, mu=None, checkpoints=(), init=None, vec=False):
    """|A_k|^2 from the exact product, at the requested checkpoints, plus the norm sum
    sum_{n<=k} log(l_{n+1}/l_n) |A_n|^2."""
    mu = mobius(K) if mu is None else mu
    a, b = (1.0 + 0j, np.exp(1j * theta)) if init is None else init
    out, norm, cps = {}, 0.5 * np.log(2.0) * 2.0, set(checkpoints)
    for n in range(2, K + 1):
        if mu[n]:
            r = eps * mu[n] / np.sqrt(n); ph = np.exp(-1j * E * np.log(n)); d = 1 - r * r
            a, b = ((1 + r * r) * a - 2 * r * ph * b) / d, (-2 * r * np.conj(ph) * a + (1 + r * r) * b) / d
        s = abs(a) ** 2 + abs(b) ** 2
        norm += 0.5 * np.log1p(1.0 / n) * s
        if n in cps:
            out[n] = (a, b) if vec else (s, norm)
    return out


def first_order(E, eps, theta, K, mu=None, checkpoints=()):
    """The papers' approximation: |A_k|^2 = e^{2R}(1-cos(Phi-theta)) + e^{-2R}(1+cos(Phi-theta)),
    with e^{-i Phi} R = 2 * sum_{n<=k} rho_n n^{-iE} in the normalisation of T_n above."""
    mu = mobius(K) if mu is None else mu
    n = np.arange(1, K + 1)
    terms = np.where(n >= 2, eps * mu[1:] / np.sqrt(n) * np.exp(-1j * E * np.log(n)), 0)
    S = 2 * np.cumsum(terms)
    out = {}
    for k in checkpoints:
        R, Phi = abs(S[k - 1]), -np.angle(S[k - 1])
        c = np.cos(Phi - theta)
        out[k] = np.exp(2 * R) * (1 - c) + np.exp(-2 * R) * (1 + c)
    return out


def tuned_theta(E, eps, K, mu, checkpoints=()):
    """Exact tuning: A_k = P_k (1, e^{i theta}); minimise |A_k|^2 over theta in closed form.
    Returns {k: (theta*, min |A_k|^2, max |A_k|^2)}."""
    c1 = amplitudes(E, eps, 0, K, mu, checkpoints, init=(1.0 + 0j, 0j), vec=True)
    c2 = amplitudes(E, eps, 0, K, mu, checkpoints, init=(0j, 1.0 + 0j), vec=True)
    out = {}
    for k in checkpoints:
        (a1, b1), (a2, b2) = c1[k], c2[k]
        base = abs(a1) ** 2 + abs(b1) ** 2 + abs(a2) ** 2 + abs(b2) ** 2
        cross = np.conj(a1) * a2 + np.conj(b1) * b2          # |A|^2 = base + 2 Re(cross e^{i theta})
        out[k] = ((np.pi - np.angle(cross)) % (2 * np.pi), base - 2 * abs(cross), base + 2 * abs(cross))
    return out


if __name__ == "__main__":
    g1 = 14.134725141734693; K = 10 ** 6; mu = mobius(K); cps = (10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6)
    for eps in (0.25, 0.05):
        print("eps =", eps)
        for name, E in (("first zero", g1), ("E=17", 17.0), ("E=24", 24.0)):
            t = tuned_theta(E, eps, K, mu, cps)
            print("  ", name, " theta*(k):", " ".join(f"{t[k][0]:.4f}" for k in cps), "| min:", " ".join(f"{t[k][1]:.3g}" for k in cps), "| max:", " ".join(f"{t[k][2]:.3g}" for k in cps))
        th = tuned_theta(g1, eps, K, mu, (K,))[K][0]
        ex = amplitudes(g1, eps, th, K, mu, cps); fo = first_order(g1, eps, th, K, mu, cps)
        print("   zero, theta fixed at theta*(1e6): exact |A_k|^2:", " ".join(f"{ex[k][0]:.4g}" for k in cps), "| first order:", " ".join(f"{fo[k]:.4g}" for k in cps), "| norm sum:", f"{ex[K][1]:.4g}")
        print(f"   slope 1e3..1e6: {np.log(ex[10**6][0] / ex[10**3][0]) / np.log(10**3):.4f};  first-order prediction -4 eps/|zeta'(rho_1)| = {-4 * eps / 0.7932:.4f}")
