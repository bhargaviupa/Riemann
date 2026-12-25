"""Vectorised machinery for Gonek's symmetrised finite-Euler-product model on the critical line.

zeta_X(1/2+it) = 2 |P_X(1/2+it)| e^{-i theta(t)} cos h_X(t),   h_X(t) = theta(t) - f_X(t)
(star version: h*_X = h_X - Im F2((-1/2+it) log X)), so the zeros on the line are exactly the
solutions of h = pi/2 (mod pi).  Branch of the k-th zero: h = (k - 3/2) pi.

f_X(t) = sum_{n <= X^2} Lambda_X(n) sin(t log n) / (sqrt(n) log n)
       = 2 A(X^2) - A(X) - (B(X^2) - B(X)) / log X,
A(Y) = sum_{n<=Y} a_n sin(t log n),  B(Y) = sum_{n<=Y} a_n log n sin(t log n),  a_n = Lambda(n)/(log n sqrt n).

f is evaluated through Taylor expansions about fixed centres c_j:
  sum a_n e^{i(c+tau) log n} = sum_k (i tau ell)^k / k! * M_k(c),  M_k(c) = sum a_n (log n/ell)^k e^{i c log n},
with cumulative moments M_k stored at every cut point Y in {p_N, p_N^2}.
"""
import math
import numpy as np
from scipy.special import loggamma, exp1, psi

LOGPI = math.log(math.pi)


def theta(t):
    t = np.asarray(t, dtype=float)
    return np.imag(loggamma(0.25 + 0.5j * t)) - 0.5 * t * LOGPI


def theta_p(t):
    t = np.asarray(t, dtype=float)
    return 0.5 * np.real(psi(0.25 + 0.5j * t)) - 0.5 * LOGPI


def F2(z):
    z = np.asarray(z, dtype=complex)
    return (np.exp(-2 * z) - np.exp(-z)) / z - 2 * exp1(2 * z) + exp1(z)


def F2p(z):
    z = np.asarray(z, dtype=complex)
    return (np.exp(-z) - np.exp(-2 * z)) / z ** 2


def star_corr(t, L):
    """Im F2((-1/2+it)L) and its t-derivative."""
    z = (-0.5 + 1j * np.asarray(t, dtype=float)) * L
    return np.imag(F2(z)), np.imag(1j * L * F2p(z))


# ---------------------------------------------------------------- primes
def small_primes(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.flatnonzero(s)


def segment_primes(lo, hi, base):
    """primes in [lo, hi) (base must contain all primes <= sqrt(hi))."""
    seg = np.ones(hi - lo, dtype=bool)
    for p in base:
        p = int(p)
        if p * p >= hi:
            break
        start = max(p * p, ((lo + p - 1) // p) * p)
        seg[start - lo::p] = False
    if lo < 2:
        seg[:2 - lo] = False
    return np.flatnonzero(seg).astype(np.int64) + lo


def higher_prime_powers(Ymax, base):
    """(n, k) for n = p^k <= Ymax, k >= 2."""
    out = []
    for p in base:
        p = int(p)
        if p * p > Ymax:
            break
        q, k = p * p, 2
        while q <= Ymax:
            out.append((q, k))
            q *= p
            k += 1
    out.sort()
    return np.array([o[0] for o in out], dtype=np.int64), np.array([o[1] for o in out], dtype=float)


def term_blocks(Ymax, seg_size=1 << 24, block=1 << 18):
    """Yield (n, log n, a_n) for prime powers n <= Ymax, increasing n, in blocks."""
    base = small_primes(int(math.isqrt(Ymax)) + 2)
    hp_n, hp_k = higher_prime_powers(Ymax, base)
    lo = 2
    while lo <= Ymax:
        hi = min(lo + seg_size, Ymax + 1)
        pr = segment_primes(lo, hi, base)
        m = (hp_n >= lo) & (hp_n < hi)
        n = np.concatenate([pr, hp_n[m]])
        k = np.concatenate([np.ones(len(pr)), hp_k[m]])
        o = np.argsort(n, kind="stable")
        n, k = n[o], k[o]
        nf = n.astype(float)
        ln = np.log(nf)
        a = 1.0 / (k * np.sqrt(nf))
        for i in range(0, len(n), block):
            yield n[i:i + block], ln[i:i + block], a[i:i + block]
        lo = hi


# ---------------------------------------------------------------- moments
def accumulate_moments(blocks, cuts, centers, K, ell, recur_step=None):
    """M[c, k, j] = sum_{n <= cuts[c]} a_n (log n/ell)^k e^{i centers[j] log n},  k = 0..K+1."""
    cuts = np.asarray(cuts, dtype=np.int64)
    J = len(centers)
    out = np.zeros((len(cuts), K + 2, J), dtype=complex)
    ci = 0
    centers = np.asarray(centers, dtype=float)

    KL = 10                                   # local powers; ln-width of a piece <= WIDTH
    WIDTH = 0.2
    kk = np.arange(K + 2)[:, None]
    jj = np.arange(KL + 1)[None, :]
    from scipy.special import comb
    Cb = comb(kk, jj)                         # C(k, j), zero for j > k
    R = np.zeros((K + 2, J), dtype=complex)

    def add_piece(ln, a):
        # local expansion about lam0: (ln/ell)^k = sum_j C(k,j) (lam0/ell)^(k-j) (d/ell)^j
        nonlocal R
        lam0 = 0.5 * (ln[0] + ln[-1])
        W = np.empty((J, len(ln)), dtype=complex)
        if recur_step is None:
            W[:] = np.exp(1j * np.outer(centers, ln)) * a[None, :]
        else:
            W[0] = a * np.exp(1j * centers[0] * ln)
            step = np.exp(1j * recur_step * ln)
            for j in range(1, J):
                np.multiply(W[j - 1], step, out=W[j])
        d = (ln - lam0) / ell
        V = np.empty((KL + 1, len(ln)), dtype=complex)
        V[0] = 1.0
        for j in range(1, KL + 1):
            V[j] = V[j - 1] * d
        m = V @ W.T                                       # (KL+1, J)
        pw = (lam0 / ell) ** np.maximum(kk - jj, 0)
        B = Cb * pw
        R += B @ m

    def add(ln, a):
        if len(ln) == 0:
            return
        b = np.floor(ln / WIDTH)
        cut = np.flatnonzero(np.diff(b)) + 1
        start = 0
        for c in list(cut) + [len(ln)]:
            add_piece(ln[start:c], a[start:c])
            start = c

    def rec():
        return R.copy()

    for n, ln, a in blocks:
        if ci >= len(cuts):
            break
        pos = np.searchsorted(n, cuts[ci:], side="right")
        start = 0
        for p in pos:
            if p >= len(n):
                break
            add(ln[start:p], a[start:p])
            start = p
            out[ci] = rec()
            ci += 1
        add(ln[start:], a[start:])
    while ci < len(cuts):
        out[ci] = rec()
        ci += 1
    return out


class Model:
    """Holds the Taylor data for all N and evaluates h, h' on grids and at points."""

    def __init__(self, primes_N, Mcuts, cut_index, centers, radius, K, ell, step):
        self.p = np.asarray(primes_N)        # p[N-1] = p_N
        self.M = Mcuts
        self.ci = cut_index                  # dict value -> row
        self.c = np.asarray(centers, float)
        self.radius, self.K, self.ell = radius, K, ell
        nt = int(round(2 * radius / step))
        self.tau = -radius + step * np.arange(nt)
        k = np.arange(K + 1)
        fact = np.array([math.factorial(int(i)) for i in k], dtype=float)
        self.fact = fact
        self.T = (1j * self.tau[:, None] * ell) ** k[None, :] / fact[None, :]
        self.grid = (self.c[:, None] + self.tau[None, :]).ravel()
        self.theta = theta(self.grid)
        self.theta_p = theta_p(self.grid)

    def G(self, N):
        X = int(self.p[N - 1])
        L = math.log(X)
        MX, MY = self.M[self.ci[X]], self.M[self.ci[X * X]]
        K, ell = self.K, self.ell
        return 2 * MY[:K + 1] - MX[:K + 1] - (ell / L) * (MY[1:K + 2] - MX[1:K + 2]), L

    def grid_h(self, N, star):
        G, L = self.G(N)
        f = np.imag(self.T @ G).T.ravel()
        fp = np.imag(1j * self.ell * (self.T[:, :self.K] @ G[1:])).T.ravel()
        h = self.theta - f
        hp = self.theta_p - fp
        if star:
            a, b = star_corr(self.grid, L)
            h = h - a
            hp = hp - b
        return h, hp, G, L

    def point_h(self, G, L, t, star):
        t = np.asarray(t, float)
        j = np.clip(np.rint((t - self.c[0]) / (self.c[1] - self.c[0])).astype(int), 0, len(self.c) - 1)
        tau = t - self.c[j]
        z = 1j * tau * self.ell
        k = np.arange(self.K + 1)
        P = z[:, None] ** k[None, :] / self.fact[None, :]
        Gj = G[:, j].T                                    # (npts, K+1)
        f = np.imag(np.sum(P * Gj, axis=1))
        fp = np.imag(1j * self.ell * np.sum(P[:, :self.K] * Gj[:, 1:], axis=1))
        h = theta(t) - f
        hp = theta_p(t) - fp
        if star:
            a, b = star_corr(t, L)
            h, hp = h - a, hp - b
        return h, hp


def find_zeros(model, N, star, tmin=None):
    """All crossings of h = pi/2 (mod pi) on the model grid, refined. Returns dict."""
    h, hp, G, L = model.grid_h(N, star)
    tg = model.grid
    if tmin is not None:
        m = tg >= tmin
        tg, h, hp = tg[m], h[m], hp[m]
    u = h / math.pi + 0.5
    k = np.floor(u)
    dk = np.diff(k)
    idx = np.flatnonzero(dk != 0)
    multi = idx[np.abs(dk[idx]) > 1]
    # refine single crossings by safeguarded Newton
    single = idx[np.abs(dk[idx]) == 1]
    lev = np.maximum(k[single], k[single + 1])          # crossed integer value of u
    a, b = tg[single].copy(), tg[single + 1].copy()
    target = (lev - 0.5) * math.pi
    ha = h[single] - target
    x = a + (b - a) * ha / (ha - (h[single + 1] - target))
    for _ in range(30):
        hv, hpv = model.point_h(G, L, x, star)
        g = hv - target
        neg = np.sign(g) == np.sign(ha)
        a = np.where(neg, x, a)
        ha = np.where(neg, g, ha)
        b = np.where(neg, b, x)
        with np.errstate(divide="ignore", invalid="ignore"):
            xn = x - g / hpv
        bad = ~((xn > np.minimum(a, b)) & (xn < np.maximum(a, b))) | ~np.isfinite(xn)
        xn = np.where(bad, 0.5 * (a + b), xn)
        if np.all(np.abs(xn - x) < 1e-13):
            x = xn
            break
        x = xn
    hv, hpz = model.point_h(G, L, x, star)
    resid = np.abs(hv - target)
    return dict(t=x, branch=(lev + 1).astype(int), up=dk[single] > 0, resid=resid, hpz=hpz,
                single_idx=single,
                multi_t=tg[multi], multi_dk=dk[multi], grid=tg, h=h, hp=hp, L=L)
