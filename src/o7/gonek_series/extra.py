"""Extra analyses used by run.py: continuation in real X, explicit-formula prediction for the star zeros."""
import os, math
import numpy as np
import mpmath as mp
from scipy.special import psi
from core import small_primes, theta, F2, F2p, star_corr, LOGPI


def continuation(R, PR, Xmax=60.0, dX=0.005):
    """Follow each zero continuously in real X (Gonek's weights are continuous in X) by Newton steps,
    from X = 2 to Xmax; compare with t_N at the primes; record min h'(t(X)) and max step."""
    base = small_primes(int(Xmax * Xmax) + 1)
    nn, lam = [], []
    for p in base:
        p = int(p); q = p
        while q <= Xmax * Xmax:
            nn.append(q); lam.append(math.log(p)); q *= p
    nn = np.array(nn, float); lam = np.array(lam); ln = np.log(nn); isq = 1 / np.sqrt(nn)
    pr = [int(p) for p in base if p <= Xmax]
    Xs = np.unique(np.concatenate([np.arange(2.0, Xmax, dX), np.array(pr, float)]))
    tgt = (np.arange(1, 6) - 1.5) * math.pi
    out = {}
    for key, star in (("plain", False), ("star", True)):
        t = np.array([R[(key, n, "t")][0] for n in range(5)])
        minhp = np.full(5, np.inf); maxstep = np.zeros(5); devp = 0.0
        for X in Xs:
            L = math.log(X)
            w = np.where(nn <= X, lam, lam * (2 - ln / L)) / ln * (nn <= X * X) * isq
            t_old = t.copy()
            for _ in range(8):
                ph = np.outer(t, ln)
                h = theta(t) - np.sin(ph) @ w
                hp = 0.5 * np.real(psi(0.25 + 0.5j * t)) - 0.5 * LOGPI - np.cos(ph) @ (w * ln)
                if star:
                    a, b = star_corr(t, L)
                    h, hp = h - a, hp - b
                t = t - (h - tgt) / hp
            minhp = np.minimum(minhp, hp)
            maxstep = np.maximum(maxstep, np.abs(t - t_old))
            if abs(X - round(X)) < 1e-12 and int(round(X)) in pr:
                N = pr.index(int(round(X))) + 1
                ref = np.array([R[(key, n, "t")][N - 1] for n in range(5)])
                devp = max(devp, float(np.max(np.abs(t - ref))))
        out[key] = dict(minhp=minhp, maxstep=maxstep, devp=devp, nX=len(Xs), Xmax=Xmax, dX=dX)
    return out


def zeta_zeros(cache, K=200):
    f = os.path.join(cache, "zeros%d.npy" % K)
    if os.path.exists(f):
        return np.load(f)
    mp.mp.dps = 15
    z = np.array([float(mp.zetazero(k).imag) for k in range(1, K + 1)])
    np.save(f, z)
    return z


def predict_star(zeros, Ns, PR):
    """Zero near gamma_n of
         h*_pred(t) = pi (N(t) - 1) - sum_rho Im F2(i (t - gamma) L) - sum_{k=1..3} Im F2((1/2 + 2k + it) L),
    i.e. Gonek's identity log zeta = log P*_X + sum_rho F2((s - rho) L) + sum_k F2((s + 2k) L) taken on the line,
    with the first len(zeros) zeros (all known to lie on the line) and their conjugates."""
    Ns = np.asarray(Ns)
    L = np.log(PR[Ns - 1].astype(float))
    out = {}
    for n in range(5):
        gn = zeros[n]
        oth = np.concatenate([np.delete(zeros, n), -zeros])
        tgt = (n + 1 - 1.5) * math.pi
        t = np.full(len(Ns), gn + 1e-6)
        for _ in range(12):
            y = t - gn
            z = 1j * y * L
            v = tgt - np.imag(F2(z)) + 0.5 * math.pi * np.sign(y)
            d = -np.imag(F2p(z) * 1j * L)
            Z = 1j * (t[:, None] - oth[None, :]) * L[:, None]
            v = v - np.imag(F2(Z)).sum(axis=1)
            d = d - np.imag(F2p(Z) * 1j * L[:, None]).sum(axis=1)
            for k in (1, 2, 3):
                zk = (0.5 + 2 * k + 1j * t) * L
                v = v - np.imag(F2(zk)); d = d - np.imag(F2p(zk) * 1j * L)
            t = t - (v - tgt) / d
        out[n] = t
    return out
