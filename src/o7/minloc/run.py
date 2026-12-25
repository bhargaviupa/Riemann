"""Where is the local minimum of |P_N(s_N + it)| nearest gamma_1 = 14.134725, as N grows?
Raw product, and with the pole-of-zeta term removed:  log|P_N| + Re E1((s-1) log p_N)."""
import numpy as np
from mpmath import e1, mpc
g1 = 14.134725141734693
ts = np.arange(12.9, 15.4, 0.0005)
M = 100000
lim = 1400000
sieve = np.ones(lim + 1, bool); sieve[:2] = False
for i in range(2, int(lim ** .5) + 1):
    if sieve[i]: sieve[i * i::i] = False
P = np.nonzero(sieve)[0][:M].astype(float)
checks = sorted(set(list(range(1, 41)) + [50, 70, 100, 150, 200, 300, 500, 700, 1000, 1500, 2000, 3000, 5000, 7000, 10000, 20000, 30000, 50000, 70000, 100000]))

def nearest_min(t, y):
    idx = [i for i in range(1, len(y) - 1) if y[i] < y[i - 1] and y[i] <= y[i + 1]]
    if not idx: return None, None, 0
    i = min(idx, key=lambda i: abs(t[i] - g1))
    a, b, c = y[i - 1], y[i], y[i + 1]; h = t[1] - t[0]
    d = 0.5 * (a - c) / (a - 2 * b + c)
    return t[i] + d * h, b - 0.25 * (a - c) * d, len([j for j in idx if abs(t[j] - g1) < 1])

def corr(N):
    L = np.log(P[N - 1])
    return np.array([float(e1(mpc(-0.5, t) * L).real) for t in ts])

rows = []
cum = np.zeros_like(ts); done = 0
for N in checks:
    if N <= 40:
        sig = 0.5 - 0.5 * 3.0 ** -N           # the user's series 1/3 + 1/9 + ... exactly
        y = -np.sum(np.log(np.abs(1 - P[:N, None] ** -sig * np.exp(-1j * np.outer(np.log(P[:N]), ts)))), axis=0)
    else:                                       # s_N = 1/2 to within 3^-40
        while done < N:
            k = min(N, done + 4000)
            lp = np.log(P[done:k])
            cum -= np.sum(np.log(np.abs(1 - np.exp(-0.5 * lp)[:, None] * np.exp(-1j * np.outer(lp, ts)))), axis=0)
            done = k
        y = cum.copy()
    if N == 40:
        cum = y.copy(); done = 40
    tr, vr, nr = nearest_min(ts, y)
    yc = y + corr(N)
    tc, vc, nc = nearest_min(ts, yc)
    fr = "none in window" if tr is None else f"t={tr:9.4f} (t-g1={tr-g1:+.4f}) |P|={np.exp(vr):.3e} minima within 1: {nr:>2}"
    fc = "none in window" if tc is None else f"t={tc:9.4f} (t-g1={tc-g1:+.5f}) |P|={np.exp(vc):.4f}"
    print(f"{N:>6} {int(P[N-1]):>8}  raw: {fr}   pole-corrected: {fc}", flush=True)
