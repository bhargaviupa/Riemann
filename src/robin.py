"""Checks for docs/E4-robin-nicolas.md.
(1) Mertens: prod_{p<=x}(1-1/p)^-1 / (e^gamma log x) -> 1.
(2) Robin: sigma(n) < e^gamma n loglog n for 5040 < n <= N; list of exceptions <= 5040.
(3) Nicolas: log f(x) = gamma + loglog theta(x) + sum_{p<=x} log(1-1/p), compared with -2/(sqrt x log x).
(4) Robin's inequality along colossally abundant numbers up to log n ~ 10^6."""
import math
import numpy as np
EG = 0.5772156649015329

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

def mertens(x):
    p = primes_upto(x).astype(float)
    return float(np.exp(-np.log1p(-1 / p).sum()) / (math.exp(EG) * math.log(x)))

def robin(N):
    sig = np.zeros(N + 1, np.int64)
    for d in range(1, N + 1): sig[d::d] += d
    n = np.arange(3, N + 1)
    ratio = sig[3:] / (n * np.log(np.log(n)))
    exc = n[ratio >= math.exp(EG)]
    big = n > 5040
    i = np.argmax(ratio[big])
    return exc.tolist(), int(n[big][i]), float(ratio[big][i])

def nicolas(x):
    p = primes_upto(x).astype(float)
    theta = np.cumsum(np.log(p)); s = np.cumsum(np.log1p(-1 / p))
    logf = EG + np.log(np.log(theta[1:])) + s[1:]          # at x = p_k, k >= 2
    pk = p[1:]
    return pk, logf, logf * np.sqrt(pk) * np.log(pk)

def colossally_abundant(xmax):
    """n_eps = prod p^{a_p(eps)}; returns list of (log n, sigma(n)/(n loglog n)) for eps = F(p,1), p <= xmax."""
    P = primes_upto(xmax).astype(float); out = []
    for q in P[P > 50][::max(1, len(P) // 400)]:
        eps = math.log(1 + 1 / q) / math.log(q)
        # exponent a_p = floor( log((p^{1+eps}-1)/(p^eps-1)) / log p ) - 1
        pe = np.exp(eps * np.log(P))
        a = np.floor(np.log((P * pe - 1) / (pe - 1)) / np.log(P) + 1e-12) - 1
        m = a >= 1
        logn = float((a[m] * np.log(P[m])).sum())
        logs = float((np.log1p(-P[m] ** (-(a[m] + 1))) - np.log1p(-1 / P[m])).sum())
        out.append((logn, math.exp(logs) / math.log(logn)))
    return out

if __name__ == "__main__":
    for x in (10 ** 3, 10 ** 5, 10 ** 7): print(f"Mertens x={x}: ratio {mertens(x):.6f}")
    exc, nmax, rmax = robin(2 * 10 ** 6)
    print("exceptions to Robin's inequality up to 2e6:", exc)
    print(f"largest sigma(n)/(n loglog n) for 5040<n<=2e6: {rmax:.6f} at n={nmax}  (e^gamma={math.exp(EG):.6f})")
    pk, logf, sc = nicolas(2 * 10 ** 7)
    print("Nicolas: log f(p_k) < 0 for all 3 <= p_k <= 2e7:", bool((logf < 0).all()))
    for lo in (10 ** 3, 10 ** 5, 10 ** 6, 10 ** 7):
        m = (pk >= lo) & (pk < 2 * lo)
        print(f"  x in [{lo},{2*lo}): log f * sqrt(x) log x in [{sc[m].min():.3f}, {sc[m].max():.3f}]")
    ca = colossally_abundant(2 * 10 ** 6)
    print(f"colossally abundant numbers, log n from {ca[0][0]:.0f} to {ca[-1][0]:.0f}: max ratio {max(r for _, r in ca):.6f}, last {ca[-1][1]:.6f}")
