"""Search for series s_1, s_2, ... -> 1/2 that bring min_t |P_N(s_N + i t)| as close to 0 as possible.
P_N(s) = prod_{k<=N} (1 + p_k^-s + p_k^-2s + ...).  t is scanned over (0, T]."""
import os as _os
REPO = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
HERE_O7 = _os.path.dirname(_os.path.abspath(__file__))
import sys, numpy as np
sys.path.insert(0, REPO + '/src')
from series_euler import first_primes, partial_product, lower_bound
from mpmath import mp, mpf, mpc, fabs, findroot, diff, log as mlog
mp.dps = 30
NMAX, T, DT = 30, 100.0, 0.002
PR = np.array(first_primes(NMAX), float); LP = np.log(PR)
ts = np.arange(DT, T + DT / 2, DT)
PHASE = np.exp(-1j * np.outer(LP, ts))           # p^-it for every prime and t

def min_over_t(sig, N):
    y = -np.sum(np.log(np.abs(1 - (PR[:N] ** -sig)[:, None] * PHASE[:N])), axis=0)
    i = int(np.argmin(y)); return ts[i], y[i]

def refine(sig, N, t0):
    g = lambda t: mlog(fabs(partial_product(mpc(sig, t), N)))
    try: t0 = findroot(lambda t: diff(g, t), mpf(t0), tol=1e-25)
    except Exception: pass
    return float(t0), fabs(partial_product(mpc(sig, t0), N))

def run(S):
    out = []
    for N, s in enumerate(S[:NMAX], 1):
        t0, _ = min_over_t(float(s), N)
        t1, v = refine(mpf(s), N, t0)
        out.append((N, float(s), t1, v, lower_bound(mpf(s), N)))
    return out

def show(name, rows, every=(1, 2, 3, 5, 10, 15, 20, 25, 30)):
    print(f"\n{name}")
    print(f"{'N':>3} {'s_N':>10} {'t at min':>10} {'min |P_N|':>12} {'floor':>12}")
    for r in rows:
        if r[0] in every:
            print(f"{r[0]:>3} {r[1]:>10.6f} {r[2]:>10.4f} {mp.nstr(r[3], 6):>12} {mp.nstr(r[4], 6):>12}")
    print(f"    smallest over steps: {mp.nstr(min(r[3] for r in rows), 6)};  any exactly 0: {any(r[3] == 0 for r in rows)}")

def geo(q):     # terms a q^(k-1) with sum 1/2:  s_N = (1 - q^N) / 2
    return [(1 - mpf(q) ** N) / 2 for N in range(1, NMAX + 1)]

if __name__ == "__main__":
    fams = {
        "user's 1/3 + 1/9 + ...  (q = 1/3)": geo(mpf(1) / 3),
        "alternating 2/3 - 2/9 + ...  (q = -1/3)": geo(-mpf(1) / 3),
        "alternating, big swings (q = -0.9)": geo(-0.9),
        "alternating, huge swings (q = -0.99)": geo(-0.99),
        "slow from 0 (q = 0.9)": geo(0.9),
        "very slow from 0 (q = 0.99)": geo(0.99),
        "alternating harmonic / (2 ln 2)": [sum(mpf((-1) ** (k + 1)) / k for k in range(1, N + 1)) / (2 * mp.log(2)) for N in range(1, NMAX + 1)],
        "1/X_N, X = 1 + 1/2 + 1/4 + ... -> 2": [1 / (2 - mpf(2) ** (1 - N)) for N in range(1, NMAX + 1)],
        "creeps along 0+ : s_N = 1/2 - (1/2 - 1e-3)/sqrt(1 + N/1000)": [mpf(1) / 2 - (mpf(1) / 2 - mpf('1e-3')) / mp.sqrt(1 + mpf(N) / 1000) for N in range(1, NMAX + 1)],
    }
    res = {k: run(v) for k, v in fams.items()}
    for k, v in res.items(): show(k, v)

    # Optimiser: best ratio q in the geometric family, scored by the mean of log10 min|P_N| over N <= 30
    print("\nscan of the geometric family s_N = (1 - q^N)/2 (q < 0: alternating terms), score = mean log10 min_t |P_N|")
    best = None
    for q in np.concatenate([np.linspace(-0.999, 0.999, 41), [0.995, 0.998, 0.9995]]):
        sc = np.mean([min_over_t((1 - q ** N) / 2, N)[1] for N in range(1, NMAX + 1)]) / np.log(10)
        if best is None or sc < best[1]: best = (q, sc)
        print(f"  q = {q:+.4f}   score = {sc:+.3f}")
    print("best q:", best)

    # Free per-step search: any s in (0, 1], any t in (0, T]
    print("\nfree per-step search over s in [0.001, 1] and t in (0, 100]")
    for N in (1, 2, 3, 5, 10, 20, 30):
        bs = min(((s,) + min_over_t(s, N) for s in np.linspace(0.001, 1, 200)), key=lambda r: r[2])
        print(f"  N={N:>2}: best s = {bs[0]:.3f}, t = {bs[1]:.3f}, min |P_N| = {np.exp(bs[2]):.4e}, floor 2^-N = {2.0 ** -N:.4e}")
