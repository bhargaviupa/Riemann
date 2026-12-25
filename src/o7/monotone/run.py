"""O7 / monotone family, REAL exponent.

P_N(s) = prod_{k<=N} (1 + p_k^-s + p_k^-2s + ...) evaluated at s = s_N, where s_N is the N-th partial
sum of a series converging to 1/2 (or s_N = 1/X_N with X_N -> 2).

Writes:  output.txt (everything printed) and tables.md (markdown tables) in this directory.
"""
import os as _os
REPO = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
HERE_O7 = _os.path.dirname(_os.path.abspath(__file__))
import sys, time
sys.path.insert(0, REPO + '/src')
import series_euler as se
from mpmath import mp, mpf, zeta, ei, log, sqrt, psi, factorial, pi, nstr, findroot, power, inf
import numpy as np

OUTDIR = HERE_O7 + '/'
mp.dps = 30
T0 = time.time()
half = mpf(1) / 2

# ----------------------------------------------------------------------------------------------
# Series.  Each entry: (key, description, side, terms(k) for k>=1, closed-form s_N for any N)
# side 'below' : s_N = partial sum -> 1/2 from below
# side 'X'     : X_N = partial sum -> 2, s_N = 1/X_N
# The closed form is only used for large N; for N<=50 we check it against the partial sums.
# ----------------------------------------------------------------------------------------------
tri = lambda n: psi(1, n)          # sum_{k>=n} 1/k^2


def sqrt_slow_s(n):
    return half - 1 / (2 * sqrt(n + 1))


def log_slow_s(n):
    return half - 1 / (2 * log(n + 2))


def diff_terms(S):
    return lambda k: S(k) - (S(k - 1) if k > 1 else 0)


def Xsqrt(n):
    return 2 - 2 / sqrt(n + 1)


SERIES = [
    # --- partial sums increase to 1/2 ---
    ('geo3', '1/3+1/9+1/27+... (user)', 'below', lambda k: mpf(1) / 3 ** k, lambda n: half - mpf(3) ** (-n) / 2, lambda n: -mpf(3) ** (-n) / 2),
    ('geo2', '1/4+1/8+1/16+...', 'below', lambda k: mpf(1) / 2 ** (k + 1), lambda n: half - mpf(2) ** (-n - 1), lambda n: -mpf(2) ** (-n - 1)),
    ('tele', 'sum 1/(2k(k+1))', 'below', lambda k: mpf(1) / (2 * k * (k + 1)), lambda n: half - mpf(1) / (2 * (n + 1)), lambda n: -mpf(1) / (2 * (n + 1))),
    ('basel', 'sum 3/(pi^2 k^2)', 'below', lambda k: 3 / (pi ** 2 * k ** 2), lambda n: half - 3 / pi ** 2 * tri(n + 1), lambda n: -3 / pi ** 2 * tri(n + 1)),
    ('fact', 'sum k/(2(k+1)!)  [S_N=1/2-1/(2(N+1)!)]', 'below', lambda k: mpf(k) / (2 * factorial(k + 1)),
     lambda n: half - 1 / (2 * factorial(n + 1)), lambda n: -1 / (2 * factorial(n + 1))),
    ('sqrt', 'S_N = 1/2 - 1/(2 sqrt(N+1))  (slow)', 'below', diff_terms(sqrt_slow_s), sqrt_slow_s, lambda n: -1 / (2 * sqrt(n + 1))),
    ('logs', 'S_N = 1/2 - 1/(2 log(N+2))  (very slow)', 'below', diff_terms(log_slow_s), log_slow_s, lambda n: -1 / (2 * log(n + 2))),
    # --- partial sums X_N -> 2, s_N = 1/X_N ---
    ('Xgeo', 'X: 1+1/2+1/4+...', 'X', lambda k: mpf(2) ** (1 - k), lambda n: 2 - mpf(2) ** (1 - n), lambda n: mpf(2) ** (1 - n)),
    ('Xtele', 'X: sum 2/(k(k+1))', 'X', lambda k: mpf(2) / (k * (k + 1)), lambda n: 2 - mpf(2) / (n + 1), lambda n: mpf(2) / (n + 1)),
    ('Xbasel', 'X: sum 12/(pi^2 k^2)', 'X', lambda k: 12 / (pi ** 2 * k ** 2), lambda n: 2 - 12 / pi ** 2 * tri(n + 1), lambda n: 12 / pi ** 2 * tri(n + 1)),
    ('Xsqrt', 'X_N = 2 - 2/sqrt(N+1)  (slow, s_1=1.71)', 'X', diff_terms(Xsqrt), Xsqrt, lambda n: 2 / sqrt(n + 1)),
    ('Xup', 'X: 3-1/2-1/4-...  (X_N=2+2^(1-N) -> 2 from above)', 'X', lambda k: mpf(3) if k == 1 else -mpf(2) ** (1 - k),
     lambda n: 2 + mpf(2) ** (1 - n), lambda n: -mpf(2) ** (1 - n)),
    ('Xup1', 'X: 3-1/2-1/6-1/12-...  (X_N=2+1/N from above)', 'X',
     lambda k: mpf(3) if k == 1 else -mpf(1) / (k * (k - 1)), lambda n: 2 + mpf(1) / n, lambda n: -mpf(1) / n),
]


def s_from_terms(key, side, terms, N):
    S = se.partial_sums([terms(k) for k in range(1, N + 1)])
    return S if side == 'below' else [1 / x for x in S]


def s_closed(side, S, n):
    return S(n) if side == 'below' else 1 / S(n)


def delta_exact(side, tail, n):
    """s_N - 1/2 without cancellation: tail itself, or T/(2(2-T)) when X_N = 2 - T."""
    t = tail(n)
    return t if side == 'below' else t / (2 * (2 - t))


out_lines = []
md = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    out_lines.append(s)


# ----------------------------------------------------------------------------------------------
# 1. Small N (1..20) with the shared harness, closed form and truncated K=1,2,5, plus zeta(s_N)
# ----------------------------------------------------------------------------------------------
NS = 20
primes20 = se.first_primes(NS)
small = {}
for key, desc, side, terms, S, tail in SERIES:
    s_seq = s_from_terms(key, side, terms, 50)
    # check closed form against the actual partial sums
    err = max(abs(s_seq[n - 1] - s_closed(side, S, n)) for n in range(1, 51))
    assert err < mpf(10) ** -25, (key, err)
    err2 = max(abs(s_seq[n - 1] - half - delta_exact(side, tail, n)) for n in range(1, 51))
    assert err2 < mpf(10) ** -25, (key, err2)
    s_seq = s_seq[:NS]
    rows = se.run_sequence(s_seq)
    trunc = {K: se.run_sequence(s_seq, K=K) for K in (1, 2, 5)}
    small[key] = (s_seq, rows, trunc)
    P(f"\n=== {key}: {desc}   ({'s_N = S_N' if side == 'below' else 's_N = 1/X_N'})")
    P(f"{'N':>3} {'p':>3} {'s_N':>14} {'P_N(s_N)':>14} {'K=1':>12} {'K=2':>12} {'K=5':>12} {'P_N(1/2)':>12} {'zeta(s_N)':>12} {'lowbd':>8}")
    for i, r in enumerate(rows):
        N = r['N']
        z = zeta(r['s']) if r['s'] != 1 else inf
        Ph = se.partial_product(half, N, None, primes20)
        P(f"{N:>3} {r['p']:>3} {nstr(r['s'], 12):>14} {nstr(r['P'], 9):>14} "
          f"{nstr(trunc[1][i]['P'], 7):>12} {nstr(trunc[2][i]['P'], 7):>12} {nstr(trunc[5][i]['P'], 7):>12} "
          f"{nstr(Ph, 7):>12} {nstr(z, 7):>12} {nstr(r['lb'], 3):>8}")
    # sanity: every value real and > 1
    assert all(r['P'] > 1 for r in rows) and all(t['P'] > 1 for K in trunc for t in trunc[K])

# ----------------------------------------------------------------------------------------------
# 2. Large N with numpy logs.
#    L_N(s) = sum_{k<=N} -log(1 - p_k^-s)          (closed form)
#    L_N^K(s) = sum log((1 - x^(K+1))/(1 - x)),  x = p^-s   (truncated)
#    R_N = L_N(s_N) - L_N(1/2), computed stably via delta_N = s_N - 1/2 (exact, mpmath)
# ----------------------------------------------------------------------------------------------
def primes_upto(n):
    sv = np.ones(n + 1, dtype=bool)
    sv[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = False
    return np.nonzero(sv)[0]


NMAX = 10 ** 6
PR = primes_upto(15_500_000)[:NMAX + 1].astype(np.float64)
assert int(PR[NMAX - 1]) == 15485863
LP = np.log(PR)
XH = PR ** -0.5
LH_cum = np.cumsum(-np.log1p(-XH))                       # L_N(1/2)
D_cum = np.cumsum(LP * XH / (1 - XH))                     # -d/ds L_N(s) at s=1/2
BIG = [50, 100, 1000, 10 ** 4, 10 ** 5, 10 ** 6]


def L_closed(s, N):
    x = np.exp(-float(s) * LP[:N])
    return float(np.sum(-np.log1p(-x)))


def L_trunc(s, N, K):
    x = np.exp(-float(s) * LP[:N])
    return float(np.sum(np.log1p(x * (1 - x ** K) / (1 - x))))   # 1+x+..+x^K = 1 + x(1-x^K)/(1-x)


def R_stable(delta, N):
    if abs(delta) < mpf(10) ** -250:
        return -delta * mpf(D_cum[N - 1])
    d = float(delta)
    e = np.expm1(-d * LP[:N])                    # p^-delta - 1
    xs = XH[:N] * (1 + e)                        # p^-s
    # L(s)-L(1/2) = sum log((1-x_h)/(1-x_s)) = sum log1p((x_s - x_h)/(1 - x_s)),  x_s - x_h = x_h*e
    return mpf(float(np.sum(np.log1p(XH[:N] * e / (1 - xs)))))


def Li_mid(s, N):
    """Li(x^(1-s)) = Ei((1-s) log x) at x = midpoint of p_N and p_{N+1}."""
    x = (PR[N - 1] + PR[N]) / 2
    return ei((1 - mpf(s)) * log(mpf(x)))


P("\n\n=== Large N: log P_N(s_N) (closed form), R_N = log P_N(s_N) - log P_N(1/2), heuristic H = p^(1-s)/((1-s)log p)")
big = {}
for key, desc, side, terms, S, tail in SERIES:
    P(f"\n--- {key}: {desc}")
    P(f"{'N':>8} {'s_N - 1/2':>12} {'log P_N(s_N)':>14} {'log P_N(1/2)':>14} {'R_N':>12} {'sum p^-s':>12} "
      f"{'H_N':>12} {'Li(p^(1-s))':>12} {'K=1':>10} {'K=2':>10} {'K=5':>10}")
    big[key] = {}
    for N in BIG:
        delta = delta_exact(side, tail, N)
        s = half + delta
        Lc = L_closed(s, N)
        R = R_stable(delta, N)
        Lh = float(LH_cum[N - 1])
        sp = float(np.sum(np.exp(-float(s) * LP[:N])))
        pN = mpf(PR[N - 1])
        H = pN ** (1 - s) / ((1 - s) * log(pN))
        Li = Li_mid(s, N)
        tK = [L_trunc(s, N, K) for K in (1, 2, 5)]
        big[key][N] = dict(s=s, delta=delta, L=Lc, R=R, Lh=Lh, sp=sp, H=H, Li=Li, tK=tK)
        P(f"{N:>8} {nstr(delta, 3):>12} {Lc:>14.6f} {Lh:>14.6f} {nstr(R, 4):>12} {sp:>12.4f} {nstr(H, 6):>12} "
          f"{nstr(Li, 7):>12} {tK[0]:>10.3f} {tK[1]:>10.3f} {tK[2]:>10.3f}")

# ----------------------------------------------------------------------------------------------
# 3. Renormalisation check: is  log P_N(s) - Li(p_N^(1-s))  ->  log|zeta(s)|  (+ 1/2 log 2 at s = 1/2)?
#    Explicit formula: sum_{n<=x} Lambda(n)/(n^s log n) = log zeta(s) + Li(x^(1-s)) - sum_rho Li(x^(rho-s)) + ...
#    and log P_N(s) differs from that sum by the prime powers p^k > x, p <= x:
#    for k = 2 at s = 1/2 that is (1/2) sum_{sqrt x < p <= x} 1/p -> (1/2) log 2.
# ----------------------------------------------------------------------------------------------
P("\n\n=== Renormalisation:  E_N(s) = log P_N(s) - Li(x^(1-s)) - log|zeta(s)|, x = (p_N+p_{N+1})/2")
P("    prediction: E_N(s) -> 0 for 1/2 < s < 1 (under RH), and -> (1/2) log 2 = 0.34657 at s = 1/2")
svals = [mpf('0.5'), mpf('0.55'), mpf('0.6'), mpf('0.75'), mpf('0.9')]
P(f"{'N':>8} " + ' '.join(f"{'s=' + nstr(s, 3):>12}" for s in svals))
renorm = {}
for N in BIG:
    row = []
    for s in svals:
        E = L_closed(s, N) - Li_mid(s, N) - log(abs(zeta(s)))
        row.append(E)
    renorm[N] = row
    P(f"{N:>8} " + ' '.join(f"{nstr(E, 6):>12}" for E in row))
# k=2 excess at s=1/2 for N=10^6 directly
x = (PR[NMAX - 1] + PR[NMAX]) / 2
k2 = 0.5 * float(np.sum(1 / PR[:NMAX][PR[:NMAX] > np.sqrt(x)]))
P(f"k=2 excess (1/2) sum_(sqrt x<p<=x) 1/p at N=10^6: {k2:.5f}   (1/2)log2 = {0.5*np.log(2):.5f}")
P(f"prediction for P_N(1/2)/exp(Li(sqrt x)): sqrt2*|zeta(1/2)| = {nstr(sqrt(2)*abs(zeta(half)), 8)}")

# split E_N(1/2) = [log P_N - S_Lambda(x)] + [S_Lambda(x) - Li - log|zeta|],
# S_Lambda(x, s) = sum_{p^k <= x} p^(-ks)/k  (the explicit-formula side), and compare the second bracket
# with the zero sum  -sum_rho Li(x^(rho-1/2)) ~ (psi(x) - x + log 2 pi)/(sqrt(x) log x).
P("\nDecomposition at s=1/2:  excess = log P_N - S_Lambda(x);  Z = S_Lambda - Li - log|zeta|;  "
  "zero-sum proxy = (psi(x)-x+log 2pi)/(sqrt(x) log x)")
P(f"{'N':>8} {'E_N(1/2)':>10} {'excess':>10} {'Z':>10} {'proxy':>10} {'(psi-x)/sqrt x':>15}")
decomp = {}
for N in BIG:
    x = (PR[N - 1] + PR[N]) / 2
    lx = np.log(x)
    kmax = np.floor(lx / LP[:N]).astype(int)          # largest k with p^k <= x  (>=1 since p <= x)
    SL = 0.0
    for k in range(1, int(kmax.max()) + 1):
        m = kmax >= k
        SL += float(np.sum(XH[:N][m] ** k)) / k
    psi_x = float(np.sum(LP[:N] * kmax))
    L = float(LH_cum[N - 1])
    Li = Li_mid(half, N)
    Z = SL - Li - log(abs(zeta(half)))
    proxy = (psi_x - x + np.log(2 * np.pi)) / (np.sqrt(x) * lx)
    decomp[N] = (L - Li - log(abs(zeta(half))), L - SL, Z, proxy, (psi_x - x) / np.sqrt(x))
    P(f"{N:>8} {nstr(decomp[N][0], 6):>10} {L - SL:>10.5f} {nstr(Z, 5):>10} {proxy:>10.5f} {(psi_x - x)/np.sqrt(x):>15.4f}")

# ----------------------------------------------------------------------------------------------
# 4. Inverse design: the series that would HOLD P_N(s_N) = C (real).  s_N := sigma_N(C) solving P_N(s) = C.
#    P_N(s) decreases in s (s>0), so sigma_N is unique; sigma_N increases to zeta^{-1}(C) > 1, never to 1/2.
# ----------------------------------------------------------------------------------------------
P("\n\n=== Inverse design: s_N solving P_N(s_N) = C exactly (closed form); the implied series has partial sums s_N")
P(f"{'N':>8} " + ' '.join(f"{'C=' + str(C):>14}" for C in (2, 10, 100)))
inv = {}


def solve_sigma(C, N):
    f = lambda s: L_closed(s, N) - np.log(C)
    lo, hi = 1e-6, 60.0
    if f(lo) < 0:
        return None
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


for N in [1, 2, 3, 5, 10, 20, 100, 10 ** 4, 10 ** 6]:
    vals = [solve_sigma(C, N) for C in (2, 10, 100)]
    inv[N] = vals
    P(f"{N:>8} " + ' '.join(f"{('%.8f' % v) if v is not None else '  (C<P_N(0+))':>14}" for v in vals))
def zeta_inv(C):
    lo, hi = mpf('1.0000001'), mpf(30)          # zeta decreasing on (1, inf)
    for _ in range(120):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if zeta(mid) > C else (lo, mid)
    return (lo + hi) / 2


zinv = [zeta_inv(C) for C in (2, 10, 100)]
P(f"{'limit':>8} " + ' '.join(f"{nstr(z, 9):>14}" for z in zinv) + "   = zeta^{-1}(C)")

# ----------------------------------------------------------------------------------------------
# 5. Markdown tables
# ----------------------------------------------------------------------------------------------
md.append("## Small N: P_N(s_N), closed form (C) and truncated K=1,2,5; zeta(s_N)\n")
for key in ['geo3', 'tele', 'logs', 'Xgeo', 'Xbasel', 'Xup']:
    s_seq, rows, trunc = small[key]
    desc = [d for k, d, *_ in SERIES if k == key][0]
    md.append(f"\n**{key}** ({desc})\n")
    md.append("| N | p_N | s_N | P_N(s_N) | K=1 | K=2 | K=5 | P_N(1/2) | zeta(s_N) |")
    md.append("|---|---|---|---|---|---|---|---|---|")
    for i in [0, 1, 2, 3, 4, 6, 9, 14, 19]:
        r = rows[i]
        z = 'pole' if r['s'] == 1 else nstr(zeta(r['s']), 5)
        Ph = se.partial_product(half, r['N'], None, primes20)
        md.append(f"| {r['N']} | {r['p']} | {nstr(r['s'], 8)} | {nstr(r['P'], 6)} | {nstr(trunc[1][i]['P'], 5)} | "
                  f"{nstr(trunc[2][i]['P'], 5)} | {nstr(trunc[5][i]['P'], 5)} | {nstr(Ph, 5)} | {z} |")

md.append("\n## Large N: log P_N(s_N) (closed form)\n")
md.append("| series | " + ' | '.join(f"N={N}" for N in BIG) + " |")
md.append("|---|" + "---|" * len(BIG))
md.append("| fixed s=1/2 | " + ' | '.join(f"{LH_cum[N-1]:.3f}" for N in BIG) + " |")
for key, *_ in SERIES:
    md.append(f"| {key} | " + ' | '.join(f"{big[key][N]['L']:.3f}" for N in BIG) + " |")
md.append("| H_N at s=1/2: 2 sqrt(p)/log p | " + ' | '.join(
    f"{2*np.sqrt(PR[N-1])/LP[N-1]:.3f}" for N in BIG) + " |")
md.append("| Li(sqrt p_N) | " + ' | '.join(f"{float(Li_mid(half, N)):.3f}" for N in BIG) + " |")

md.append("\n## R_N = log P_N(s_N) - log P_N(1/2)  (does the series matter?)\n")
md.append("| series | " + ' | '.join(f"N={N}" for N in BIG) + " |")
md.append("|---|" + "---|" * len(BIG))
for key, *_ in SERIES:
    md.append(f"| {key} | " + ' | '.join(nstr(big[key][N]['R'], 3) for N in BIG) + " |")

md.append("\n## Truncated factors at N = 10^4 and 10^6: log P_N^(K)(s_N) vs closed form\n")
md.append("| series | N | K=1 | K=2 | K=5 | closed |")
md.append("|---|---|---|---|---|---|")
for key in ['geo3', 'logs', 'Xgeo', 'Xsqrt']:
    for N in (10 ** 4, 10 ** 6):
        b = big[key][N]
        md.append(f"| {key} | {N} | {b['tK'][0]:.3f} | {b['tK'][1]:.3f} | {b['tK'][2]:.3f} | {b['L']:.3f} |")

md.append("\n## Renormalisation E_N(s) = log P_N(s) - Li(x^(1-s)) - log|zeta(s)|\n")
md.append("| N | " + ' | '.join(f"s={nstr(s,3)}" for s in svals) + " |")
md.append("|---|" + "---|" * len(svals))
for N in BIG:
    md.append(f"| {N} | " + ' | '.join(nstr(E, 4) for E in renorm[N]) + " |")
md.append(f"\n(prediction: 0 for 1/2<s<1, slowly; (1/2)log 2 = 0.3466 at s=1/2)\n")

md.append("\nDecomposition at s=1/2 (excess = prime powers p^k > x kept by the product; Z = explicit-formula zero sum)\n")
md.append("| N | E_N(1/2) | excess | Z | (psi(x)-x+log 2pi)/(sqrt x log x) |")
md.append("|---|---|---|---|---|")
for N, d in decomp.items():
    md.append(f"| {N} | {nstr(d[0], 5)} | {d[1]:.5f} | {nstr(d[2], 4)} | {d[3]:.5f} |")
md.append("\n## Inverse design: s_N with P_N(s_N) = C\n")
md.append("| N | C=2 | C=10 | C=100 |")
md.append("|---|---|---|---|")
for N, v in inv.items():
    md.append(f"| {N} | " + ' | '.join(('%.6f' % x) if x is not None else '-' for x in v) + " |")
md.append("| limit zeta^-1(C) | " + ' | '.join(nstr(z, 7) for z in zinv) + " |")

with open(OUTDIR + 'tables.md', 'w') as f:
    f.write('\n'.join(md) + '\n')
P(f"\nruntime {time.time() - T0:.1f} s")
with open(OUTDIR + 'output.txt', 'w') as f:
    f.write('\n'.join(out_lines) + '\n')
