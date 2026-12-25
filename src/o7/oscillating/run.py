"""O7 sub-experiment: non-monotone series, series through s<=0, and an adversarial search
over REAL exponents for partial Euler products P_N(s) = prod_{k<=N} (1 + p_k^-s + p_k^-2s + ...).

Writes tables to results_tables.md (same directory). Runtime: well under a minute.
"""
import os as _os
REPO = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
HERE_O7 = _os.path.dirname(_os.path.abspath(__file__))
import sys, os, math
sys.path.insert(0, REPO + '/src')
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from mpmath import mp, mpf, mpc, power, log, fabs, inf, nstr, sign, zeta, exp, pi
import series_euler as se

mp.dps = 30
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results_tables.md')
lines = []


def emit(s=""):
    print(s)
    lines.append(s)


NMAX = 30
PR = se.first_primes(2000)


def logabs_and_sign(s, N, K=None):
    """log|P_N(s)| and sign(P_N(s)) for REAL s (mp precision); pole -> (inf, 0)."""
    L, sg = mpf(0), 1
    for p in PR[:N]:
        f = se.factor(p, s, K)
        if f == inf:
            return inf, 0
        L += log(fabs(f))
        sg *= 1 if f > 0 else -1
    return L, sg


def fmt(L, sg):
    if L == inf:
        return "POLE (inf)"
    v = exp(L) * sg
    return nstr(v, 8)


# ---------------------------------------------------------------- series family
def geom_alt(a, r, n):          # a + a r + a r^2 + ...  (r<0 alternating)
    return [mpf(a) * mpf(r) ** k for k in range(n)]


def from_partials(sN):          # terms whose partial sums are the given s_N
    return [sN[0]] + [sN[k] - sN[k - 1] for k in range(1, len(sN))]


n = NMAX
series = {}
# 1. oscillating around 1/2
series['A: 2/3-2/9+2/27-... (=1/2)'] = se.partial_sums(geom_alt(mpf(2) / 3, mpf(-1) / 3, n))
series['B: (3/2)*sum (-1)^(k+1)/2^k (=1/2)'] = se.partial_sums([mpf(3) / 2 * (-1) ** (k + 1) / mpf(2) ** k for k in range(1, n + 1)])
series['C: (2/pi)*Leibniz 1-1/3+1/5-...'] = se.partial_sums([2 / pi * (-1) ** k / mpf(2 * k + 1) for k in range(n)])
series['D: alt. harmonic/(2 ln 2)'] = se.partial_sums([(-1) ** (k + 1) / mpf(k) / (2 * log(2)) for k in range(1, n + 1)])
series['E: big swings 0.95*(-0.9)^k (=1/2)'] = se.partial_sums(geom_alt(mpf('0.95'), mpf('-0.9'), n))
# 2. partial sums through 0 / below 0
series['F: -1, +1, 1/4, 1/8, ... (s_2 = 0 exactly)'] = se.partial_sums([mpf(-1), mpf(1)] + [mpf(1) / 2 ** k for k in range(2, n)])
series['G: s_N = 1/2 + 2(-0.8)^N (crosses 0 repeatedly)'] = [mpf(1) / 2 + 2 * mpf('-0.8') ** N for N in range(1, n + 1)]
series['H: -3 + 3.5(1/2+1/4+...) (=1/2)'] = se.partial_sums([mpf(-3)] + [mpf('3.5') / 2 ** k for k in range(1, n)])
# 1/X_N variants (X_N -> 2)
X1 = se.partial_sums(geom_alt(3, mpf(-1) / 2, n))                       # 3 - 3/2 + 3/4 - ... = 2
series['I: 1/X_N, X = 3-3/2+3/4-... (=2)'] = [1 / x for x in X1]
X2 = [2 + 3 * mpf('-0.8') ** N for N in range(1, n + 1)]                # X_N -> 2, X_1 < 0
series['J: 1/X_N, X_N = 2+3(-0.8)^N (X_1<0)'] = [1 / x for x in X2]

# sanity: all tend to 1/2
emit("# O7 / oscillating & adversarial (real exponent) -- raw tables\n")
emit("## Series tried (s_30 shown; all -> 1/2)\n")
emit("| series | s_1 | s_2 | s_3 | s_30 | #N<=30 with s_N<=0 |")
emit("|---|---|---|---|---|---|")
for name, sN in series.items():
    emit(f"| {name} | {nstr(sN[0],5)} | {nstr(sN[1],5)} | {nstr(sN[2],5)} | {nstr(sN[-1],8)} | {sum(1 for s in sN if s <= 0)} |")


# ---------------------------------------------------------------- evaluate along each series
def classify(sN, N):
    """Cause of a sign change of the closed-form value between step N-1 and step N (N>=2).
    Facts: sign P_M(s) = +1 for s>0, (-1)^M for s<0, pole (order M) at s=0; never 0.
    Path used: (i) keep N-1 factors and move s from s_{N-1} to s_N; the sign can only flip
    by crossing the pole of order N-1 at s=0 (flip iff N-1 odd); (ii) multiply in the new
    factor 1/(1-p_N^-s_N), negative iff s_N<0 (divergent geometric series)."""
    a, b = sN[N - 2], sN[N - 1]
    causes = []
    if b == 0:
        return f"s_N = 0 exactly: pole of order {N} (value infinite)"
    if a == 0:
        causes.append(f"leaving the pole at s=0")
    elif (a < 0) != (b < 0):
        causes.append(f"s crosses 0 = pole of order {N-1}" + (" (odd: flips)" if (N - 1) % 2 else " (even: no flip)"))
    if b < 0:
        causes.append("new factor <0 because s_N<0 (flips)")
    return "; ".join(causes)


summary = []
for name, sN in series.items():
    rows = []
    for N in range(1, NMAX + 1):
        s = sN[N - 1]
        Lc, gc = logabs_and_sign(s, N, None)
        L1, g1 = logabs_and_sign(s, N, 1)
        L3, g3 = logabs_and_sign(s, N, 3)
        rows.append((N, s, Lc, gc, L1, g1, L3, g3))
    # sign changes (closed form), with cause
    ch = []
    for i in range(1, len(rows)):
        g0, g1_ = rows[i - 1][3], rows[i][3]
        if g0 != g1_ and g1_ != 0:
            ch.append((rows[i][0], classify(sN, rows[i][0])))
        elif g1_ == 0:
            ch.append((rows[i][0], classify(sN, rows[i][0])))
    tr_neg = sum(1 for r in rows if r[5] <= 0 or r[7] <= 0)
    finite = [abs(float(exp(r[2]))) for r in rows if r[2] != inf]
    summary.append((name, min(finite) if finite else None,
                    min(float(exp(r[6])) for r in rows), len(ch), ch,
                    sum(1 for r in rows if r[2] == inf), tr_neg))
    rows_by = rows
    series[name] = (sN, rows)

REPS = ['A: 2/3-2/9+2/27-... (=1/2)', 'G: s_N = 1/2 + 2(-0.8)^N (crosses 0 repeatedly)',
        'F: -1, +1, 1/4, 1/8, ... (s_2 = 0 exactly)']
for name in REPS:
    sN, rows = series[name]
    emit(f"\n## {name}: N = 1..15\n")
    emit("| N | p_N | s_N | closed 1/(1-p^-s) | truncated K=1 | truncated K=3 | harness lower bound |")
    emit("|---|---|---|---|---|---|---|")
    for (N, s, Lc, gc, L1, g1, L3, g3) in rows[:15]:
        lb = se.lower_bound(s, N, PR) if s != 0 else mpf(0)
        emit(f"| {N} | {PR[N-1]} | {nstr(s,10)} | {fmt(Lc,gc)} | {fmt(L1,g1)} | {fmt(L3,g3)} | {nstr(lb,5)} |")

emit("\n## Summary over N = 1..30 for every series\n")
emit("| series | min abs P closed (finite) | min P trunc K=3 | #poles | #trunc values <= 0 | #sign changes (closed) |")
emit("|---|---|---|---|---|---|")
for (name, mc, mt, nch, ch, npole, trneg) in summary:
    emit(f"| {name} | {mc:.6g} | {mt:.6g} | {npole} | {trneg} | {nch} |")
emit("\n### Sign changes of the closed-form value P_N(s_N), with cause\n")
for (name, mc, mt, nch, ch, npole, trneg) in summary:
    if ch:
        emit(f"- {name}: " + ", ".join(f"N={N}: {c}" for N, c in ch))


# ---------------------------------------------------------------- adversarial search
def logP_np(s, N, K=None):
    """float log|P_N(s)| (numpy), real s; +inf at s == 0 for the closed form."""
    p = np.array(PR[:N], dtype=float)
    lx = -s * np.log(p)                      # log x, x = p^-s > 0
    if K is None:
        if s == 0:
            return np.inf
        # log|1/(1-x)| = -log|1-x|; stable: for x<1 use log1p(-x); for x>1 log(x-1)
        x_lt = lx < 0
        with np.errstate(divide='ignore', invalid='ignore'):
          val = np.where(x_lt, -np.log1p(-np.exp(np.minimum(lx, 0))),
                         -(lx + np.log1p(-np.exp(-np.maximum(lx, 0)))))
        return float(val.sum())
    # log(1+x+...+x^K), x>0  computed stably by log-sum-exp
    j = np.arange(K + 1)[:, None]
    a = j * lx[None, :]
    m = a.max(axis=0)
    return float((m + np.log(np.exp(a - m).sum(axis=0))).sum())


emit("\n## Adversarial search: inf over real s of |P_N(s)|\n")
emit("scipy minimize_scalar(method='bounded', xatol 1e-10) on objectives evaluated in mpmath (50 digits): "
     "closed form on s<0: log|P_N(s)| over [-60,-1e-9]; closed form on s>0 and truncated K on all of R: "
     "log(P_N(s)-1) over [1e-9,60] resp. [-60,60] (P_N>1 there, so this is the same minimisation without "
     "floating-point saturation). The optimiser always stops at the edge of the box: the infimum is not attained.\n")
emit("| N | closed s<0: log10 abs P at argmin | closed s>0: P-1 (argmin) | K=1: P-1 (argmin) | K=2: P-1 | K=3: P-1 | K=5: P-1 (argmin) | P_N(1/2) closed | P_N(1/2) K=3 |")
emit("|---|---|---|---|---|---|---|---|---|")
mp.dps = 50


def mp_logabs(s, N, K=None):
    return logabs_and_sign(mpf(s), N, K)[0]


def mp_logPm1(s, N, K=None):
    L = logabs_and_sign(mpf(s), N, K)[0]
    return log(exp(L) - 1) if L != inf else inf


boundary_hits = 0
for N in range(1, 21):
    rneg = minimize_scalar(lambda s: float(mp_logabs(s, N)), bounds=(-60, -1e-9), method='bounded', options={'xatol': 1e-10})
    rpos = minimize_scalar(lambda s: float(mp_logPm1(s, N)), bounds=(1e-9, 60), method='bounded', options={'xatol': 1e-10})
    rk = {}
    for K in (1, 2, 3, 5):
        rk[K] = minimize_scalar(lambda s: float(mp_logPm1(s, N, K)), bounds=(-60, 60), method='bounded', options={'xatol': 1e-10})
    boundary_hits += int(abs(rneg.x + 60) < 1e-4) + int(abs(rpos.x - 60) < 1e-4) + sum(int(abs(r.x - 60) < 1e-4) for r in rk.values())
    e = lambda r: nstr(exp(mpf(r.fun)), 4)
    emit(f"| {N} | {nstr(mpf(rneg.fun) / log(10), 6)} ({rneg.x:.4f}) | {e(rpos)} ({rpos.x:.4f}) | {e(rk[1])} ({rk[1].x:.4f}) | "
         f"{e(rk[2])} | {e(rk[3])} | {e(rk[5])} ({rk[5].x:.4f}) | {nstr(exp(mp_logabs(0.5, N)), 6)} | {nstr(exp(mp_logabs(0.5, N, 3)), 6)} |")
emit(f"\nOptimiser runs ending at the box edge (s=-60 or s=+60): {boundary_hits} of {20*6}.")
# bigger box: still the edge
r = minimize_scalar(lambda s: float(mp_logabs(s, 20)), bounds=(-600, -1e-9), method='bounded', options={'xatol': 1e-8})
emit(f"N=20 closed form, box [-600,0): argmin = {r.x:.4f}, log10|P_20| = {nstr(mpf(r.fun)/log(10), 6)} (edge again; |P_N(s)| -> 0 only as s -> -inf).")
mp.dps = 30
grid = np.linspace(-60, 60, 24001)

# monotonicity check: d/ds log|P_N(s)| has a fixed sign on each side (dense grid, all N<=20, all readings)
mono_ok = True
for N in range(1, 21):
    for K in (None, 1, 2, 3, 5):
        g = np.array([logP_np(s, N, K) for s in grid if s != 0])
        sg = grid[grid != 0]
        d = np.diff(g)
        if K is None:
            # s<0: |P| decreases as s -> -inf  (so logP increasing in s on s<0); s>0: decreasing
            okneg = np.all(d[sg[1:] < 0] > -1e-12)
            okpos = np.all(d[(sg[:-1] > 0)] < 1e-12)
            mono_ok &= bool(okneg and okpos)
        else:
            mono_ok &= bool(np.all(d < 1e-12))
emit(f"\nMonotonicity check on the grid (closed: log|P_N| increasing on s<0, decreasing on s>0; "
     f"truncated: decreasing on all of R), N=1..20, K in {{none,1,2,3,5}}: {'PASSED' if mono_ok else 'FAILED'}")

# forced near 1/2: min over s in [1/2-d, 1/2+d] is at the right endpoint
emit("\n## Forced near 1/2: min over s in [1/2-d, 1/2+d] of P_N(s) (= P_N(1/2+d), closed form)\n")
emit("| N | d=0.25 | d=0.1 | d=0.01 | d=0 (s=1/2) |")
emit("|---|---|---|---|---|")
for N in (1, 2, 3, 5, 10, 15, 20):
    vals = []
    for d in (0.25, 0.1, 0.01, 0.0):
        if d > 0:
            r = minimize_scalar(lambda s: logP_np(s, N), bounds=(0.5 - d, 0.5 + d), method='bounded', options={'xatol': 1e-12})
            vals.append(f"{math.exp(r.fun):.6g} @ {r.x:.4f}")
        else:
            vals.append(f"{math.exp(logP_np(0.5, N)):.6g}")
    emit(f"| {N} | " + " | ".join(vals) + " |")

# growth along ANY sequence s_N -> 1/2 : lower bound log P_N(s_N) >= log2 * sum_{k<=N} p_k^{-s_N}
emit("\n## Growth along sequences s_N -> 1/2 (large N, closed form and K=1)\n")
emit("Proven bound for s in [0,1]: log P_N(s) >= log(2) * sum_{k<=N} p_k^-s >= log(2) * N p_N^-s  (both readings, K>=1).\n")
emit("| N | p_N | s_N=1/2+1/log(N+2) : log P closed | log P K=1 | bound | s_N=1/2+(-1)^N/sqrt(N): log P closed | bound |")
emit("|---|---|---|---|---|---|---|")
for N in (10, 100, 1000, 2000):
    s1 = 0.5 + 1 / math.log(N + 2)
    s2 = 0.5 + (-1) ** N / math.sqrt(N)
    p = np.array(PR[:N], float)
    b1 = math.log(2) * float((p ** -s1).sum())
    b2 = math.log(2) * float((p ** -s2).sum())
    emit(f"| {N} | {PR[N-1]} | {logP_np(s1,N):.4f} | {logP_np(s1,N,1):.4f} | {b1:.4f} | {logP_np(s2,N):.4f} | {b2:.4f} |")

# ---------------------------------------------------------------- complex check of the proofs
emit("\n## Complex-s check of the proofs\n")
# truncated zeros: s = 2 pi i (m + j/(K+1)) / log p, Re s = 0
for (p, K, j, m) in [(2, 1, 1, 0), (3, 3, 2, 1), (5, 5, 1, -2)]:
    s = mpc(0, 2 * pi * (m + mpf(j) / (K + 1)) / log(p))
    v = se.factor(p, s, K)
    emit(f"- truncated factor p={p}, K={K} at s={nstr(s,10)} (Re s = 0): |value| = {nstr(fabs(v),3)}")
# min of |P_N| on Re s = 1/2 vs proved lower bound prod 1/(1+p^-1/2)
for N in (1, 3, 6):
    gmin, targ, _ = se.scan_t(0.5, N, T=60, step=0.01)
    lb = se.lower_bound(mpf(1) / 2, N, PR)
    emit(f"- closed P_{N} on Re s=1/2, t in (0,60]: min |P| = {nstr(gmin,6)} at t={targ}; proved bound prod 1/(1+p^-1/2) = {nstr(lb,6)}")
for N, K in ((3, 3),):
    gmin, targ, _ = se.scan_t(0.5, N, T=60, step=0.01, K=K)
    lbK = mpf(1)
    for p in PR[:N]:
        x = power(p, -mpf(1) / 2)
        lbK *= (1 - x ** (K + 1)) / (1 + x)
    emit(f"- truncated K={K} P_{N} on Re s=1/2: min |P| = {nstr(gmin,6)} at t={targ}; proved bound prod (1-p^-(K+1)/2)/(1+p^-1/2) = {nstr(lbK,6)}")

emit("\nReal s is where |P_N| is LARGEST on its vertical line: |1/(1-x)| <= 1/(1-|x|) and |1+x+..+x^K| <= 1+|x|+..+|x|^K, "
     "equality iff x = p^-s > 0. Numerical check, max over t in (0,60] (step 0.01) of |P_N(sigma+it)| vs P_N(sigma):")
for (sig, N, K) in ((0.5, 3, None), (0.5, 6, None), (0.5, 3, 3), (0.8, 5, 1)):
    ps_ = PR[:N]
    mx = max(fabs(se.partial_product(mpc(sig, 0.01 * k), N, K, ps_)) for k in range(1, 6001))
    emit(f"- sigma={sig}, N={N}, K={K}: max_t |P_N| = {nstr(mx, 8)}  <=  P_N(sigma) = {nstr(se.partial_product(mpf(sig), N, K, ps_), 8)}")

# ---------------------------------------------------------------- side remark: real zeros of symmetrised Z_N
emit("\n## Side remark: real zeros of the symmetrised Z_N(s) = P_N(s) + chi(s) P_N(s) (harness `symmetrised`)\n")
emit("For real s, Z_N(s) = P_N(s) (1 + chi(s)), so its real zeros are exactly the real solutions of chi(s) = -1, "
     "the same for every N (and none in (0,1), where chi > 0).")
from mpmath import findroot
roots = []
for n_ in range(1, 31):
    a, b = n_, n_ + 1
    pts = ([mpf(a) + mpf(10) ** (-k) for k in range(12, 0, -1)] + [mpf(a) + mpf(j) / 200 for j in range(21, 180)]
           + [mpf(b) - mpf(10) ** (-k) for k in range(1, 13)])
    vals = [se.chi(x).real + 1 for x in pts]
    for i in range(len(pts) - 1):
        if vals[i] * vals[i + 1] < 0:
            roots.append(findroot(lambda s: se.chi(s) + 1, (pts[i], pts[i + 1]), solver='anderson'))
emit("Since chi(s) chi(1-s) = 1, solutions come in pairs s, 1-s. Solutions with s in (1, 31]: "
     + ", ".join(nstr(r, 10) for r in roots) + "; mirrored: " + ", ".join(nstr(1 - r, 10) for r in roots[:4]) + ", ...")
emit("None in [-16.4, 17.4]; for large s there are two per interval (4m+1, 4m+3), hugging the poles of chi at odd integers.")
r = roots[0]
emit(f"Check (relative size Z_N/P_N = 1+chi): Z_5/P_5 at {nstr(r,10)} = {nstr(se.symmetrised(r, 5)/se.partial_product(r, 5), 3)}, "
     f"Z_12/P_12 at {nstr(1-r,10)} = {nstr(se.symmetrised(1-r, 12)/se.partial_product(1-r, 12), 3)};  chi(1/2) = {nstr(se.chi(mpf(1)/2), 5)} so Z_N(1/2) = 2 P_N(1/2) > 0")

with open(OUT, 'w') as fh:
    fh.write("\n".join(lines) + "\n")
print("\nwrote", OUT)
