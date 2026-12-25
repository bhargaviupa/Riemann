"""O7 complex reading: |P_N(sigma_N + i t)| along vertical lines, sigma_N from three series.
Run: python3 run.py   (writes results.md next to this file)"""
import os as _os
REPO = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
HERE_O7 = _os.path.dirname(_os.path.abspath(__file__))
import sys, time, io
import numpy as np
sys.path.insert(0, REPO + '/src')
import series_euler as se
from mpmath import mp, mpf, mpc, findroot, zeta, fabs, log as mlog, pi as mpi
from scipy import stats

T0 = time.time()
OUT = io.StringIO()
def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s); OUT.write(s + '\n')

NS = [1, 2, 3, 5, 10, 20, 50, 100, 500]
PR = np.array(se.first_primes(500), dtype=float)
LP = np.log(PR)
GAM_ALL = np.loadtxt(REPO + '/data/zeros_1000.txt')
GAM = GAM_ALL[:10]

# ---------------- series -> sigma_N ----------------
def sigA(N): return 0.5 * (1 - 3.0 ** (-N))                # 1/3 + 1/9 + ... (user's example)
def sigB(N): return 0.5 - 0.5 / np.sqrt(N)                  # slow: 1/2 - 1/(2 sqrt N)
def sigC(N): return 1.0 / (2 - 2.0 ** (1 - N))              # 1/X_N, X_N = 1 + 1/2 + ... + 1/2^(N-1)
SERIES = {'A: sum 3^-k': sigA, 'B: 1/2-1/(2sqrtN)': sigB, 'C: 1/X_N, X_N->2': sigC}

# ---------------- fast log|P_N| ----------------
def logabsP(sig, t, N, chunk=4000):
    """log|P_N(sig+it)| = -1/2 sum_p log(1 - 2 r cos(t log p) + r^2), r = p^-sig (closed form)."""
    t = np.atleast_1d(np.asarray(t, float)); r = PR[:N] ** (-sig); lp = LP[:N]
    out = np.empty(len(t))
    with np.errstate(divide='ignore'):
        for i in range(0, len(t), chunk):
            c = np.cos(np.outer(t[i:i + chunk], lp))
            out[i:i + chunk] = -0.5 * np.log(np.maximum(1 - 2 * r * c + r * r, 0.0)).sum(axis=1)
    return out

def scan(sig, N, T=60.0, h=None):
    h = h or 0.005 / max(np.log(PR[N - 1]), 1.0)
    t = np.arange(h, T + h / 2, h)
    v = logabsP(sig, t, N)
    i = np.nonzero((v[1:-1] < v[:-2]) & (v[1:-1] <= v[2:]))[0] + 1
    a, b, c = v[i - 1], v[i], v[i + 1]
    den = a - 2 * b + c
    off = np.where(den > 0, 0.5 * (a - c) / np.where(den > 0, den, 1), 0.0)
    tm = t[i] + np.clip(off, -1, 1) * h
    vm = logabsP(sig, tm, N)
    return t, v, tm, vm

def lb(sig, N): return float(np.prod(1 / (1 + PR[:N] ** (-sig))))

# ======================= TASK 1 =======================
say('# O7 complex reading: |P_N(sigma_N + it)|, t in (0,60]\n')
say('Closed-form factors 1/(1-p^-s). sigma_N = N-th partial sum (A, B) or 1/X_N (C).')
say('lower bound LB = prod 1/(1+p^-sigma) (se.lower_bound); by Kronecker (log p independent) inf over ALL real t of |P_N| equals LB, attained only for N=1.\n')
say('## Task 1: global minimum over t in (0,60]\n')
say('| series | N | sigma_N | #loc.min | min abs P | at t | LB | min/LB | mpmath check |')
say('|---|---|---|---|---|---|---|---|---|')
T1 = {}
for name, f in SERIES.items():
    for N in NS:
        sg = f(N)
        t, v, tm, vm = scan(sg, N)
        j = np.argmin(vm); gmin, targ = np.exp(vm[j]), tm[j]
        L = float(se.lower_bound(mpf(sg), N))
        chk = float(fabs(se.partial_product(mpc(sg, targ), N)))
        T1[(name, N)] = (sg, tm, vm)
        say(f'| {name[0]} | {N} | {sg:.6f} | {len(tm)} | {gmin:.4g} | {targ:.3f} | {L:.4g} | {gmin / L:.3g} | {chk:.4g} |')
        assert np.all(np.exp(v[np.isfinite(v)]) >= L * (1 - 1e-12)), 'lower bound violated?!'
say('\nAll scanned values satisfy |P_N| >= LB (asserted). Note B at N=1 has sigma_1=0: closed form has poles at t=2 pi m/log 2 (9.06, 18.13, ...) and the geometric series diverges there.\n')

say('### Local minima (t, abs P) for small N; deepest 8 for larger N\n')
for name in SERIES:
    for N in NS:
        sg, tm, vm = T1[(name, N)]
        if N <= 3:
            lst = ', '.join(f'{a:.2f}:{np.exp(b):.3f}' for a, b in zip(tm, vm))
            say(f'- {name[0]} N={N}: {lst}')
        elif N in (10, 100, 500):
            o = np.argsort(vm)[:8]
            lst = ', '.join(f'{tm[k]:.2f}:{np.exp(vm[k]):.3f}' for k in sorted(o))
            say(f'- {name[0]} N={N} ({len(tm)} minima), deepest 8: {lst}')
say('')

# ======================= TASK 2 =======================
def align(sig, N, gam=GAM, T=60.0, lo=10.0, hi=55.0):
    t, v, tm, vm = scan(sig, N, T=T)
    d_idx = np.abs(gam[:, None] - tm[None, :]).argmin(axis=1)
    d = np.abs(gam - tm[d_idx])
    sel = (t >= lo) & (t <= hi)
    tg, vg = t[sel], v[sel]
    # random-t baseline: distance of a uniform t in [lo,hi] to nearest local min
    pos = np.searchsorted(tm, tg)
    dl = np.abs(tg - tm[np.clip(pos - 1, 0, len(tm) - 1)]); dr = np.abs(tm[np.clip(pos, 0, len(tm) - 1)] - tg)
    dg = np.sort(np.minimum(dl, dr))
    q = np.searchsorted(dg, d, side='right') / len(dg)                  # distance percentile
    vz = logabsP(sig, gam, N)
    vs = np.sort(vg); r = np.searchsorted(vs, vz) / len(vs)             # depth percentile of |P(sig+i gamma)|
    dens = np.sum((tm >= lo) & (tm <= hi)) / (hi - lo)
    return dict(d=d, q=q, r=r, vmin=np.exp(vm[d_idx]), vz=np.exp(vz), dens=dens, meand=dg.mean())

say('## Task 2: alignment of local minima with gamma_1..gamma_10\n')
say('d = |gamma_n - nearest local min|. q = fraction of uniform random t in [10,55] at least as close to a local min (null: q~U(0,1), mean of 10 = 0.50 +- 0.09).')
say('r = percentile of |P_N(sigma+i gamma_n)| among all |P_N(sigma+it)|, t in [10,55] (null 0.50 +- 0.09; small r = P_N is unusually small at the zero ordinate).\n')
say('| line | N | sigma | minima/unit t | median d | mean random-t d | mean q | mean r | #(d<0.1) | median abs P at nearest min |')
say('|---|---|---|---|---|---|---|---|---|---|')
A2 = {}
for N in NS:
    for lab, sg in [('A', sigA(N)), ('B', sigB(N)), ('C', sigC(N)), ('1/2', 0.5), ('0.6', 0.6), ('0.75', 0.75)]:
        a = align(sg, N); A2[(lab, N)] = a
        say(f'| {lab} | {N} | {sg:.4f} | {a["dens"]:.2f} | {np.median(a["d"]):.3f} | {a["meand"]:.3f} | {a["q"].mean():.2f} | {a["r"].mean():.2f} | {np.sum(a["d"] < 0.1)} | {np.median(a["vmin"]):.3f} |')
say('')
say('### Per-zero distances d_n (and abs P at that minimum), selected N and sigma\n')
say('| N | sigma | ' + ' | '.join(f'g{n + 1}={GAM[n]:.2f}' for n in range(10)) + ' |')
say('|---|---|' + '---|' * 10)
for N in (10, 100, 500):
    for lab in ('1/2', 'B', '0.6', '0.75'):
        a = A2[(lab, N)]; sg = {'1/2': .5, '0.6': .6, '0.75': .75, 'B': sigB(N)}[lab]
        say(f'| {N} | {lab} ({sg:.3f}) | ' + ' | '.join(f'{a["d"][n]:.3f} ({a["vmin"][n]:.2f})' for n in range(10)) + ' |')
say('')
say('### abs P_N(1/2 + i gamma_n) as N grows\n')
say('| N | p_N | ' + ' | '.join(f'g{n + 1}' for n in range(10)) + ' | typical (median over t in [10,55]) |')
say('|---|---|' + '---|' * 11)
for N in NS:
    t, v, _, _ = scan(0.5, N)
    med = np.exp(np.median(v[(t >= 10) & (t <= 55)]))
    say(f'| {N} | {int(PR[N - 1])} | ' + ' | '.join(f'{x:.3f}' for x in np.exp(logabsP(0.5, GAM, N))) + f' | {med:.3f} |')
say('')

# ---- why |P_N(1/2+i gamma)| does not simply tend to 0: the pole term of zeta at s=1 ----
from scipy.special import exp1
def sieve(n):
    b = np.ones(n + 1, bool); b[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if b[i]: b[i * i::i] = False
    return np.nonzero(b)[0].astype(float)
BIGP = sieve(2_800_000); BIGL = np.log(BIGP)
def la_big(sig, t, N):
    r = BIGP[:N] ** (-sig); return -0.5 * np.log(1 - 2 * r * np.cos(t * BIGL[:N]) + r * r).sum()
say('### Large N at fixed t: raw P_N vs pole-corrected P_N (heuristic log P_x(s) ~ log zeta(s) - E1((s-1) log x) + zero terms)\n')
say('| N | p_N | log abs P_N(1/2+i g1) | pole term -Re E1((s-1)log p_N) | difference | -log log p_N | log abs P_N(1/2+17i) + Re E1 | log abs zeta(1/2+17i) |')
say('|---|---|---|---|---|---|---|---|')
lz17 = float(mlog(fabs(zeta(mpc(0.5, 17)))))
for N in (10, 100, 500, 1000, 10000, 20000, 50000, 100000, 200000):
    x = BIGP[N - 1]; s1 = 0.5 + 1j * GAM[0]; s2 = 0.5 + 17j
    pole = -exp1((s1 - 1) * np.log(x)).real
    a = la_big(0.5, GAM[0], N); b = la_big(0.5, 17.0, N) + exp1((s2 - 1) * np.log(x)).real
    say(f'| {N} | {int(x)} | {a:.3f} | {pole:+.3f} | {a - pole:.3f} | {-np.log(np.log(x)):.3f} | {b:.3f} | {lz17:.3f} |')
say('Amplitude of the pole term ~ sqrt(p_N)/(|s-1| log p_N): about 0.5 at t=14, N=500, but about 10 at t=0.5 (this is what makes the deepest minima for N>=50 sit at t<4, spaced 2 pi/log p_N), and it grows without bound, so raw |P_N(1/2+i gamma)| has no limit.\n')

# ---- zeta minima on sigma = 0.6, 0.75 (does P_N track zeta rather than the zeros?) ----
say('### Compare with minima of |zeta(sigma+it)| itself\n')
mp.dps = 15
zmin = {}
for sg in (0.6, 0.75):
    tt = np.arange(10.0, 55.0, 0.01)
    zz = np.array([float(fabs(zeta(mpc(sg, x)))) for x in tt])
    i = np.nonzero((zz[1:-1] < zz[:-2]) & (zz[1:-1] <= zz[2:]))[0] + 1
    zmin[sg] = tt[i]
say('| sigma | N | mean abs(gamma_n - nearest zeta-min) | mean abs(zeta-min - nearest P_N-min) | mean abs(gamma_n - nearest P_N-min) |')
say('|---|---|---|---|---|')
for sg in (0.6, 0.75):
    zm = zmin[sg]; g = GAM[1:]   # gamma_2..gamma_10 lie in [10,55]; gamma_1 too
    g = GAM
    dz = np.abs(g[:, None] - zm[None, :]).min(axis=1)
    for N in (10, 100, 500):
        _, _, tm, _ = scan(sg, N)
        near_z = zm[np.abs(g[:, None] - zm[None, :]).argmin(axis=1)]
        dzp = np.abs(near_z[:, None] - tm[None, :]).min(axis=1)
        dgp = np.abs(g[:, None] - tm[None, :]).min(axis=1)
        say(f'| {sg} | {N} | {dz.mean():.3f} | {dzp.mean():.3f} | {dgp.mean():.3f} |')
say('')

# ---- bigger sample: all 1000 zeros (t up to 1419) ----
say('### Larger sample: zeros gamma_1..gamma_1000 (t <= 1419.4), same statistics\n')
say('dlog = mean log abs P at zeros minus mean at uniform random t, in units of the random-t sd. frac<med = share of zeros with abs P below the random-t median (null 0.5). q, r as above but over [14,1419]. KS p = two-sample KS test, zeros vs random t (values).')
say('| N | sigma | dlog (sd units) | frac<med | mean q | mean r | KS p (values) |')
say('|---|---|---|---|---|---|---|')
for N in (10, 100, 500):
    for lab, sg in [('1/2', 0.5), ('B', sigB(N)), ('0.6', 0.6), ('0.75', 0.75)]:
        a = align(sg, N, gam=GAM_ALL, T=1425.0, lo=14.0, hi=1419.0)
        t, v, _, _ = scan(sg, N, T=1425.0)
        vr = v[(t >= 14) & (t <= 1419)]
        vz = logabsP(sg, GAM_ALL, N)
        dlog = (vz.mean() - vr.mean()) / vr.std()
        fr = np.mean(vz < np.median(vr))
        ks = stats.ks_2samp(vz, vr[::50]).pvalue
        say(f'| {N} | {lab} ({sg:.3f}) | {dlog:+.2f} | {fr:.2f} | {a["q"].mean():.3f} | {a["r"].mean():.3f} | {ks:.1e} |')
say('')
say(f'(elapsed {time.time() - T0:.0f}s)\n')

# ======================= TASK 3 =======================
say('## Task 3: truncated factors 1 + p^-s + ... + p^-Ks\n')
say('1+x+...+x^K = (1-x^{K+1})/(1-x), x = p^-s. Zeros: x^{K+1}=1, x!=1 => |x| = p^-sigma = 1 => sigma = 0, and')
say('s = 2 pi i n / ((K+1) log p), n in Z, (K+1) not dividing n. Distinct primes never share a zero (p^n' + "'" + ' = q^n impossible), so all zeros of the')
say('truncated P_N are simple and lie on Re s = 0. For sigma != 0: |1+...+x^K| >= |1-r^{K+1}|/(1+r) > 0 with r = p^-sigma, a proved positive lower bound.\n')
mp.dps = 30
ps3 = se.first_primes(3)
for K in (1, 2, 3):
    f = lambda s: se.partial_product(s, 3, K, ps3)
    roots = []
    for x0 in (-0.6, 0.3, 0.5, 0.9):
        for y0 in np.arange(0.5, 20, 1.3):
            try:
                z = findroot(f, mpc(x0, y0), tol=1e-25, maxsteps=60)
            except Exception:
                continue
            if abs(f(z)) < 1e-20 and 0 < z.imag < 20 and all(abs(z - w) > 1e-8 for w in roots):
                roots.append(z)
    pred = sorted(2 * np.pi * n / ((K + 1) * np.log(p)) for p in ps3 for n in range(1, 200) if n % (K + 1) and 2 * np.pi * n / ((K + 1) * np.log(p)) < 20)
    got = sorted(float(z.imag) for z in roots)
    maxre = max(abs(float(z.real)) for z in roots)
    match = max(min(abs(g - p_) for p_ in pred) for g in got)
    say(f'- K={K}, N=3 (p=2,3,5): findroot (from a coarse grid of starts) found {len(got)} of the {len(pred)} predicted zeros with 0<Im<20, all of them predicted ones; max abs(Re) = {maxre:.1e}; max distance to predicted ordinate = {match:.1e}')
    say(f'  ordinates: ' + ', '.join(f'{g:.4f}' for g in got))
def winding(K, N, re0, re1, im0, im1, h=2e-5):
    """Number of zeros of the truncated P_N inside the rectangle (argument principle, per-factor unwrapping)."""
    edges = [(re0 + 1j * im0, re1 + 1j * im0), (re1 + 1j * im0, re1 + 1j * im1), (re1 + 1j * im1, re0 + 1j * im1), (re0 + 1j * im1, re0 + 1j * im0)]
    path = np.concatenate([a + (b - a) * np.linspace(0, 1, int(abs(b - a) / h) + 2) for a, b in edges])
    tot = 0.0
    for lp in LP[:N]:
        x = np.exp(-path * lp); f = sum(x ** j for j in range(K + 1))
        tot += np.sum(np.diff(np.unwrap(np.angle(f))))
    return tot / (2 * np.pi)
say('- Argument-principle count, truncated P_10 (p=2..29), 0.3 < Im s < 60:')
for K in (1, 2, 3):
    pred = sum(1 for p in PR[:10] for n in range(1, 2000) if n % (K + 1) and 0.3 < 2 * np.pi * n / ((K + 1) * np.log(p)) < 60)
    w0 = winding(K, 10, -0.5, -0.02, 0.3, 60); w1 = winding(K, 10, -0.02, 0.02, 0.3, 60); w2 = winding(K, 10, 0.02, 2.0, 0.3, 60)
    say(f'  K={K}: zeros in Re in [-0.5,-0.02]: {w0:.3f};  Re in [-0.02,0.02]: {w1:.3f} (predicted {pred});  Re in [0.02, 2] (contains 1/2 and every sigma_N used): {w2:.3f}')
say('- Consequence: no zero of a truncated P_N lies on Re s = sigma_N > 0, nor on Re s = 1/2. Only exception in our series list: B at N=1 has sigma_1 = 0,')
say('  so the truncated P_1 = 1+2^-s+...+2^-Ks has zeros ON its line, at t = 2 pi n/((K+1) log 2) (K=1: t = 4.532, 13.597, 22.662, ...).\n')
mp.dps = 30
for K in (1, 2, 3):
    tt = [2 * mpi * n / ((K + 1) * mlog(2)) for n in range(1, 4) if n % (K + 1)]
    say(f'  check B, N=1, K={K}: |P_1(0+it)| at predicted t = ' + ', '.join(mp.nstr(fabs(se.partial_product(mpc(0, x), 1, K)), 3) for x in tt))
say('')

# ======================= TASK 4 =======================
say('## Task 4: closed form never vanishes\n')
say('Each factor 1/(1-p^-s) is the reciprocal of a finite number, hence nonzero (or a pole where p^-s=1, Re s=0). A finite product of nonzero numbers is nonzero.')
say('Quantitatively |1-x| <= 1+|x| gives |P_N(s)| >= prod 1/(1+p^-sigma) > 0 for every s off the poles. The bound is the exact infimum over t in R (Kronecker), not attained for N>=2')
say('(it needs p^-it = -1 for all p simultaneously, i.e. log 3/log 2 rational). Illustration, sigma=1/2, scanning t in (0, 1e5]:')
for N in (2, 3):
    best = np.inf; bt = 0
    for a in range(0, 100000, 5000):
        t = np.arange(a + 0.002, a + 5000, 0.002); v = logabsP(0.5, t, N)
        k = np.argmin(v)
        if v[k] < best: best, bt = v[k], t[k]
    say(f'- N={N}: min |P_N(1/2+it)| over (0,1e5] = {np.exp(best):.6f} at t={bt:.2f}; LB = {lb(0.5, N):.6f}')
say('')
say(f'Total runtime {time.time() - T0:.0f}s')
open(HERE_O7 + '/results.md', 'w').write(OUT.getvalue())
