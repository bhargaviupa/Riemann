#!/usr/bin/env python3
"""Zero-tracking series for Gonek's smoothed finite Euler product model (arXiv:0704.3448).

zeta_X(s) = P_X(s) + chi(s) P_X(conj s),  X = p_N (N-th prime), Gonek's weights over n <= X^2,
and the pole-corrected version P*_X = P_X exp(-F2((s-1) log X)).  On the line
zeta_X(1/2+it) = 2|P_X| e^{-i theta} cos h_X(t), h_X = theta - f_X (- Im F2 for star), so the zeros
on the line are h = pi/2 mod pi; the branch of the k-th zero is h = (k-3/2) pi.

For each of the first 5 zeros we track t_N^(n) for N = 1..5000 and build the series
a_1 = 1/2 + i t_1, a_N = i (t_N - t_{N-1}).  Output: results.md, series.npz in this folder.
"""
import sys, os, math, time, pickle
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np
import mpmath as mp
from multiprocessing import Pool
from scipy.special import loggamma
from core import (small_primes, term_blocks, accumulate_moments, Model, find_zeros, theta,
                  F2, star_corr, LOGPI)

OUT = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(OUT, "cache")
os.makedirs(CACHE, exist_ok=True)
NA, NB = 1000, 5000                      # pass A: t in [0,40], N<=1000; pass B: t in [6,36], N<=5000
GAM = [float(mp.zetazero(n).imag) for n in range(1, 8)]
C0 = float(mp.findroot(lambda t: mp.diff(mp.siegeltheta, t), 6.29))   # theta'(C0) = 0
HI = [(GAM[i] + GAM[i + 1]) / 2 for i in range(5)]
LO = [C0] + HI[:4]
PR = small_primes(60000)[:NB]
T0 = time.time()


def log(*a):
    print("[%6.1fs]" % (time.time() - T0), *a, flush=True)


def build(name, Nmax, centers, radius, K, step, recur):
    pr = PR[:Nmax]
    cuts = np.unique(np.concatenate([pr, pr * pr]))
    ell = math.log(int(cuts[-1]))
    f = os.path.join(CACHE, name + ".npy")
    if os.path.exists(f):
        M = np.load(f)
    else:
        M = accumulate_moments(term_blocks(int(cuts[-1])), cuts, centers, K, ell, recur_step=recur)
        np.save(f, M)
    return Model(pr, M, {int(v): i for i, v in enumerate(cuts)}, centers, radius, K, ell, step)


MODELS = {}


def analyse(args):
    name, N, star = args
    z = find_zeros(MODELS[name], N, star)
    t, br, g, h, hp = z["t"], z["branch"], z["grid"], z["h"], z["hp"]
    step = g[1] - g[0]
    # distance of h to the nearest level pi/2 + k pi, at grid points not adjacent to a crossing
    dist = np.abs((h - math.pi / 2) - math.pi * np.round((h - math.pi / 2) / math.pi))
    adj = np.zeros(len(g), dtype=bool)
    si = z["single_idx"]
    for off in (-1, 0, 1, 2):
        adj[np.clip(si + off, 0, len(g) - 1)] = True
    win = []
    for n in range(5):
        m = (t >= LO[n]) & (t < HI[n])
        gm = (g >= LO[n]) & (g < HI[n])
        mm = (z["multi_t"] >= LO[n]) & (z["multi_t"] < HI[n])
        # numerical certificate that no pair of crossings hides between grid points
        dmin = float(dist[gm & ~adj].min())
        bound = float(np.abs(hp[gm]).max() * step)
        sm = si[m]
        nb = np.clip(np.concatenate([sm - 1, sm, sm + 1, sm + 2]), 0, len(g) - 1).reshape(4, -1)
        samesign = bool(np.all(np.abs(np.diff(np.sign(hp[nb]), axis=0)) == 0))
        win.append(dict(t=t[m], br=br[m], hpz=z["hpz"][m], minhp=float(hp[gm].min()),
                        nmulti=int(mm.sum()), cert=(dmin > bound) and samesign, margin=dmin / bound))
    out = dict(N=N, star=star, win=win, resid=float(z["resid"].max()) if len(t) else 0.0)
    if name == "A":
        below = t < C0
        mb = z["multi_t"] < C0
        out["below"] = int(below.sum() + np.abs(z["multi_dk"][mb]).sum())
        out["below_resolved"] = not bool(mb.any())
        out["below_t"] = t[below][:5]
        out["all_t"], out["all_br"] = t, br
    return out


def track(res, n):
    """res: list of analyse() outputs ordered by N. Returns t, h'(t) arrays and list of issues."""
    ts = np.full(len(res), np.nan)
    hps = np.full(len(res), np.nan)
    issues, extra, nocert = [], [], []
    prev = GAM[n]
    for i, r in enumerate(res):
        w = r["win"][n]
        sel = np.flatnonzero(w["br"] == n + 1)
        iss = []
        if len(sel) == 0:
            iss.append("missing")
        else:
            j = sel[np.argmin(np.abs(w["t"][sel] - prev))]
            ts[i], hps[i] = w["t"][j], w["hpz"][j]
            if i > 0 and abs(ts[i] - prev) > 0.1:
                iss.append("jump %.3f" % (ts[i] - prev))
            prev = ts[i]
            if len(sel) > 1:
                iss.append("%d zeros on branch %d" % (len(sel), n + 1))
        if len(w["t"]) != 1:
            others = [(round(float(a), 3), int(b)) for a, b in zip(w["t"], w["br"]) if b != n + 1 or a != ts[i]]
            iss.append("%d zeros in window" % len(w["t"]))
            extra.append((r["N"], others))
        if w["nmulti"]:
            iss.append("unresolved crossings")
        if not w["cert"]:
            nocert.append((r["N"], round(w["margin"], 3)))
        if iss:
            issues.append((r["N"], iss, False))
    return ts, hps, issues, extra, nocert


# ------------------------------------------------------------------ off-line zeros (t < C0)
def chi_curve(sig):
    """t(sigma) on the off-line branch of |chi(sigma+it)| = 1 (it runs from 2pi at sigma=0,1 to C0)."""
    def lab(s, t):
        z = s + 1j * t
        return (s - 0.5) * LOGPI + np.real(loggamma((1 - z) / 2)) - np.real(loggamma(z / 2))
    a = np.full_like(sig, 6.0)
    b = np.full_like(sig, C0 + 0.01)
    fa = lab(sig, a)
    for _ in range(70):
        m = 0.5 * (a + b)
        fm = lab(sig, m)
        same = np.sign(fm) == np.sign(fa)
        a = np.where(same, m, a)
        fa = np.where(same, fm, fa)
        b = np.where(same, b, m)
    return 0.5 * (a + b)


def arg_chi(s, t):
    z = s + 1j * t
    return t * LOGPI + np.imag(loggamma((1 - z) / 2)) - np.imag(loggamma(z / 2))


def offline_sums(Nlist, sig, tc):
    """A, B sums (off-line weights) at cut points for the N in Nlist; returns f_N(sigma_j)."""
    Nmax = max(Nlist)
    pr = PR[:Nmax]
    cuts = np.unique(np.concatenate([pr[np.array(Nlist) - 1], pr[np.array(Nlist) - 1] ** 2]))
    Ymax = int(cuts[-1])
    A = np.zeros(len(sig)); B = np.zeros(len(sig))
    rec = {}
    ci = 0
    def add(ln, a):
        nonlocal A, B
        for i in range(0, len(ln), 256):
            l, w = ln[i:i + 256], a[i:i + 256]
            S = np.sin(np.outer(l, tc)) * np.exp(np.outer(l, 0.5 - sig))
            A += w @ S
            B += (w * l) @ S
    for n, ln, a in term_blocks(Ymax, block=1 << 16):
        pos = np.searchsorted(n, cuts[ci:], side="right")
        st = 0
        for p in pos:
            if p >= len(n):
                break
            add(ln[st:p], a[st:p]); st = p
            rec[int(cuts[ci])] = (A.copy(), B.copy()); ci += 1
        add(ln[st:], a[st:])
    while ci < len(cuts):
        rec[int(cuts[ci])] = (A.copy(), B.copy()); ci += 1
    out = {}
    for N in Nlist:
        X = int(pr[N - 1]); L = math.log(X)
        AX, BX = rec[X]; AY, BY = rec[X * X]
        out[N] = 2 * AY - AX - (BY - BX) / L
    return out


def count_crossings(phi):
    v = np.floor((phi - math.pi) / (2 * math.pi))
    return int(np.abs(np.diff(v)).sum()), float(np.abs(np.diff(phi)).max())


def offline_analysis():
    nsig = 20001
    sig = np.linspace(0, 1, nsig)
    sig = sig[np.abs(sig - 0.5) > 1e-12]
    tc = chi_curve(sig)
    left = sig < 0.5
    ac = arg_chi(sig, tc)
    Nsmall = list(range(1, 101))
    fs = offline_sums(Nsmall, sig, tc)
    rows = {}
    for N in Nsmall:
        L = math.log(int(PR[N - 1]))
        php = ac + 2 * fs[N]
        phs = php + 2 * np.imag(F2(((sig - 1) + 1j * tc) * L))
        r = {}
        for lab, ph in (("plain", php), ("star", phs)):
            cl, dl = count_crossings(ph[left]); cr, dr = count_crossings(ph[~left])
            # an example zero location (first crossing on the left, else right)
            v = np.floor((ph - math.pi) / (2 * math.pi))
            idx = np.flatnonzero(np.diff(v) != 0)
            idx = idx[left[idx] == left[idx + 1]]
            ex = (float(sig[idx[0]]), float(tc[idx[0]])) if len(idx) else None
            r[lab] = (cl, cr, max(dl, dr), ex)
        rows[N] = r
    # endpoint lower bounds for larger N: sigma = 0, the points next to 1/2, 1
    ends = np.array([0, np.flatnonzero(left)[-1], np.flatnonzero(~left)[0], len(sig) - 1])
    Nbig = [100, 200, 500, 1000]
    fb = offline_sums(Nbig, sig[ends], tc[ends])
    lb = {}
    for N in Nbig:
        L = math.log(int(PR[N - 1]))
        s, t = sig[ends], tc[ends]
        php = ac[ends] + 2 * fb[N]
        phs = php + 2 * np.imag(F2(((s - 1) + 1j * t) * L))
        lev = lambda a, b: abs(math.floor((b - math.pi) / (2 * math.pi)) - math.floor((a - math.pi) / (2 * math.pi)))
        lb[N] = {lab: (lev(ph[0], ph[1]), lev(ph[2], ph[3])) for lab, ph in (("plain", php), ("star", phs))}
    # sampled counts for larger N with 200 points (resolved only if max step < pi)
    sm = np.linspace(0, 1, 201)
    sm = sm[np.abs(sm - 0.5) > 1e-12]
    tm = chi_curve(sm)
    lm = sm < 0.5
    acm = arg_chi(sm, tm)
    Nmid = [200, 500, 1000]
    fm = offline_sums(Nmid, sm, tm)
    mid = {}
    for N in Nmid:
        L = math.log(int(PR[N - 1]))
        php = acm + 2 * fm[N]
        phs = php + 2 * np.imag(F2(((sm - 1) + 1j * tm) * L))
        mid[N] = {}
        for lab, ph in (("plain", php), ("star", phs)):
            cl, dl = count_crossings(ph[lm]); cr, dr = count_crossings(ph[~lm])
            mid[N][lab] = (cl, cr, max(dl, dr), float(ph.max() - ph.min()))
    return dict(rows=rows, lb=lb, mid=mid, tc_range=(float(tc.min()), float(tc.max())))


# ------------------------------------------------------------------ direct mpmath checks
def zeta_X_direct(X, s, star, dps=30):
    """|zeta_X(s)| / (2 |P_X(s)|) from the definition, plus |chi(s)| (independent of the Taylor code)."""
    mp.mp.dps = dps
    L = math.log(X)
    pp = []
    for p in small_primes(X * X):
        p = int(p); q = p
        while q <= X * X:
            pp.append((q, p)); q *= p
    s = mp.mpc(s)
    sb = mp.conj(s)
    lP = mp.mpf(0); lPb = mp.mpf(0)
    for n, p in pp:
        lp = mp.log(p); ln = mp.log(n)
        w = lp if n <= X else lp * (2 - ln / mp.log(X))
        w = w / ln
        lP += w * mp.exp(-s * ln); lPb += w * mp.exp(-sb * ln)
    if star:
        F2m = lambda z: 2 * mp.expint(2, 2 * z) / (2 * z) - mp.expint(2, z) / z
        lP -= F2m((s - 1) * mp.log(X)); lPb -= F2m((sb - 1) * mp.log(X))
    chi = mp.power(mp.pi, s - 0.5) * mp.gamma((1 - s) / 2) / mp.gamma(s / 2)
    zx = mp.exp(lP) + chi * mp.exp(lPb)
    return float(abs(zx) / (2 * abs(mp.exp(lP)))), float(abs(chi))


# ------------------------------------------------------------------ main
def main():
    log("C0 = %.10f; windows" % C0, [(round(a, 3), round(b, 3)) for a, b in zip(LO, HI)])
    MODELS["A"] = build("A", NA, 0.25 + 0.5 * np.arange(80), 0.25, 36, 0.005, 0.5)
    log("pass A moments ready")
    MODELS["B"] = build("B", NB, 6.5 + 1.0 * np.arange(30), 0.5, 60, 0.005, 1.0)
    log("pass B moments ready")
    jobs = [("A", N, st) for st in (False, True) for N in range(1, NA + 1)]
    jobs += [("B", N, st) for st in (False, True) for N in range(1, NB + 1)]
    with Pool(4) as pool:
        out = pool.map(analyse, jobs, chunksize=50)
    log("zeros found")
    resA = {st: [o for o, j in zip(out, jobs) if j[0] == "A" and j[2] == st] for st in (False, True)}
    resB = {st: [o for o, j in zip(out, jobs) if j[0] == "B" and j[2] == st] for st in (False, True)}
    R = dict(GAM=GAM, C0=C0, LO=LO, HI=HI, p=PR)
    for st in (False, True):
        key = "star" if st else "plain"
        for n in range(5):
            tA, hA, iA, eA, cA = track(resA[st], n)
            tB, hB, iB, eB, cB = track(resB[st], n)
            R[(key, n, "tA")] = tA; R[(key, n, "tB")] = tB
            R[(key, n, "issA")] = iA; R[(key, n, "issB")] = iB
            R[(key, n, "extraA")] = eA; R[(key, n, "extraB")] = eB
            R[(key, n, "nocertA")] = cA; R[(key, n, "nocertB")] = cB
            R[(key, n, "t")] = np.concatenate([tA, tB[NA:]])
            R[(key, n, "hp")] = np.concatenate([hA, hB[NA:]])
        R[(key, "below")] = [(r["N"], r["below"], r["below_resolved"], r["below_t"]) for r in resA[st]]
        R[(key, "resid")] = max(r["resid"] for r in resA[st] + resB[st])
        R[(key, "zerosA")] = {r["N"]: (r["all_t"], r["all_br"]) for r in resA[st] if r["N"] in (1, 2, 3, 5, 10, 30, 100, 300, 1000)}
    log("tracking done")
    R["offline"] = offline_analysis()
    log("off-line analysis done")
    # direct checks of exactness at a few (N, n): |zeta_X| / 2|P_X| at s = 1/2 + i t_N
    chk = []
    for key, st in (("plain", False), ("star", True)):
        for N in (1, 10, 60):
            for n in (0, 4):
                t = R[(key, n, "t")][N - 1]
                X = int(PR[N - 1])
                v0, _ = zeta_X_direct(X, mp.mpc(0.5, t), st)
                v1, _ = zeta_X_direct(X, mp.mpc(0.5, t + 1e-3), st)
                chk.append((key, N, n + 1, t, v0, v1))
    # one off-line zero, directly
    Nex = next((N for N in range(1, 101) if R["offline"]["rows"][N]["plain"][3] is not None), None)
    offchk = None
    if Nex is not None:
        ex = R["offline"]["rows"][Nex]["plain"][3]
        # refine along the curve by bisection on the phase, then evaluate directly
        X = int(PR[Nex - 1]); L = math.log(X)
        def ph(sg):
            t = float(chi_curve(np.array([sg]))[0])
            f = offline_sums([Nex], np.array([sg]), np.array([t]))[Nex][0]
            return arg_chi(sg, t) + 2 * f, t
        a = ex[0]; b = ex[0] + 1.0 / 20000
        pa, _ = ph(a); k = math.floor((pa - math.pi) / (2 * math.pi))
        lvl = math.pi + 2 * math.pi * (k + 1)
        pb, _ = ph(b)
        if (pb - lvl) * (pa - lvl) > 0:
            lvl = math.pi + 2 * math.pi * k
        for _ in range(45):
            m = 0.5 * (a + b); pm, _ = ph(m)
            if (pm - lvl) * (pa - lvl) > 0:
                a, pa = m, pm
            else:
                b = m
        sg = 0.5 * (a + b); _, t = ph(sg)
        v, ca = zeta_X_direct(X, mp.mpc(sg, t), False)
        v2, _ = zeta_X_direct(X, mp.mpc(sg, t + 1e-4), False)
        offchk = (Nex, X, sg, t, v, ca, v2)
    R["chk"] = chk; R["offchk"] = offchk
    log("direct checks done")
    import extra
    R["cont"] = extra.continuation(R, PR)
    log("continuation in X done")
    zeros = extra.zeta_zeros(CACHE, 200)
    Ns = np.unique(np.concatenate([np.arange(10, 100, 2), np.arange(100, NB + 1, 10)]))
    R["pred_N"] = Ns
    R["pred"] = extra.predict_star(zeros, Ns, PR)
    R["Sn"] = [float(np.sum(1 / (zeros[n] - np.concatenate([np.delete(zeros, n), -zeros])) ** 2)) for n in range(5)]
    # plain - star explained by the pole term: dt ~ -Im F2((-1/2+it)L) / h*'(t)
    pole = {}
    for n in range(5):
        ts, hs = R[("star", n, "t")][Ns - 1], R[("star", n, "hp")][Ns - 1]
        L = np.log(PR[Ns - 1].astype(float))
        a, _ = star_corr(ts, L)
        pole[n] = (-a / hs, R[("plain", n, "t")][Ns - 1] - ts, a, hs / L)
    R["pole"] = pole
    log("explicit-formula prediction done")
    with open(os.path.join(CACHE, "R.pkl"), "wb") as fh:
        pickle.dump(R, fh)
    np.savez(os.path.join(OUT, "series.npz"), p=PR, gammas=np.array(GAM[:5]),
             **{"t_%s_%d" % (k, n + 1): R[(k, n, "t")] for k in ("plain", "star") for n in range(5)})
    import report
    report.write(R, os.path.join(OUT, "results.md"))
    log("results written")


if __name__ == "__main__":
    main()
