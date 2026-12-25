"""Catalogue of modified N-prime Euler products that DO vanish: where the zeros are,
series whose partial sums hit an exact zero at every step, and whether any of it is zeta.

Run:  python run.py   (writes output.txt next to this file; a few minutes at most)
"""
import os as _os
REPO = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
HERE_O7 = _os.path.dirname(_os.path.abspath(__file__))
import sys, time, os
sys.path.insert(0, REPO + '/src')
from series_euler import first_primes, partial_product, chi, symmetrised
import numpy as np
from scipy.special import loggamma
from scipy.optimize import brentq
from mpmath import (mp, mpf, mpc, power, zeta, pi, log, sqrt, exp, fabs, re, im, nstr,
                    zetazero, grampoint, euler, gamma, sin, altzeta, diff, rgamma, cos, li)

mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def sieve(n):
    b = np.ones(n + 1, bool); b[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if b[i]:
            b[i * i::i] = False
    return np.nonzero(b)[0]


PBIG = sieve(1_300_000)            # first 100k primes (p_100000 = 1299709)
PS = first_primes(60)              # harness primes for mpmath work
assert list(PBIG[:60]) == PS
GAMMAS = [float(im(zetazero(n))) for n in range(1, 11)]
T0 = time.time()


def ns(x, d=8):
    return nstr(x, d)


# ---------------------------------------------------------------- helpers (numpy)
def logP_np(s, primes):
    """log prod 1/(1-p^-s) for Re s > 0 (principal logs; continuous)."""
    s = np.asarray(s, complex)
    out = np.zeros_like(s)
    for p in primes:
        out -= np.log1p(-np.exp(-s * np.log(float(p))))
    return out


def theta_np(t):
    t = np.asarray(t, float)
    return np.imag(loggamma(0.25 + 0.5j * t)) - 0.5 * t * np.log(np.pi)


def logchi_np(s):
    s = np.asarray(s, complex)
    return (s * np.log(2) + (s - 1) * np.log(np.pi) + np.log(np.sin(np.pi * s / 2))
            + loggamma(1 - s))


def winding(vals_log):
    """winding number of a closed curve given log of the values (only Im used, mod 2 pi)."""
    a = np.unwrap(np.imag(vals_log))
    return (a[-1] - a[0]) / (2 * np.pi)


def rect(s0, s1, t0, t1, dt):
    """counter-clockwise boundary of [s0,s1]x[t0,t1], closed."""
    nv = int((t1 - t0) / dt) + 1
    nh = int((s1 - s0) / dt * 0.2) + 400
    left = s0 + 1j * np.linspace(t1, t0, nv)
    bottom = np.linspace(s0, s1, nh) + 1j * t0
    right = s1 + 1j * np.linspace(t0, t1, nv)
    top = np.linspace(s1, s0, nh) + 1j * t1
    return np.concatenate([bottom, right, top, left, bottom[:1]])


# ---------------------------------------------------------------- mp helpers
def P(s, N):
    return partial_product(s, N, None, PS)


def chi2(s):
    """chi(s) = (2 pi)^s / (2 cos(pi s/2) Gamma(s)); same function as the harness chi, no gamma poles."""
    return power(2 * pi, s) * rgamma(s) / (2 * cos(pi * s / 2))


def D(s, N):      # antisymmetric combination
    return P(s, N) - chi2(s) * P(1 - s, N)


def G(s, N):      # symmetric combination with 1-s (equals Gonek's on the critical line only)
    return P(s, N) + chi2(s) * P(1 - s, N)


def real_zeros(f, a, b, h=0.005, tol_rel=1e-12):
    """sign changes of real function f on [a,b] (grid offset to avoid integers), refined by
    bisection; a sign change is kept only if |f| at the refined point is tiny (not a pole)."""
    xs = [mpf(a) + h * (k + mpf('0.3713')) for k in range(int((b - a) / h))]
    vals = []
    for x in xs:
        try:
            vals.append(re(f(x)))
        except (ValueError, ZeroDivisionError):
            vals.append(None)
    roots = []
    for i in range(len(xs) - 1):
        u, v = vals[i], vals[i + 1]
        if u is None or v is None or u == 0 or (u > 0) == (v > 0):
            continue
        lo, hi, flo = xs[i], xs[i + 1], u
        bad = False
        for _ in range(110):
            mid = (lo + hi) / 2
            try:
                fm = re(f(mid))
            except (ValueError, ZeroDivisionError):
                bad = True; break
            if fm == 0:
                lo = hi = mid; break
            if (fm > 0) == (flo > 0):
                lo, flo = mid, fm
            else:
                hi = mid
        if bad:
            continue
        r = (lo + hi) / 2
        try:
            fr = fabs(f(r))
        except (ValueError, ZeroDivisionError):
            continue
        scale = max(fabs(u), fabs(v), mpf(1))
        if fr < tol_rel * scale:
            roots.append(r)
    return roots


# =================================================================================
say('# Catalogue run output\n')
say('first zeta zeros gamma_1..10 =', [round(g, 4) for g in GAMMAS])
say('zeta(1/2) =', ns(zeta(mpf(1) / 2), 10), '; 1/zeta(1/2) =', ns(1 / zeta(mpf(1) / 2), 10))

# =================================================================================
say('\n## 1. Truncated factors prod_{p<=p_N} (1 + p^-s + ... + p^-Ks)')
for K in (1, 2, 3):
    for N in (1, 3, 6):
        ps = [float(p) for p in PS[:N]]
        T = 40.0
        # predicted zeros in |Im| < T: s = 2 pi i n /((K+1) log p), n != 0 mod K+1, all on Re s = 0
        pred = []
        for p in PS[:N]:
            nmax = int(T * (K + 1) * float(log(p)) / (2 * np.pi))
            pred += [2 * np.pi * n / ((K + 1) * np.log(p)) for n in range(-nmax, nmax + 1)
                     if n % (K + 1) != 0]
        # argument principle on [-1,1]x[-T,T] (F entire)
        z = rect(-1.0, 1.0, -T, T, 2e-3)
        F = np.ones_like(z)
        for p in ps:
            x = np.exp(-z * np.log(p))
            F *= sum(x ** j for j in range(K + 1))
        w = winding(np.log(F))
        # residual at predicted zeros (mp) and min on the real axis
        resid = max(fabs(partial_product(mpc(0, t), N, K, PS)) for t in pred[:40]) if pred else 0
        xr = np.linspace(-5, 5, 2001)
        Fr = np.ones_like(xr)
        for p in ps:
            x = p ** (-xr)
            Fr *= sum(x ** j for j in range(K + 1))
        say(f'K={K} N={N}: predicted zeros (all Re s=0) in |t|<{T}: {len(pred)}; '
            f'winding number on [-1,1]x[-T,T]: {w:.4f}; max|F| at predicted zeros: {ns(resid, 3)}; '
            f'min F on real axis [-5,5] = {Fr.min():.4f} (>1)')

say('\nSeries for K=1,2,3 (exact zero of the N-th factor; Re s_N = 0 always):')
for K in (1, 2, 3):
    rows = []
    for t0, label in ((0.0, '-> 0'), (GAMMAS[0], '-> i*gamma_1 (on Re s = 0!)')):
        for N in (1, 2, 5, 10, 50, 60):
            p = PS[N - 1] if N <= 60 else int(PBIG[N - 1])
            L = float(log(p))
            if t0 == 0:
                n = 1
            else:
                n = round((K + 1) * t0 * L / (2 * np.pi))
                if n % (K + 1) == 0:
                    n += 1 if (K + 1) * t0 * L / (2 * np.pi) > n else -1
            sN = mpc(0, 2 * pi * n / ((K + 1) * log(p)))
            val = partial_product(sN, N, K, PS)
            rows.append(f'N={N}: s_N={ns(sN, 6)} |F_N(s_N)|={ns(fabs(val), 2)}')
        say(f'  K={K} {label}: ' + '; '.join(rows[-6:]))
for N in (10 ** 3, 10 ** 5):
    p = int(PBIG[N - 1])
    say(f'  distance |s_N - i gamma_1| <= pi/((K+1) log p_N) = {np.pi / (2 * np.log(p)):.4f} (K=1, N={N})'
        f'   [convergence only like 1/log p_N]')

# =================================================================================
say('\n## 2. Reciprocal product R_N(s) = prod (1 - p^-s)   and   A_N(s) = prod 1/(1 + p^-s)')
for N in (1, 3, 6):
    T = 40.0
    z = rect(-1.0, 1.0, -T + 0.0123, T + 0.0123, 2e-3)
    F = np.ones_like(z)
    for p in PS[:N]:
        F *= 1 - np.exp(-z * np.log(float(p)))
    w = winding(np.log(F))
    pred = N + sum(int((T + 0.0123) * float(log(p)) / (2 * np.pi)) + int((T - 0.0123) * float(log(p)) / (2 * np.pi))
                   for p in PS[:N])
    eps = mpf('1e-12')
    Rr = partial_product(eps, N, None, PS)
    ratio = (1 / Rr) / eps ** N
    prodlog = 1
    for p in PS[:N]:
        prodlog *= log(p)
    say(f'N={N}: zeros predicted in box (s=0 of order N, plus 2 pi i m/log p): {pred}; winding: {w:.4f}; '
        f'R_N(eps)/eps^N = {ns(ratio, 8)} vs prod log p = {ns(prodlog, 8)}')
say('A_N(s) has no zeros: |A_N(s)| >= prod 1/(1+p^-sigma) > 0; its poles are at s = i(2m+1)pi/log p.')
say('R_N along real s -> 1/2 tends to 0 (Euler product divergence), but 1/zeta(1/2) = -0.6848:')
for N in (10, 100, 1000, 10 ** 4, 10 ** 5):
    ps = PBIG[:N].astype(float)
    lr = np.sum(np.log1p(-ps ** -0.5))
    say(f'  N={N:>6} p_N={int(PBIG[N - 1]):>8}: log R_N(1/2) = {lr:10.3f}   -li(sqrt p_N) - loglog(p_N)/2 = '
        f'{float(-li(sqrt(ps[-1])) - log(log(ps[-1])) / 2):10.3f}')
s_user = [sum(mpf(1) / 3 ** k for k in range(1, n + 1)) for n in range(1, 61)]
say('  R_N(s_N) along s_N = 1/3+1/9+...: ' + ', '.join(
    f'N={N}: {ns(1 / P(s_user[N - 1], N), 5)}' for N in (1, 5, 10, 20, 40, 60)))

# =================================================================================
say('\n## 3. Twisted factors prod (1 - a_p p^-s): zeros at s = (log a_p + 2 pi i m)/log p')
a = {2: mpc(3, 1), 3: mpc('0.5', -2), 5: mpf(7)}
for p, ap in a.items():
    for m in (0, 1, -2):
        s = (log(ap) + 2j * pi * m) / log(p)
        say(f'  p={p} a_p={ns(ap, 4)} m={m}: s={ns(s, 8)} (Re = log|a_p|/log p = {ns(log(fabs(ap)) / log(p), 8)}); '
            f'|1 - a_p p^-s| = {ns(fabs(1 - ap * power(p, -s)), 2)}')


def Q(s, N):  # prod_{k<=N} (1 - p^{1/2-s}) = R_N(s - 1/2)
    out = mpf(1)
    for p in PS[:N]:
        out *= 1 - power(p, mpf(1) / 2 - s)
    return out


say('a_p = sqrt(p):  Q_N(s) = prod (1 - p^{1/2-s}) = R_N(s-1/2).  Q_N(1/2) =',
    [Q(mpf(1) / 2, N) for N in (1, 5, 20)], ' (exact zero of order N);'
    ' limit 1/zeta(s-1/2) at s=1/2 equals 1/zeta(0) =', ns(1 / zeta(0), 6))
say('Complex series s_N = 1/2 + 2 pi i/log p_N (zero of the N-th factor) -> 1/2:')
for N in (1, 2, 5, 10, 30, 60):
    sN = mpf(1) / 2 + 2j * pi / log(PS[N - 1])
    say(f'  N={N:>3}: s_N = {ns(sN, 8)}   |Q_N(s_N)| = {ns(fabs(Q(sN, N)), 2)}')
say('Same construction steered to 1/2 + i*gamma_1 and to 1/2 + 17i (17 is NOT a zeta ordinate):')
for t0 in (GAMMAS[0], 17.0):
    row = []
    for N in (5, 20, 60, 1000, 100000):
        p = int(PBIG[N - 1]); m = round(t0 * np.log(p) / (2 * np.pi))
        tN = 2 * np.pi * m / np.log(p)
        row.append(f'N={N}: t_N={tN:.4f}')
    say(f'  t0={t0:.4f}: ' + '; '.join(row))
say('Fitted twist a_{p_k} = p_k^{s_k} with s_k the user series 1/3+1/9+...: F_N(s) = prod_k (1 - p_k^{s_k - s})')
for N in (1, 2, 5, 10, 30):
    val = mpf(1)
    for k in range(N):
        val *= 1 - power(PS[k], s_user[k] - s_user[N - 1])
    say(f'  N={N:>3}: s_N={ns(s_user[N - 1], 12)}  F_N(s_N) = {val}  (zero comes from factor k=N alone)')

# =================================================================================
say('\n## 4. Antisymmetric D_N(s) = P_N(s) - chi(s) P_N(1-s)')
say('chi(1/2) =', ns(chi(mpf(1) / 2), 25), '; check chi2 = chi at 0.3+2i:', ns(chi2(mpc(0.3, 2)) - chi(mpc(0.3, 2)), 3))
for N in (1, 2, 5, 20, 60):
    say(f'  D_N(1/2) for N={N}: {ns(D(mpf(1) / 2, N), 3)};  D_N(1/2+1e-6)/1e-6 = {ns(D(mpf(1)/2 + mpf("1e-6"), N) / mpf("1e-6"), 6)}')
say('Real zeros of D_N in [-12.5, 13.5] (sign changes that are not poles):')
for N in (1, 2, 3, 5, 10, 20):
    rz = real_zeros(lambda x: D(x, N), -12.5, 13.5, h=0.01)
    say(f'  N={N:>2}: ' + ', '.join(ns(r, 10) for r in rz))

# critical line: D_N zero  <=>  phi_N(t) = theta(t) + arg P_N(1/2+it) in pi Z ;  Gonek zero <=> pi/2 + pi Z
say('\nCritical line. phi_N(t) = theta(t) + arg P_N(1/2+it).  D_N = 2i e^{-i theta} |P_N| sin(phi_N).')
theta_p0 = float(0.5 * mp.digamma(0.25) - 0.5 * log(pi))
say(f"theta'(0) = {theta_p0:.6f}")
tt = np.arange(1, 400001) * 1e-4          # (0, 40]
TH = theta_np(tt)


def crossings(phi, offset):
    k = np.floor((phi - offset) / np.pi)
    idx = np.nonzero(np.diff(k))[0]
    # linear interpolation of the crossing
    out = []
    for i in idx:
        c = offset + np.pi * max(k[i], k[i + 1])
        out.append(tt[i] + (c - phi[i]) / (phi[i + 1] - phi[i]) * (tt[i + 1] - tt[i]))
    return np.array(out)


ZD = {}
for N in (1, 2, 5, 10, 30, 100, 1000):
    phi = TH + np.imag(logP_np(0.5 + 1j * tt, PBIG[:N]))
    zD = crossings(phi, 0.0)
    zG = crossings(phi, np.pi / 2)
    ZD[N] = (zD, zG)
    slope = theta_p0 - sum(np.log(p) / (np.sqrt(p) - 1) for p in PBIG[:N].astype(float))
    say(f'N={N:>4}: #D-zeros in (0,1]: {np.sum(zD <= 1):>3}, in (0,40]: {len(zD):>4};  #Gonek zeros in (0,40]: '
        f'{len(zG):>4};  first D-zero t_1={zD[0]:.5f} (linear prediction pi/|phi\'(0)| = {np.pi / abs(slope):.5f})')
say('zeta: number of zeros in (0,40] = 6;  theta(40)/pi + 1 = %.2f' % (theta_np(40.0) / np.pi + 1))
say('D_N zeros in [10,40] vs zeta zeros (u = relative position inside the gap between consecutive zeta zeros;'
    ' u near 0 or 1 = near a zeta zero, u near 0.5 = between):')
gam = [10.0] + GAMMAS[:6] + [40.0]
for N in (5, 10, 30, 100):
    zD, zG = ZD[N]
    for name, zz in (('D', zD), ('Gonek', zG)):
        sel = zz[(zz > GAMMAS[0]) & (zz < GAMMAS[5])]
        us = []
        for z in sel:
            j = max(i for i in range(6) if GAMMAS[i] < z)
            us.append((z - GAMMAS[j]) / (GAMMAS[j + 1] - GAMMAS[j]))
        dist = [min(abs(z - g) for z in zz) for g in GAMMAS[:6]]
        say(f'  N={N:>3} {name:>5}: zeros in [gamma_1, gamma_6]: ' + ' '.join(f'{z:.3f}' for z in sel)
            + f'\n            u = ' + ' '.join(f'{u:.2f}' for u in us)
            + f';  distance of gamma_1..6 to nearest {name}-zero: ' + ' '.join(f'{d:.3f}' for d in dist))
gp = [float(grampoint(n)) for n in range(-1, 7)]
say('  Gram points g_-1..g_6 =', ' '.join(f'{g:.3f}' for g in gp))

say('\nOff-line zeros of D_N: argument principle on [0.1,0.9] x [-T,T] (D_N analytic in 0<Re s<1)'
    ' vs zeros counted on the line')
for N, T, dt in ((1, 30.0, 2e-4), (2, 30.0, 2e-4), (3, 30.0, 2e-4), (5, 30.0, 2e-4), (10, 30.0, 2e-4),
                 (30, 30.0, 1e-4), (100, 20.0, 1e-4)):
    T = T + 0.000123
    z = rect(0.1, 0.9, -T, T, dt)
    L = logchi_np(z) + logP_np(1 - z, PBIG[:N]) - logP_np(z, PBIG[:N])
    w = np.where(L.real > 0, L + np.log(np.exp(-L) - 1 + 0j), np.log(1 - np.exp(L) + 0j))
    wind = winding(w)
    t_line = np.arange(1, int(T / 5e-5) + 1) * 5e-5
    phi = theta_np(t_line) + np.imag(logP_np(0.5 + 1j * t_line, PBIG[:N]))
    k = np.floor(phi / np.pi)
    on = 2 * np.count_nonzero(np.diff(k)) + 1
    # crossings of the first grid point (phi(0)=0 at t=0 counted by the +1)
    say(f'  N={N:>3} T={T:.0f}: zeros in rectangle = {wind:.3f};  on the line = {on};  off-line = {wind - on:.3f}')

say('Extra real zero z_N in (-2,0) (mirror 1-z_N in (1,3)): D_N has one for odd N, G_N for even N; z_N -> 0 slowly:')
for N in (5, 6, 7, 10, 11, 20, 21, 40, 41, 60):
    g = real_zeros(lambda x: G(x, N), -1.9, -0.01, h=0.002)
    d = real_zeros(lambda x: D(x, N), -1.9, -0.01, h=0.002)
    say(f'  N={N:>2}: G_N: {[ns(r, 6) for r in g]}   D_N: {[ns(r, 6) for r in d]}')

say('Locations of some off-line zeros (grid minima of |D_N/P_N| polished by findroot; pairs sigma <-> 1-sigma):')
from mpmath import findroot


def offline(N, T=30.0, h=0.01):
    sig = np.arange(0.12, 0.88 + 1e-9, h); ts = np.arange(0.05, T, h)
    S, TT = np.meshgrid(sig, ts, indexing='ij'); z = S + 1j * TT
    L = logchi_np(z) + logP_np(1 - z, PBIG[:N]) - logP_np(z, PBIG[:N])
    A = np.abs(1 - np.exp(np.minimum(L.real, 50) + 1j * L.imag))
    found = []
    for i in range(1, A.shape[0] - 1):
        for j in range(1, A.shape[1] - 1):
            v = A[i, j]
            if v < 0.3 and v <= A[i - 1:i + 2, j - 1:j + 2].min():
                try:
                    r = findroot(lambda s: D(s, N) / P(s, N), mpc(sig[i], ts[j]))
                except Exception:
                    continue
                if 0.05 < re(r) < 0.95 and 0 < im(r) < T and all(abs(r - q) > 1e-8 for q in found):
                    found.append(r)
    return [r for r in found if abs(re(r) - 0.5) > 1e-10]


for N in (1, 2, 5):
    off = sorted(offline(N), key=lambda r: float(im(r)))
    say(f'  N={N}: ' + ', '.join(f'{float(re(r)):.4f}+{float(im(r)):.3f}i' for r in off))

say('\nSeries s_N = 1/2 + i t_1(N) (smallest positive D_N zero on the critical line) -> 1/2:')
def phiN(t, primes):
    return float(theta_np(t) + np.imag(logP_np(np.array([0.5 + 1j * t]), primes))[0])
rows = []
for N in (1, 2, 3, 5, 10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000):
    pr = PBIG[:N]
    slope = theta_p0 - np.sum(np.log(pr) / (np.sqrt(pr) - 1.0))
    h = np.pi / abs(slope) / 40
    t, f0 = h, phiN(h, pr)
    while -np.pi < f0 < 0:
        t += h; f0 = phiN(t, pr)
    target = -np.pi if f0 <= -np.pi else 0.0
    t1 = brentq(lambda x: phiN(x, pr) - target, t - h, t, xtol=1e-14)
    chk = ''
    if N <= 60:
        chk = f'  |D_N(s_N)|/|P_N(s_N)| = {ns(fabs(D(mpc(0.5, t1), N)) / fabs(P(mpc(0.5, t1), N)), 2)}'
    say(f'  N={N:>6} p_N={int(pr[-1]):>8}: t_1 = {t1:.6f}   pi/|phi_N\'(0)| = {np.pi / abs(slope):.6f}   '
        f'pi/(2 sqrt p_N) = {np.pi / (2 * np.sqrt(pr[-1])):.6f}{chk}')

# =================================================================================
say('\n## 5. chi(s) P_N(1-s),  G_N(s) = P_N(s) + chi(s) P_N(1-s),  and Gonek form P_N(s)+chi(s)P_N(conj s)')
for N in (1, 5, 30):
    vals = [chi(mpf(x)) * P(1 - mpf(x), N) for x in (0, -2, -4, -6)]
    say(f'  chi(s)P_N(1-s) at s=0,-2,-4,-6 (N={N}):', [ns(v, 3) for v in vals])
for x in (-1, -3, mpf('-0.5')):
    say(f'  s={x}: chi(s)P_N(1-s) for N=1,5,30,60: ' + ', '.join(ns(chi(mpf(x)) * P(1 - mpf(x), N), 10) for N in (1, 5, 30, 60))
        + f';  zeta(s) = {ns(zeta(mpf(x)), 10)}')
say('  on (0,1): chi > 0 and P_N > 0, e.g. chi(1/2)P_N(1/2) for N=5:', ns(chi(mpf(0.5)) * P(mpf(0.5), 5), 8))
say('Real zeros of G_N in [-12.5, 13.5]:')
for N in (1, 2, 3, 5, 10, 20):
    rz = real_zeros(lambda x: G(x, N), -12.5, 13.5, h=0.01)
    say(f'  N={N:>2}: ' + ', '.join(ns(r, 10) for r in rz))
say('Series r_N = real zero of G_N nearest to -2 (exact zero at every step):')
for N in (2, 3, 4, 5, 6, 8, 10, 15, 20):
    rz = real_zeros(lambda x: G(x, N), -3.0, -1.0, h=0.002)
    if rz:
        r = min(rz, key=lambda r: fabs(r + 2))
        say(f'  N={N:>2}: r_N = {ns(r, 25)}   r_N + 2 = {ns(r + 2, 3)}')
    else:
        say(f'  N={N:>2}: no real zero of G_N in (-3,-1)')
say('Gonek form on the real axis: P_N(sigma) (1 + chi(sigma)); zeros where chi(sigma) = -1 (independent of N):')
cz = real_zeros(lambda x: chi2(x) + 1, -44.5, 45.5, h=0.005)
say('  chi(sigma) = -1 at sigma =', ', '.join(ns(r, 10) for r in cz))
s17 = [r for r in cz if r > 0][0]
say('  check: harness symmetrised(sigma, N=10)/P_N(sigma) at sigma=%s: %s;  zeta(sigma) = %s (no zeta zero)' % (
    ns(s17, 10), ns(symmetrised(s17, 10, primes=PS) / P(s17, 10), 3), ns(zeta(s17), 10)))
say('  (for sigma > 21 the crossings sit within <1e-3 of the odd poles of chi and are not resolved by the scan; '
    'mirrors sigma -> 1-sigma approach the trivial zeros -2k, k >= 11)')

# =================================================================================
say('\n## 6. Further modifications with a real zero at 1/2 at every step')
half = mpf(1) / 2
say('(a) one factor inserted: (1 - 2^{1/2-s}) P_N(s) at s=1/2:',
    [(1 - power(2, half - half)) * P(half, N) for N in (1, 10, 60)],
    '; limit function (1-2^{1/2-s}) zeta(s) also vanishes at 1/2 (zeta(1/2) finite): put in by hand.')
say('    its other zeros: s = 1/2 + 2 pi i m/log 2 = 1/2 + i*%s*m (spacing 2pi/log 2), not zeta zeros' % ns(2 * pi / log(2), 8))
say('(b) eta-type: (1 - 2^{1-2s}) P_N(2s) at s=1/2 =',
    [(1 - power(2, 1 - 2 * half)) * P(2 * half, N) for N in (1, 10, 60)],
    '; but the limit is eta(2s) at s=1/2 = eta(1) = log 2 =', ns(altzeta(1), 10))
vals = []
for N in (10, 60, 100000):
    x = 1 + 2e-3
    lp = np.sum(-np.log1p(-PBIG[:N].astype(float) ** -x))
    vals.append(f'N={N}: {(1 - 2 ** (1 - x)) * np.exp(lp):.5f}')
say('    near 1/2: (1-2^{1-2s})P_N(2s) at s=0.5+1e-3: ' + ', '.join(vals) + '  (-> eta(1.002) as N grows)')

say('(a2) twist + truncation: prod (1 + p^{1/2-s}) has its zeros exactly on Re s = 1/2 at 1/2 + i(2m+1)pi/log p, '
    'but no real zero: value at s=1/2 for N=10 is ' + ns(partial_product(mpf(0), 10, 1, PS), 6) + ' = 2^10')
say('    e.g. |prod_{N=10}(1+p^{1/2-s})| at s = 1/2 + i pi/log 29 :', ns(fabs(partial_product(mpc(0, pi / log(29)), 10, 1, PS)), 3))

# (c) elliptic curves: root number -1 (37a1, rank 1) vs +1 (11a1, rank 0); partial Euler products at the centre s=1
say('(c) Arithmetic analogue: partial Euler products of L(E,s) at the centre s=1 (never exactly 0):')


def ap_list(coef, primes):
    a2, a4, a6 = coef
    out = []
    for p in primes:
        p = int(p)
        if p == 2:
            cnt = sum(1 for x in range(2) for y in range(2)
                      if (y * y + y - (x ** 3 + a2 * x * x + a4 * x + a6)) % 2 == 0)
        else:
            x = np.arange(p, dtype=np.int64)
            f = (x * x % p * x + a2 * x * x + a4 * x + a6) % p
            sq = np.zeros(p, bool); sq[(x * x) % p] = True
            v = (4 * f + 1) % p
            leg = np.where(v == 0, 0, np.where(sq[v], 1, -1))
            cnt = p + int(leg.sum())
        out.append(p - cnt)
    return np.array(out)


EP = sieve(100000)
for name, coef, bad, Lval, r in (('11a1', (-1, -10, -20), 11, 0.2538418608559107, 0),
                                  ('37a1', (0, -1, 0), 37, 0.3059997738340523, 1)):
    ap = ap_list(coef, EP)
    say(f'   {name}: a_2..a_13 = {list(ap[:6])}, a_{bad} = {ap[list(EP).index(bad)]}')
    good = EP != bad
    lf = np.where(good, -np.log1p(-ap / EP + 1.0 / EP), -np.log1p(-ap / EP))
    cum = np.cumsum(lf)
    pred = Lval / (np.sqrt(2) * np.exp(r * 0.5772156649))
    row = []
    for X in (100, 1000, 10000, 100000):
        i = np.searchsorted(EP, X, side='right') - 1
        val = np.exp(cum[i])
        row.append(f'x={X}: prod={val:.4f}, prod*(log x)^{r}={val * np.log(X) ** r:.4f}')
    say('     ' + '; '.join(row) + f'   [Goldfeld constant L^(r)(1)/(r! sqrt2 e^(r gamma)) = {pred:.4f}]')

say('\nruntime %.1f s' % (time.time() - T0))
with open(os.path.join(HERE, 'output.txt'), 'w') as fh:
    fh.write('\n'.join(OUT) + '\n')
