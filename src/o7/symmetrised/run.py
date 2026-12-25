"""Experiment O7 (symmetrised variant): Gonek-type symmetrisation of the user's partial Euler products.

    P_N(s) = prod_{first N primes} 1/(1-p^-s)
    Z_N(s) = P_N(s) + chi(s) P_N(conj s)      (Gonek's form, sharp cut at the first N primes)
    A_N(s) = P_N(s) + chi(s) P_N(1-s)          (analytic variant)

Tasks: (1) zeros of Z_N on the critical line vs zeta zeros, (2) Z_N along the user's series sigma_N,
(3) zeros of A_N in the strip, (4) what is proved.  Writes results.md next to this file.
Run:  python run.py     (about 4-5 minutes)
"""
import os as _os
REPO = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))))
HERE_O7 = _os.path.dirname(_os.path.abspath(__file__))
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, REPO + '/src')

from scipy.special import psi
from mpmath import mp, siegeltheta, diff, findroot, mpc, fabs
import series_euler as se
from lib import primes_upto_count, logchi
import task1
import task2
import task3
import arcs

OUT = []

PROSE = r"""# O7, symmetrised variant: results

Files: `run.py` (driver, about 200 s), `lib.py`, `task1.py`, `task2.py`, `task3.py`, `arcs.py`, `t3bnd_lib.py`, all in this
directory. Section numbers below refer to the tables that follow. Notation: P_N = product of 1/(1-p^-s) over the first N
primes, Z_N(s) = P_N(s) + chi(s) P_N(conj s), A_N(s) = P_N(s) + chi(s) P_N(1-s), gamma_n = zeta zeros.
"X_N = 1 + 1/2 + ..." is read as the geometric series 1 + 1/2 + 1/4 + ... -> 2 (series c). The harmonic series diverges,
which would give s_N = 1/H_N -> 0, not 1/2. A slow series from the right, X_N = 2 - 1/N, is added as series d.

## Summary

1. **At the user's literal points s = s_N (real) neither symmetrisation vanishes.** For 0 < sigma < 1, chi(sigma) > 0 and
   P_N(sigma) > 1, so Z_N(sigma) = P_N(sigma)(1 + chi(sigma)) > 0 and A_N(sigma) > 0.
2. **Z_N has its zeros on sigma = 1/2 at every step N, independently of any series.** This is Gonek's mechanism: P_N never
   vanishes and |P_N(conj s)| = |P_N(s)|, so a zero needs |chi(s)| = 1, which for t >= C0 = 6.28983598883690 holds only on
   the line (proved below, with one numerical one-variable check). The 1/2 is supplied by chi, i.e. by the functional
   equation, not by the series.
3. **Along the series (sigma_N != 1/2) there is no zero at any finite step** (all four series, t in (0, 60]). For t >= C0
   this is proved. For t < C0 the only candidate is one point t*(sigma_N) on an arc, and every series misses it
   (|Z_N|/|P_N| >= 0.021 there). Near each zero the minimum over t is exactly |P_N| |1 - |chi||, approximately
   |P_N(1/2+it_n)| 2|theta'(t_n)| |sigma_N - 1/2| (checked: ratio 1.000000). So it is linear in the distance to the line:
   it drops by a factor of 3 per step for sum 3^-k, 2 per step for 1/X_N, like N^-1/2 and N^-1 for the slow series. The
   series reach zeros only in the limit sigma = 1/2.
4. **The limit is not zeta's zeros.** On the line, the zeros of the sharp Z_N approach gamma_n quickly at first (max error
   over n <= 10: 0.47 at N=1, 0.12 at N=10, 0.028 at N=100, best 0.0128 at N=104). After that they **wander**: 0.061 at
   N=1000, 0.094 at N=10^4, and each zero's error changes sign dozens of times as primes are added. Spurious zeros also
   multiply. There is one below C0 for N <= 9, 61 at N=1000 and 212 at N=10^4. From N = 1138 some appear above C0 too;
   at N=10^4 they reach t = 17.4, past gamma_1. On the line the sharp product does not converge as N -> infinity. Gonek's
   smoothed weights and pole correction (docs/O5) are what make the zeros converge, and even that is proved only
   assuming RH.
5. **Surprise: Z_N does have zeros off the line,** in the narrow band 2 pi + 3.4e-8 <= t < C0 = 6.2898 (width 0.0067).
   There |chi| = 1 holds on two arcs leaving the line at (1/2, C0). 98.6% of N <= 2000 have such a zero, and every N in
   512..2000 does. The first is N = 7, s = 0.00764743 + 6.28338716i; at N=1000 there is one at sigma = 0.4995. All were
   checked with series_euler.symmetrised in 40-digit arithmetic: |Z_N|/|P_N| <= 1e-11. So "RH for Z_N above C0" is sharp
   in t. One could formally take sigma_N to be the real part of such a zero for every N >= 512 and get "a series that
   generates zeros every time". But these zeros sit at t ~ 2 pi, where zeta has no zeros (gamma_1 = 14.13). They are
   artefacts of where the curve |chi| = 1 branches, not approximations to zeta zeros.
6. **Analytic variant A_N:** for t < 40 all its zeros are on the line for N <= 4 (7 zeros; boundary argument principle
   down to eps = 1e-4 agrees). Off-line pairs sigma <-> 1-sigma appear from N = 5 (sigma = 0.043/0.957 at t = 20.94; the
   lowest at t = 15.42). They multiply and move inward: 52 at N=10, 153 at N=20, 328 at N=50 (one at 0.480 + 0.391i),
   at least 513 at N=100. This matches Gonek's remark that P_X(1-s) is far too large right of the line. The analytic
   variant has no Riemann hypothesis; only the conjugate (non-analytic) Z_N has one.
7. **A forced spurious zero:** e^{i theta} Z_N(1/2) = 2 P_N(1/2) > 0 while zeta(1/2) < 0. So every Z_N must change sign
   once more than Hardy's Z before gamma_1; this is the small-t zero seen for every N (t = 0.82 at N=0, 0.43 at N=1, ...).

## Proved here (short proofs) vs numerical only

**Proved.**
* (P1) P_N has real coefficients, so P_N(conj s) = conj P_N(s). Hence Z_N(s) = P_N(s)(1 + r e^{i phi}) with r = |chi(s)| and
  phi = arg chi(s) - 2 arg P_N(s). Therefore |Z_N(s)| >= |P_N(s)| |1 - r| >= prod(1 + p^-sigma)^-1 |1 - r|, and
  Z_N(s) = 0 <=> r = 1 and phi = pi (mod 2 pi).
* (P2) chi(1/2+it) = e^{-2 i theta(t)}, so Z_N(1/2+it) = 2|P_N| e^{-i theta} cos(theta + arg P_N). The zeros on the line
  are the solutions of theta(t) + arg P_N(1/2+it) = pi/2 (mod pi).
* (P3) Real points: chi(sigma) = 2^sigma pi^(sigma-1) sin(pi sigma/2) Gamma(1-sigma) > 0 on (0,1). Hence item 1.
* (P4) **C0 lemma.** For t >= C0 = 6.28983598883690 (theta'(C0) = 0) and 0 <= sigma <= 1, |chi(sigma+it)| = 1 only at
  sigma = 1/2. Proof: d/dsigma log|chi| = D(sigma,t) = log pi - Re psi((1-sigma+it)/2)/2 - Re psi((sigma+it)/2)/2.
  Re psi(x+iy) = -gamma + sum_{n>=0} [1/(n+1) - (n+x)/((n+x)^2+y^2)] is strictly increasing in |y| for x >= 0, so D is
  strictly decreasing in t. Also D(1/2,t) = -2 theta'(t) = 0 at C0. **Numerical input (one variable):**
  D(sigma, C0) <= 0 on [0,1] with maximum 0 only at sigma = 1/2 (10^5-point grid; D'' = -0.025 there, D(0,C0) = -0.0032).
  Not interval-certified. Hence for t >= C0, log|chi(sigma+it)| is strictly decreasing in sigma and vanishes only at
  sigma = 1/2. **Consequence: for every N, every zero of Z_N in 0 <= sigma <= 1 with t >= C0 lies on sigma = 1/2.** The
  same holds for any nowhere-zero product with real coefficients.
* (P5) **C0 is sharp.** Gamma reflection gives |chi(1+it)|^2 = (2 pi/t) coth(pi t/2), which is decreasing and equals 1 at
  t_b = 6.2831853408 = 2 pi + 3.36e-8. For t_b < t < C0: D(1/2,t) > 0 (D decreasing in t, zero at C0), so log|chi| > 0
  just right of 1/2, while log|chi(1+it)| < 0. By the intermediate value theorem |chi| = 1 at some sigma in (1/2, 1),
  and at 1 - sigma since chi(s) chi(1-s) = 1. So below C0 the |chi| argument cannot exclude off-line zeros.
* (P6) **Along a series:** for sigma_N != 1/2 and t >= C0, Z_N(sigma_N + it) != 0, with the explicit lower bound
  |Z_N| >= prod(1 + p^-sigma_N)^-1 (1 - e^{-|sigma_N - 1/2| m(t)}), where m(t) = min over sigma of |D(sigma,t)| > 0 for
  t > C0. This is linear in |sigma_N - 1/2|.
* (P7) A_N(1-s) = chi(1-s) A_N(s) (from chi(s) chi(1-s) = 1), and A_N = Z_N on sigma = 1/2.

**Numerical only.** All zero tables and errors against gamma_n, the wandering and the spurious-zero counts. The minima
m_n along the series. That |chi| != 1 off the line for 0 < t < t_b (grid). The existence and location of the off-line
zeros of Z_N on the arcs (40-digit mpmath residuals; an intermediate-value argument on the phase along the arc would make
each one rigorous, but that was not done). All zeros of A_N.

## Tables
"""


def w(line=''):
    OUT.append(line)
    print(line, flush=True)


def part_chi():
    """C0, the arcs |chi| = 1, and the monotonicity facts behind the 'RH for Z_N above C0'."""
    mp.dps = 30
    C0 = findroot(lambda t: diff(siegeltheta, t), 6.29)
    C0f = float(C0)

    def D(sig, t):            # d/dsigma log|chi(sigma+it)|
        s = sig + 1j * t
        return np.log(np.pi) - 0.5 * np.real(psi((1 - s) / 2)) - 0.5 * np.real(psi(s / 2))

    sg = np.linspace(0, 1, 100001)
    d = D(sg, C0f)
    h = 1e-3
    d2 = (D(0.5 + h, C0f) - 2 * D(0.5, C0f) + D(0.5 - h, C0f)) / h ** 2
    # grid check of the |chi| = 1 set off the line
    s_r = np.linspace(0.5, 1, 1001)[1:]
    S, T = np.meshgrid(s_r, np.linspace(C0f, 60, 6000))
    hi_max = (np.real(logchi(S + 1j * T)) / (S - 0.5)).max()
    S, T = np.meshgrid(s_r, np.linspace(1e-3, arcs.T_B, 3000))
    lo_min = np.real(logchi(S + 1j * T)).min()
    w('## 0. The factor chi and the constant C0')
    w()
    w(f'* C0 = {mp.nstr(C0, 15)} (theta\'(C0) = 0); theta(C0) = {mp.nstr(siegeltheta(C0), 10)}.')
    w(f'* d/dsigma log|chi(sigma+it)| = D(sigma,t) = log pi - Re psi((1-s)/2)/2 - Re psi(s/2)/2. '
      f'At t = C0: max over sigma in [0,1] (grid of 10^5) = {d.max():.1e} at sigma = {sg[np.argmax(d)]:.5f}; '
      f'D(0,C0) = {d[0]:.4f}; d^2D/dsigma^2(1/2,C0) = {d2:.4f}.')
    w(f'* Grid check, t in [C0,60], sigma in (1/2,1]: max of log|chi|/(sigma-1/2) = {hi_max:.2e} (< 0). '
      f't in (0,t_b], sigma in (1/2,1]: min of log|chi| = {lo_min:.1e} (>= 0; 0 only at the corner (1,t_b)).')
    w(f'* |chi(1+it)|^2 = (2 pi/t) coth(pi t/2) (Gamma reflection), so |chi(1+it)| = 1 at t_b = {arcs.T_B:.12f} '
      f'(= 2 pi + {arcs.T_B - 2 * np.pi:.3e}, about 2 pi + 4 pi e^(-2 pi^2)); the same t_b on sigma = 0.')
    w(f'* Off the line, |chi| = 1 exactly on two arcs from (1/2, C0) to (1, t_b) and to (0, t_b), '
      f'inside the band t_b <= t < C0 (width {C0f - arcs.T_B:.5f}); near the junction t = C0 - {arcs.KAPPA:.4f} (sigma-1/2)^2.')
    w()
    return C0f


def part1(Nmax=10000):
    rec_N = (0, 1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000)
    gam, track, signed, rec = task1.run(Nmax=Nmax, record=rec_N, verbose=False)
    w('## 1. Zeros of Z_N(1/2+it), 0 < t <= 60 (zeta has 13 zeros there)')
    w()
    w('Exact: Z_N(1/2+it) = 2|P_N(1/2+it)| e^{-i theta(t)} cos Phi_N(t), Phi_N = theta + arg P_N(1/2+it); '
      'zeros <=> Phi_N = pi/2 (mod pi). Grid step 0.0005, brentq refinement, spot checks with series_euler.symmetrised '
      '(|Z_N|/|P_N| < 3e-13 at the zeros).')
    w()
    w('| N | p_N | zeros in (0,C0) | zeros in [C0,60] | t-g1 | t-g2 | t-g3 | t-g5 | t-g10 | max_{n<=10} |t-g_n| | mean |')
    w('|---|---|---|---|---|---|---|---|---|---|---|')
    ps = primes_upto_count(Nmax)
    for N in rec_N:
        r = rec[N]
        sg = signed[N]
        e = r['err'] if r['err'] is not None else sg
        tag = '' if r['err'] is not None else ' (nearest)'
        w(f"| {N} | {ps[N - 1] if N else '-'} | {len(r['low'])} | {len(r['high'])} | "
          + ' | '.join(f'{e[k]:+.4f}' for k in (0, 1, 2, 4, 9))
          + f" | {np.abs(sg[:10]).max():.4f}{tag} | {np.abs(sg[:10]).mean():.4f} |")
    w()
    N_, lo, hi, m10, m13, mu = track.T
    i = int(np.argmin(m10[1:])) + 1
    j = np.nonzero(hi != len(gam))[0]
    w(f'* Low zeros: N <= 9 have exactly one zero in (0,C0) (t = {rec[1]["low"][0]:.4f} for N=1, {rec[5]["low"][0]:.4f} for N=5); '
      f'the count grows with N: {int(lo[100])} (N=100), {int(lo[1000])} (N=1000), {int(lo[Nmax])} (N={Nmax}). Reason for the first one: '
      'e^{i theta} Z_N(1/2) = 2 P_N(1/2) > 0 while zeta(1/2) < 0, so the model must change sign once more than Hardy Z before g1.')
    w(f'* Best max_{{n<=10}} error over N = 1..{Nmax}: {m10[i]:.4f} at N = {int(N_[i])}. '
      f'Medians of that error: N in [1,10): {np.median(m10[1:10]):.3f}; [10,100): {np.median(m10[10:100]):.3f}; '
      f'[100,1000): {np.median(m10[100:1000]):.3f}; [1000,{Nmax}]: {np.median(m10[1000:]):.3f}.')
    sc = [int(np.sum(np.diff(np.sign(signed[1:1001, n])) != 0)) for n in range(3)]
    w(f'* Adding primes one at a time the error of each zero oscillates in sign: sign changes of t_n(N) - g_n over '
      f'N = 1..1000: n=1: {sc[0]}, n=2: {sc[1]}, n=3: {sc[2]}.')
    if len(j):
        def extras(M):
            h = rec[M]['high']
            used = {int(np.argmin(np.abs(h - g))) for g in gam}
            return np.array([h[k] for k in range(len(h)) if k not in used])
        w(f'* Extra zeros above C0 first appear at N = {int(N_[j[0]])} (near t = 6.5); zeros in [C0,60]: {int(hi[2000])} at N=2000, '
          f'{int(hi[5000])} at N=5000, {int(hi[Nmax])} at N={Nmax}; the largest extra zero is at t = {extras(2000).max():.2f} '
          f'(N=2000), {extras(5000).max():.2f} (N=5000), {extras(Nmax).max():.2f} (N={Nmax}): the spurious low-lying zeros '
          'spread upward past g1.')
    w()
    return rec, signed


def part_arcs(Nmax=2000):
    ps = primes_upto_count(Nmax)
    t0 = time.time()
    r = np.array(arcs.scan_counts(Nmax, ps))
    N, l, rr, rc = r.T
    tot = l + rr
    none = N[tot == 0]
    w('## 2. Zeros of Z_N OFF the critical line (only possible on the two arcs, t_b <= t < C0)')
    w()
    w('Exact: Z_N(s) = P_N(s)(1 + chi(s) conj(P_N(s))/P_N(s)), so Z_N(s) = 0 <=> |chi(s)| = 1 and '
      'phi_N(s) = arg chi(s) - 2 arg P_N(s) = pi (mod 2 pi). Off the line this is a phase condition along the arcs.')
    w()
    w(f'* Scan N = 0..{Nmax} ({time.time() - t0:.0f} s): N with NO off-line zero: {", ".join(str(int(x)) for x in none)}.')
    w(f'* First N with an off-line zero: {int(N[tot > 0][0])}. Fraction of N in 1..{Nmax} with at least one: {(tot[1:] > 0).mean():.3f}; '
      f'max number on the arcs: {int(tot.max())}; mean for N in [1000,{Nmax}]: {tot[1000:].mean():.1f}. '
      f'Almost all lie on the left arc (sigma < 1/2): right-arc zeros total {int(rr.sum())}, first at N = '
      f'{int(N[rr > 0][0]) if rr.sum() else "-"}.')
    w()
    w('| N | off-line zeros | closest to 1/2: sigma | t | |Z_N|/|P_N| (mpmath, 40 digits) |')
    w('|---|---|---|---|---|')
    mp.dps = 40
    allp = [int(p) for p in ps]
    g = arcs.arc_grid()
    for M in (7, 8, 15, 50, 200, 1000, 2000):
        if M > Nmax:
            continue
        z = arcs.zeros_on_arcs(ps[:M], g)
        zz = min(z, key=lambda q: abs(q[1] - 0.5))
        s = mpc(zz[1], zz[2])
        val = fabs(se.symmetrised(s, M, primes=allp)) / fabs(se.partial_product(s, M, primes=allp))
        w(f'| {M} | {len(z)} | {zz[1]:.8f} | {zz[2]:.10f} | {mp.nstr(val, 2)} |')
    w()
    return r


def part2():
    out = task2.run(verbose=False)
    w('## 3. The user\'s series: Z_N(sigma_N + it), 0 < t <= 60')
    w()
    w('Exact: |Z_N(s)| = |P_N(s)| |1 + r e^{i phi}| >= |P_N(s)| |1 - r|, r = |chi(s)|, equality where phi = pi. '
      'For sigma_N != 1/2 and t >= C0, r != 1, so no zero. The only t where a zero with real part sigma_N could sit is the '
      'arc point t*(sigma_N) in [t_b, C0); the column "arc" gives |Z_N|/|P_N| = 2|cos(phi_N/2)| there (0 would mean a zero). '
      'm_n = min_t |Z_N(sigma_N+it)| near the n-th zero (attained at phi = pi, where it equals |P_N||1-r|; '
      'computed with 50-digit mpmath when |sigma_N - 1/2| < 1e-6).')
    w()
    for name, rows in out.items():
        w(f'**Series {name}**')
        w()
        w('| N | sigma_N | sigma_N - 1/2 | arc: t* | arc: |Z|/|P| | m_1 | m_5 | m_10 | m_1/|sigma_N-1/2| | m_10/|sigma_N-1/2| |')
        w('|---|---|---|---|---|---|---|---|---|---|')
        for row in rows:
            N = row['N']
            if name.startswith(('a', 'c')) and N not in (1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 25, 30):
                continue
            a = row['arc']
            arc_s = f'{a[0]:.6f} | {a[1]:.3f}' if a else '- | -'
            if 'mins' in row:
                ms = row['mins']
                u = abs(row['u'])
                m1, m5, m10 = ms[0][3], ms[4][3], ms[9][3]
                tail = f'{m1:.3e} | {m5:.3e} | {m10:.3e} | {m1 / u:.4f} | {m10 / u:.4f}'
            else:
                tail = 'sigma = 0: Euler factors have poles on this line (t = 2 pi m / log p) | | | |'
            w(f"| {N} | {row['sigma']:.12f} | {row['u']:+.3e} | {arc_s} | {tail} |")
        w()
    # limit constants: m_n/|u| -> |P_N(1/2+it_n)| * 2|theta'(t_n)|
    rows = out['a: sum 3^-k (left, fast)']
    last = rows[-1]
    w(f'* Check of the limit law (series a, N = {last["N"]}): m_n / (|sigma_N-1/2| |P_N(1/2+it_n)| 2|theta\'(t_n)|) for n = 1, 5, 10 = '
      + ', '.join(f'{_ratio(last, n):.6f}' for n in (1, 5, 10)) + '.')
    arcmin = min((row['arc'][1], nm, row['N']) for nm, rs in out.items() for row in rs if row['arc'])
    w(f'* Smallest arc value over all series and steps: {arcmin[0]:.4f} (series {arcmin[1][0]}, N = {arcmin[2]}): '
      'no zero at any finite step.')
    w()
    return out


def _ratio(row, n):
    """m_n / (|u| * |P_N(1/2 + i t_n)| * 2|theta'(t_n)|)."""
    mp.dps = 30
    N = row['N']
    ps = [int(p) for p in primes_upto_count(N)]
    tn = row['mins'][n - 1][1]
    P = fabs(se.partial_product(mpc(0.5, tn), N, primes=ps))
    th1 = abs(float(diff(siegeltheta, tn)))
    return row['mins'][n - 1][3] / (abs(row['u']) * float(P) * 2 * th1)


def part3():
    w('## 4. The analytic variant A_N(s) = P_N(s) + chi(s) P_N(1-s), 0 < sigma < 1, 0 < t < 40')
    w()
    w('A_N is holomorphic in the open strip, A_N(1-s) = chi(1-s) A_N(s), and A_N = Z_N on sigma = 1/2, so its zeros on '
      'the line are those of section 1 and off-line zeros come in pairs sigma <-> 1-sigma. Method: argument principle on '
      'every cell of a grid (step 0.005, sigma in [0.0025, 0.9975], t in [0,40]; sigma = 1/2 is a cell centre), Newton '
      'refinement (|A_N|/|P_N| < 1e-12 at every reported zero). Cells near the corners s = 0, 1 (poles of order N of '
      'P_N(s), P_N(1-s)) give spurious windings -1 and are discarded.')
    w()
    w('| N | zeros on the line | off-line zeros | of which 0.1 < sigma < 0.9 | off-line zero closest to 1/2 | lowest off-line t | unconfirmed cells |')
    w('|---|---|---|---|---|---|---|')
    for N in (0, 1, 2, 3, 4, 5, 6, 10, 20, 50, 100):
        zs, sus, tot = task3.zeros(N)
        good = [q for q in zs if q['newton_ok']]
        bad = [q for q in zs if not q['newton_ok'] and q['w'] > 0]
        on = [q for q in good if abs(q['z'].real - 0.5) < 1e-8]
        off = sorted([q for q in good if abs(q['z'].real - 0.5) >= 1e-8], key=lambda q: abs(q['z'].real - 0.5))
        deep = [q for q in off if 0.1 < q['z'].real < 0.9]
        cl = f"{off[0]['z'].real:.4f} + {off[0]['z'].imag:.4f}i" if off else '-'
        lt = f"{min(q['z'].imag for q in off):.3f}" if off else '-'
        w(f'| {N} | {len(on)} | {len(off)} | {len(deep)} | {cl} | {lt} | {len(bad)} |')
    w()
    w('Boundary check (argument principle on the rectangle [eps, 1-eps] x [0.1, 40], adaptive sampling):')
    w()
    from t3bnd_lib import boundary_count
    for N in (0, 1, 2, 3, 4, 5, 6):
        c = [boundary_count(N, e) for e in (1e-3, 1e-4)]
        w(f'* N = {N}: {c[0]:.3f} zeros (eps = 1e-3), {c[1]:.3f} (eps = 1e-4).')
    w()


if __name__ == '__main__':
    t0 = time.time()
    w('# O7, symmetrised variant: Z_N = P_N + chi P_N(conj s) and A_N = P_N + chi P_N(1-s) along the user\'s series')
    w()
    w('P_N = product of 1/(1-p^-s) over the first N primes (the user\'s factors 1+p^-s+p^-2s+..., closed form). '
      'chi(s) = pi^(s-1/2) Gamma((1-s)/2)/Gamma(s/2), zeta(s) = chi(s) zeta(1-s). Script: run.py (this directory). '
      'zeta zeros from data/zeros_1000.txt.')
    w()
    part_chi()
    part1()
    part_arcs()
    part2()
    part3()
    w(f'_Total runtime {time.time() - t0:.0f} s._')
    with open(os.path.join(HERE, 'results_tables.md'), 'w') as f:
        f.write('\n'.join(OUT) + '\n')
    with open(os.path.join(HERE, 'results.md'), 'w') as f:
        f.write(PROSE + '\n' + '\n'.join(OUT[2:]) + '\n')
