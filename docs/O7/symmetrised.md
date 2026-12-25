# O7, symmetrised variant: results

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

P_N = product of 1/(1-p^-s) over the first N primes (the user's factors 1+p^-s+p^-2s+..., closed form). chi(s) = pi^(s-1/2) Gamma((1-s)/2)/Gamma(s/2), zeta(s) = chi(s) zeta(1-s). Script: run.py (this directory). zeta zeros from /home/user/Riemann/data/zeros_1000.txt.

## 0. The factor chi and the constant C0

* C0 = 6.2898359888369 (theta'(C0) = 0); theta(C0) = -3.530972829.
* d/dsigma log|chi(sigma+it)| = D(sigma,t) = log pi - Re psi((1-s)/2)/2 - Re psi(s/2)/2. At t = C0: max over sigma in [0,1] (grid of 10^5) = 8.9e-16 at sigma = 0.50000; D(0,C0) = -0.0032; d^2D/dsigma^2(1/2,C0) = -0.0254.
* Grid check, t in [C0,60], sigma in (1/2,1]: max of log|chi|/(sigma-1/2) = -1.06e-09 (< 0). t in (0,t_b], sigma in (1/2,1]: min of log|chi| = 0.0e+00 (>= 0; 0 only at the corner (1,t_b)).
* |chi(1+it)|^2 = (2 pi/t) coth(pi t/2) (Gamma reflection), so |chi(1+it)| = 1 at t_b = 6.283185340798 (= 2 pi + 3.362e-08, about 2 pi + 4 pi e^(-2 pi^2)); the same t_b on sigma = 0.
* Off the line, |chi| = 1 exactly on two arcs from (1/2, C0) to (1, t_b) and to (0, t_b), inside the band t_b <= t < C0 (width 0.00665); near the junction t = C0 - 0.0266 (sigma-1/2)^2.

## 1. Zeros of Z_N(1/2+it), 0 < t <= 60 (zeta has 13 zeros there)

Exact: Z_N(1/2+it) = 2|P_N(1/2+it)| e^{-i theta(t)} cos Phi_N(t), Phi_N = theta + arg P_N(1/2+it); zeros <=> Phi_N = pi/2 (mod pi). Grid step 0.0005, brentq refinement, spot checks with series_euler.symmetrised (|Z_N|/|P_N| < 3e-13 at the zeros).

| N | p_N | zeros in (0,C0) | zeros in [C0,60] | t-g1 | t-g2 | t-g3 | t-g5 | t-g10 | max_{n<=10} |t-g_n| | mean |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | - | 1 | 13 | +0.3832 | -0.3680 | +0.4807 | +0.6887 | +0.4594 | 0.8405 | 0.5121 |
| 1 | 2 | 1 | 13 | +0.0056 | +0.2726 | -0.3248 | +0.2098 | +0.3778 | 0.4679 | 0.2306 |
| 2 | 3 | 1 | 13 | +0.0636 | -0.1226 | -0.0107 | -0.2193 | +0.0354 | 0.2809 | 0.1307 |
| 3 | 5 | 1 | 13 | -0.1020 | +0.0407 | +0.0929 | -0.0982 | -0.1823 | 0.2264 | 0.1217 |
| 5 | 11 | 1 | 13 | +0.0763 | +0.0881 | -0.0992 | +0.0424 | -0.1529 | 0.1529 | 0.0784 |
| 10 | 29 | 3 | 13 | -0.0183 | +0.0026 | +0.0355 | -0.0086 | -0.0374 | 0.1205 | 0.0357 |
| 20 | 71 | 3 | 13 | +0.0186 | +0.0233 | -0.0052 | -0.0134 | +0.0001 | 0.0365 | 0.0137 |
| 50 | 229 | 5 | 13 | +0.0148 | +0.0036 | -0.0136 | -0.0057 | -0.0491 | 0.0491 | 0.0199 |
| 100 | 541 | 11 | 13 | -0.0250 | -0.0284 | -0.0221 | -0.0223 | -0.0034 | 0.0284 | 0.0169 |
| 200 | 1223 | 19 | 13 | -0.0430 | +0.0011 | -0.0114 | +0.0068 | +0.0370 | 0.0430 | 0.0188 |
| 500 | 3571 | 37 | 13 | +0.0622 | +0.0384 | +0.0259 | -0.0187 | -0.0076 | 0.0622 | 0.0224 |
| 1000 | 7919 | 61 | 13 | -0.0607 | -0.0509 | -0.0007 | -0.0344 | -0.0208 | 0.0607 | 0.0284 |
| 2000 | 17389 | 87 | 27 | -0.0660 | +0.0204 | -0.0218 | -0.0212 | +0.0223 | 0.0660 (nearest) | 0.0245 |
| 5000 | 48611 | 141 | 61 | -0.0566 | -0.0914 | -0.0512 | +0.0356 | +0.0438 | 0.0914 (nearest) | 0.0417 |
| 10000 | 104729 | 212 | 94 | -0.0944 | +0.0225 | -0.0734 | +0.0384 | +0.0317 | 0.0944 (nearest) | 0.0453 |

* Low zeros: N <= 9 have exactly one zero in (0,C0) (t = 0.4292 for N=1, 0.1761 for N=5); the count grows with N: 11 (N=100), 61 (N=1000), 212 (N=10000). Reason for the first one: e^{i theta} Z_N(1/2) = 2 P_N(1/2) > 0 while zeta(1/2) < 0, so the model must change sign once more than Hardy Z before g1.
* Best max_{n<=10} error over N = 1..10000: 0.0128 at N = 104. Medians of that error: N in [1,10): 0.153; [10,100): 0.037; [100,1000): 0.046; [1000,10000]: 0.087.
* Adding primes one at a time the error of each zero oscillates in sign: sign changes of t_n(N) - g_n over N = 1..1000: n=1: 31, n=2: 39, n=3: 46.
* Extra zeros above C0 first appear at N = 1138 (near t = 6.5); zeros in [C0,60]: 27 at N=2000, 61 at N=5000, 94 at N=10000; the largest extra zero is at t = 8.39 (N=2000), 14.28 (N=5000), 17.40 (N=10000): the spurious low-lying zeros spread upward past g1.

## 2. Zeros of Z_N OFF the critical line (only possible on the two arcs, t_b <= t < C0)

Exact: Z_N(s) = P_N(s)(1 + chi(s) conj(P_N(s))/P_N(s)), so Z_N(s) = 0 <=> |chi(s)| = 1 and phi_N(s) = arg chi(s) - 2 arg P_N(s) = pi (mod 2 pi). Off the line this is a phase condition along the arcs.

* Scan N = 0..2000 (86 s): N with NO off-line zero: 0, 1, 2, 3, 4, 5, 6, 10, 11, 20, 21, 22, 23, 24, 25, 26, 27, 41, 65, 66, 91, 92, 93, 149, 150, 215, 216, 217, 345, 511.
* First N with an off-line zero: 7. Fraction of N in 1..2000 with at least one: 0.986; max number on the arcs: 75; mean for N in [1000,2000]: 37.6. Almost all lie on the left arc (sigma < 1/2): right-arc zeros total 267, first at N = 1440.

| N | off-line zeros | closest to 1/2: sigma | t | |Z_N|/|P_N| (mpmath, 40 digits) |
|---|---|---|---|---|
| 7 | 1 | 0.00764743 | 6.2833871626 | 1.8e-14 |
| 8 | 1 | 0.11383505 | 6.2858683980 | 1.4e-13 |
| 15 | 1 | 0.19850820 | 6.2874173823 | 1.5e-13 |
| 50 | 2 | 0.21464272 | 6.2876692953 | 5.4e-14 |
| 200 | 7 | 0.34883992 | 6.2892279560 | 5.7e-13 |
| 1000 | 66 | 0.49950567 | 6.2898359823 | 1.3e-14 |
| 2000 | 9 | 0.37757346 | 6.2894371399 | 1.2e-11 |

## 3. The user's series: Z_N(sigma_N + it), 0 < t <= 60

Exact: |Z_N(s)| = |P_N(s)| |1 + r e^{i phi}| >= |P_N(s)| |1 - r|, r = |chi(s)|, equality where phi = pi. For sigma_N != 1/2 and t >= C0, r != 1, so no zero. The only t where a zero with real part sigma_N could sit is the arc point t*(sigma_N) in [t_b, C0); the column "arc" gives |Z_N|/|P_N| = 2|cos(phi_N/2)| there (0 would mean a zero). m_n = min_t |Z_N(sigma_N+it)| near the n-th zero (attained at phi = pi, where it equals |P_N||1-r|; computed with 50-digit mpmath when |sigma_N - 1/2| < 1e-6).

**Series a: sum 3^-k (left, fast)**

| N | sigma_N | sigma_N - 1/2 | arc: t* | arc: |Z|/|P| | m_1 | m_5 | m_10 | m_1/|sigma_N-1/2| | m_10/|sigma_N-1/2| |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.333333333333 | -1.667e-01 | 6.289097 | 1.981 | 8.193e-02 | 2.005e-01 | 2.318e-01 | 0.4916 | 1.3907 |
| 2 | 0.444444444444 | -5.556e-02 | 6.289754 | 1.748 | 1.692e-02 | 4.581e-02 | 5.382e-02 | 0.3046 | 0.9687 |
| 3 | 0.481481481481 | -1.852e-02 | 6.289827 | 1.931 | 3.990e-03 | 1.161e-02 | 1.350e-02 | 0.2154 | 0.7293 |
| 4 | 0.493827160494 | -6.173e-03 | 6.289835 | 1.995 | 1.068e-03 | 4.204e-03 | 3.707e-03 | 0.1731 | 0.6005 |
| 5 | 0.497942386831 | -2.058e-03 | 6.289836 | 1.956 | 2.828e-04 | 1.112e-03 | 1.640e-03 | 0.1374 | 0.7973 |
| 6 | 0.499314128944 | -6.859e-04 | 6.289836 | 1.986 | 9.366e-05 | 2.918e-04 | 5.476e-04 | 0.1366 | 0.7984 |
| 8 | 0.499923792105 | -7.621e-05 | 6.289836 | 1.956 | 7.537e-06 | 3.071e-05 | 4.314e-05 | 0.0989 | 0.5661 |
| 10 | 0.499991532456 | -8.468e-06 | 6.289836 | 1.992 | 8.918e-07 | 2.534e-06 | 4.785e-06 | 0.1053 | 0.5651 |
| 15 | 0.499999965154 | -3.485e-08 | 6.289836 | 1.863 | 2.886e-09 | 1.282e-08 | 1.441e-08 | 0.0828 | 0.4136 |
| 20 | 0.499999999857 | -1.434e-10 | 6.289836 | 2.000 | 1.153e-11 | 4.807e-11 | 4.358e-11 | 0.0804 | 0.3039 |
| 25 | 0.499999999999 | -5.901e-13 | 6.289836 | 1.963 | 5.510e-14 | 2.069e-13 | 1.908e-13 | 0.0934 | 0.3234 |
| 30 | 0.500000000000 | -2.428e-15 | 6.289836 | 1.958 | 1.520e-16 | 7.337e-16 | 7.450e-16 | 0.0626 | 0.3068 |

**Series b: 1/2 - 1/(2 sqrt N) (left, slow)**

| N | sigma_N | sigma_N - 1/2 | arc: t* | arc: |Z|/|P| | m_1 | m_5 | m_10 | m_1/|sigma_N-1/2| | m_10/|sigma_N-1/2| |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.000000000000 | -5.000e-01 | 6.283185 | 1.957 | sigma = 0: Euler factors have poles on this line (t = 2 pi m / log p) | | | | |
| 2 | 0.146446609407 | -3.536e-01 | 6.286510 | 1.340 | 9.687e-02 | 2.892e-01 | 3.744e-01 | 0.2740 | 1.0590 |
| 3 | 0.211324865405 | -2.887e-01 | 6.287619 | 1.789 | 4.829e-02 | 1.607e-01 | 1.901e-01 | 0.1673 | 0.6587 |
| 4 | 0.250000000000 | -2.500e-01 | 6.288173 | 2.000 | 3.034e-02 | 1.458e-01 | 1.248e-01 | 0.1213 | 0.4994 |
| 5 | 0.276393202250 | -2.236e-01 | 6.288506 | 1.955 | 1.936e-02 | 9.306e-02 | 1.497e-01 | 0.0866 | 0.6693 |
| 10 | 0.341886116992 | -1.581e-01 | 6.289171 | 1.998 | 1.056e-02 | 2.846e-02 | 7.260e-02 | 0.0668 | 0.4591 |
| 20 | 0.388196601125 | -1.118e-01 | 6.289503 | 1.999 | 5.544e-03 | 2.835e-02 | 2.135e-02 | 0.0496 | 0.1910 |
| 50 | 0.429289321881 | -7.071e-02 | 6.289703 | 1.745 | 4.343e-03 | 1.100e-02 | 2.001e-02 | 0.0614 | 0.2830 |
| 100 | 0.450000000000 | -5.000e-02 | 6.289769 | 1.934 | 2.882e-03 | 8.211e-03 | 1.132e-02 | 0.0576 | 0.2264 |
| 200 | 0.464644660941 | -3.536e-02 | 6.289803 | 1.535 | 1.287e-03 | 6.457e-03 | 7.705e-03 | 0.0364 | 0.2179 |
| 500 | 0.477639320225 | -2.236e-02 | 6.289823 | 1.834 | 9.299e-04 | 2.295e-03 | 3.013e-03 | 0.0416 | 0.1347 |
| 1000 | 0.484188611699 | -1.581e-02 | 6.289829 | 0.466 | 1.013e-03 | 2.178e-03 | 3.060e-03 | 0.0640 | 0.1936 |

**Series c: 1/X_N, X_N = 1+1/2+..+2^(1-N) (right, fast)**

| N | sigma_N | sigma_N - 1/2 | arc: t* | arc: |Z|/|P| | m_1 | m_5 | m_10 | m_1/|sigma_N-1/2| | m_10/|sigma_N-1/2| |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 1.000000000000 | +5.000e-01 | 6.283185 | 2.000 | 2.275e-01 | 4.266e-01 | 4.329e-01 | 0.4549 | 0.8659 |
| 2 | 0.666666666667 | +1.667e-01 | 6.289097 | 1.864 | 5.385e-02 | 1.359e-01 | 1.494e-01 | 0.3231 | 0.8966 |
| 3 | 0.571428571429 | +7.143e-02 | 6.289700 | 1.949 | 1.648e-02 | 4.594e-02 | 5.312e-02 | 0.2308 | 0.7437 |
| 4 | 0.533333333333 | +3.333e-02 | 6.289806 | 1.995 | 6.048e-03 | 2.300e-02 | 2.043e-02 | 0.1814 | 0.6128 |
| 5 | 0.516129032258 | +1.613e-02 | 6.289829 | 1.958 | 2.287e-03 | 8.846e-03 | 1.289e-02 | 0.1418 | 0.7991 |
| 6 | 0.507936507937 | +7.937e-03 | 6.289834 | 1.986 | 1.102e-03 | 3.417e-03 | 6.323e-03 | 0.1388 | 0.7967 |
| 8 | 0.501960784314 | +1.961e-03 | 6.289836 | 1.957 | 1.950e-04 | 7.928e-04 | 1.112e-03 | 0.0995 | 0.5670 |
| 10 | 0.500488758553 | +4.888e-04 | 6.289836 | 1.992 | 5.154e-05 | 1.465e-04 | 2.763e-04 | 0.1054 | 0.5653 |
| 15 | 0.500015259255 | +1.526e-05 | 6.289836 | 1.863 | 1.264e-06 | 5.615e-06 | 6.311e-06 | 0.0828 | 0.4136 |
| 20 | 0.500000476838 | +4.768e-07 | 6.289836 | 2.000 | 3.833e-08 | 1.599e-07 | 1.449e-07 | 0.0804 | 0.3039 |
| 25 | 0.500000014901 | +1.490e-08 | 6.289836 | 1.963 | 1.391e-09 | 5.225e-09 | 4.819e-09 | 0.0934 | 0.3234 |
| 30 | 0.500000000466 | +4.657e-10 | 6.289836 | 1.958 | 2.915e-11 | 1.407e-10 | 1.429e-10 | 0.0626 | 0.3068 |

**Series d: 1/X_N, X_N = 2 - 1/N (right, slow)**

| N | sigma_N | sigma_N - 1/2 | arc: t* | arc: |Z|/|P| | m_1 | m_5 | m_10 | m_1/|sigma_N-1/2| | m_10/|sigma_N-1/2| |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 1.000000000000 | +5.000e-01 | 6.283185 | 2.000 | 2.275e-01 | 4.266e-01 | 4.329e-01 | 0.4549 | 0.8659 |
| 2 | 0.666666666667 | +1.667e-01 | 6.289097 | 1.864 | 5.385e-02 | 1.359e-01 | 1.494e-01 | 0.3231 | 0.8966 |
| 3 | 0.600000000000 | +1.000e-01 | 6.289570 | 1.953 | 2.355e-02 | 6.474e-02 | 7.473e-02 | 0.2355 | 0.7473 |
| 4 | 0.571428571429 | +7.143e-02 | 6.289700 | 1.995 | 1.353e-02 | 4.977e-02 | 4.454e-02 | 0.1894 | 0.6236 |
| 5 | 0.555555555556 | +5.556e-02 | 6.289754 | 1.960 | 8.408e-03 | 3.136e-02 | 4.448e-02 | 0.1513 | 0.8007 |
| 10 | 0.526315789474 | +2.632e-02 | 6.289818 | 1.991 | 2.957e-03 | 8.392e-03 | 1.522e-02 | 0.1124 | 0.5784 |
| 20 | 0.512820512821 | +1.282e-02 | 6.289832 | 2.000 | 1.079e-03 | 4.414e-03 | 4.061e-03 | 0.0842 | 0.3168 |
| 50 | 0.505050505051 | +5.051e-03 | 6.289835 | 1.879 | 4.150e-04 | 1.132e-03 | 1.793e-03 | 0.0822 | 0.3550 |
| 100 | 0.502512562814 | +2.513e-03 | 6.289836 | 1.966 | 1.821e-04 | 5.341e-04 | 7.051e-04 | 0.0725 | 0.2806 |
| 200 | 0.501253132832 | +1.253e-03 | 6.289836 | 1.721 | 6.008e-05 | 2.706e-04 | 3.260e-04 | 0.0479 | 0.2601 |
| 500 | 0.500500500501 | +5.005e-04 | 6.289836 | 1.884 | 2.481e-05 | 6.307e-05 | 8.169e-05 | 0.0496 | 0.1632 |
| 1000 | 0.500250125063 | +2.501e-04 | 6.289836 | 0.021 | 1.743e-05 | 3.870e-05 | 5.323e-05 | 0.0697 | 0.2128 |

* Check of the limit law (series a, N = 30): m_n / (|sigma_N-1/2| |P_N(1/2+it_n)| 2|theta'(t_n)|) for n = 1, 5, 10 = 1.000000, 1.000000, 1.000000.
* Smallest arc value over all series and steps: 0.0213 (series d, N = 1000): no zero at any finite step.

## 4. The analytic variant A_N(s) = P_N(s) + chi(s) P_N(1-s), 0 < sigma < 1, 0 < t < 40

A_N is holomorphic in the open strip, A_N(1-s) = chi(1-s) A_N(s), and A_N = Z_N on sigma = 1/2, so its zeros on the line are those of section 1 and off-line zeros come in pairs sigma <-> 1-sigma. Method: argument principle on every cell of a grid (step 0.005, sigma in [0.0025, 0.9975], t in [0,40]; sigma = 1/2 is a cell centre), Newton refinement (|A_N|/|P_N| < 1e-12 at every reported zero). Cells near the corners s = 0, 1 (poles of order N of P_N(s), P_N(1-s)) give spurious windings -1 and are discarded.

| N | zeros on the line | off-line zeros | of which 0.1 < sigma < 0.9 | off-line zero closest to 1/2 | lowest off-line t | unconfirmed cells |
|---|---|---|---|---|---|---|
| 0 | 7 | 0 | 0 | - | - | 0 |
| 1 | 7 | 0 | 0 | - | - | 0 |
| 2 | 7 | 0 | 0 | - | - | 0 |
| 3 | 7 | 0 | 0 | - | - | 0 |
| 4 | 7 | 0 | 0 | - | - | 0 |
| 5 | 7 | 10 | 0 | 0.9567 + 20.9361i | 15.421 | 0 |
| 6 | 7 | 18 | 0 | 0.9024 + 0.7894i | 0.789 | 1 |
| 10 | 9 | 52 | 2 | 0.1384 + 1.7833i | 1.783 | 2 |
| 20 | 9 | 153 | 10 | 0.3461 + 1.3823i | 0.397 | 5 |
| 50 | 11 | 328 | 58 | 0.4796 + 0.3905i | 0.287 | 17 |
| 100 | 17 | 513 | 130 | 0.4281 + 2.4656i | 0.227 | 54 |

Boundary check (argument principle on the rectangle [eps, 1-eps] x [0.1, 40], adaptive sampling):

* N = 0: 7.000 zeros (eps = 1e-3), 7.000 (eps = 1e-4).
* N = 1: 7.000 zeros (eps = 1e-3), 7.000 (eps = 1e-4).
* N = 2: 7.000 zeros (eps = 1e-3), 7.000 (eps = 1e-4).
* N = 3: 7.000 zeros (eps = 1e-3), 7.000 (eps = 1e-4).
* N = 4: 7.000 zeros (eps = 1e-3), 7.000 (eps = 1e-4).
* N = 5: 17.000 zeros (eps = 1e-3), 17.000 (eps = 1e-4).
* N = 6: 25.000 zeros (eps = 1e-3), 25.000 (eps = 1e-4).

_Total runtime 200 s._
