# O7 sub-experiment: non-monotone series, series through s <= 0, adversarial real exponents

Script: `run.py` (about 30 s). Full raw tables: `results_tables.md` (same folder).
Readings: closed form 1/(1-p^-s); truncated 1+p^-s+...+p^-Ks (K = 1, 2, 3, 5).

## Verdict

No real choice of s_N (oscillating, passing through 0 and below it, or picked adversarially) makes
P_N(s_N) = 0 at any step, under either reading. Along every sequence with s_N -> 1/2, P_N(s_N) -> +infinity.
That is proved below and agrees with every number computed. The only sign changes are in the closed form.
They come from the pole of order N at s = 0, or from a negative factor 1/(1-p^-s) when s < 0 (where the
geometric series diverges). None comes from a zero. The truncated reading is > 1 at every real s.

## Series tried (s_N -> 1/2 in all cases)

| id | series | behaviour of s_N |
|---|---|---|
| A | 2/3 - 2/9 + 2/27 - ... | oscillates around 1/2 |
| B | (3/2) sum (-1)^(k+1)/2^k | oscillates (0.75, 0.375, 0.5625, ...) |
| C | (2/pi)(1 - 1/3 + 1/5 - ...) | slow Leibniz oscillation |
| D | alternating harmonic / (2 ln 2) | slow oscillation |
| E | 0.95 (-0.9)^k | big swings (0.95, 0.095, 0.86, ...) |
| F | -1, +1, 1/4, 1/8, ... | s_1 = -1, s_2 = 0 exactly (pole), then up to 1/2 |
| G | s_N = 1/2 + 2(-0.8)^N | crosses 0 five times (negative at N = 1, 3, 5) |
| H | -3 + 3.5(1/2 + 1/4 + ...) | -3, -1.25, -0.375, then > 0 |
| I | 1/X_N, X = 3 - 3/2 + 3/4 - ... = 2 | oscillates |
| J | 1/X_N, X_N = 2 + 3(-0.8)^N | s_1 = -2.5, then oscillates |

Over N = 1..30, the smallest |P_N(s_N)| was 2.07 to 4.85 for the series that stay positive (A to E, I). The
truncated K=3 value was never <= 0 for any series. Smaller closed-form values (0.14 for H, 0.21 for J, 0.87 for
G) occur only at steps where s_N < 0.

## s_N and P_N(s_N), N = 1..15 (abridged; full table in results_tables.md)

A (oscillating):

| N | s_N | closed | K=1 | K=3 |
|---|---|---|---|---|
| 1 | 0.666667 | 2.7024 | 1.6300 | 2.2768 |
| 2 | 0.444444 | 9.7633 | 2.7995 | 5.9351 |
| 3 | 0.518519 | 13.477 | 3.8128 | 8.8964 |
| 5 | 0.502058 | 33.175 | 6.9563 | 20.711 |
| 10 | 0.4999915 | 123.73 | 19.542 | 75.764 |
| 15 | 0.50000003 | 295.46 | 40.981 | 180.31 |

G (crosses 0):

| N | s_N | closed | K=1 | K=3 |
|---|---|---|---|---|
| 1 | -1.1 | -0.87447 | 3.1435 | 17.587 |
| 2 | 1.78 | 1.6433 | 1.4739 | 1.6308 |
| 3 | -0.524 | -2.2156 | 22.516 | 1840.5 |
| 4 | 1.3192 | 2.6830 | 2.0852 | 2.6052 |
| 5 | -0.15536 | -1043.98 | 60.878 | 7646.2 |
| 6 | 1.024288 | 4.9222 | 3.1164 | 4.5750 |
| 7 | 0.080570 | 1.84e6 (near the pole at 0) | 77.137 | 3753.2 |
| 10 | 0.714748 | 21.471 | 8.0773 | 17.424 |
| 15 | 0.429631 | 946.50 | 72.798 | 476.18 |

F (hits s = 0): N=1, s=-1: closed -1, K=1 3, K=3 15. N=2, s=0: closed POLE, K=1 4, K=3 16.
N=3, s=0.25: 79.0 / 5.41 / 21.1. N=15: 295.7 / 41.0 / 180.5.

H: N=1, s=-3: closed -1/7. N=2: +0.246. N=3: -7.98. N=4, s=0.0625: +32435. Truncated K=3: 15, 1846, 623, 158.

## Sign changes (closed form) and their cause

sign P_N(s) is +1 for s > 0 and (-1)^N for s < 0. At s = 0 there is a pole of order N. P_N(s) is never 0.
- G, N=2/4/6: s crosses 0 through a pole of odd order 1/3/5. N=3/5: the pole crossing has even order (no
  flip); the flip comes from the new factor, which is negative because s_N < 0.
- H, N=2,3: new factor negative because s_N < 0. N=4: s crosses the pole of order 3.
- F: N=2 is the pole itself (value infinite); the sign changes from - to + across it.
- J, N=2: crosses the pole of order 1.

There are no zero crossings, and the truncated reading has no sign changes at all.

## Adversarial search over real s (N = 1..20)

scipy bounded minimisation on mpmath (50-digit) objectives, cross-checked on a 24001-point grid. All 120 runs
stopped at the edge of the search box, and the grid check of monotonicity passed.

| reading | inf over real s of abs P_N | attained? | where it is approached |
|---|---|---|---|
| closed, s < 0 | 0 | no | s -> -inf (log10 abs P_20 = -1604.8 at s=-60 and -16048 at s=-600) |
| closed, s > 0 | 1 | no | s -> +inf (P - 1 = 8.7e-19 at s = 60) |
| truncated K = 1, 2, 3, 5 | 1 | no | s -> +inf |

Forced near 1/2, the minimum over [1/2-d, 1/2+d] is always at the right end, s = 1/2+d. For N=20:
P_20(0.75) = 30.9, P_20(0.6) = 133.6, P_20(0.51) = 491.4, P_20(0.5) = 583.7 (K=3: 355.8).
Along 1/2+1/log(N+2) and 1/2+(-1)^N/sqrt(N), log P_N keeps growing: 15.7 and 32.1 at N = 2000, both above the
proved lower bound in Theorem 3.

## Proofs (all checked numerically in run.py)

**Theorem 1 (closed form).** If p^-s != 1 for every p <= p_N, then P_N(s) is a finite product of reciprocals of
finite nonzero numbers, so it is not 0, for any complex s. The poles are at s = 2 pi i m / log p, all on
Re s = 0; on the real axis the only pole is s = 0, of order N. For real s > 0 every factor lies in (1, inf),
so P_N > 1, P_N decreases strictly, and P_N -> 1. For real s < 0 every factor lies in (-inf, 0), so the sign
is (-1)^N, abs P_N increases strictly on (-inf, 0), and abs P_N -> 0 only as s -> -inf.

**Theorem 2 (truncated, any K).** For real s, x = p^-s > 0, so every factor is > 1, P_N > 1, and P_N decreases
strictly to 1. For complex s, (1-x^(K+1))/(1-x) = 0 forces x to be a root of unity other than 1, so abs x = 1
and Re s = 0. The zeros are exactly s = 2 pi i (m + j/(K+1)) / log p with j = 1..K; abs value at such a point
was about 1e-30. For sigma = Re s > 0, abs(factor) >= (1 - p^(-(K+1)sigma)) / (1 + p^(-sigma)).

**Theorem 3 (any real s_N -> 1/2).** On s in [0,1], -log(1-x) >= x and log(1+x+...) >= x log 2. So
log P_N(s_N) >= log 2 * sum_{k<=N} p_k^(-s_N) >= log 2 * N p_N^(-s_N). This tends to infinity once s_N <= 3/4,
using p_N <= 2N log N. Hence P_N(s_N) -> +inf under both readings, and no tail of any such series can give zeros.

**Remark.** abs(1/(1-x)) <= 1/(1-abs x) and abs(1+x+...+x^K) <= 1+abs x+...+abs x^K, with equality iff x > 0.
So on each vertical line, abs P_N is LARGEST at the real point (checked: max over t <= 60 of abs P_N(1/2+it)
is 46.49, versus P_6(1/2) = 46.54). The real axis is the worst place to look for zeros. Small values exist
only off the axis: min abs P_6 on Re s = 1/2 is 0.167 near t = 14.03, against the proved bound 0.112.

## Surprises and side remarks

- zeta(1/2) = -1.4604 is negative, while P_N(s) > 0 for every real s > 0. The products cannot approach the
  continued zeta value; they diverge.
- Symmetrised Z_N = P_N + chi P_N (harness `symmetrised`): for real s, Z_N(s) = P_N(s)(1 + chi(s)). So Z_N
  DOES have a real zero for every N, at the same points chi(s) = -1, which do not depend on N or on the series.
  They are s = 17.406, 18.921, 21.007, 22.999, ... and their mirrors 1-s = -16.406, -17.921, ...
  A scan found none in [-16.4, 17.4]. Z_N(1/2) = 2 P_N(1/2) > 0.
