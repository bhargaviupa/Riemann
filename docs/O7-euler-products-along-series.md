# O7. Partial Euler products evaluated along a series that converges to ½

**Status.** EXPLORATORY experiment proposed in this project. It is mostly elementary facts plus
numerics. Nothing here is a proof of anything new or progress toward RH. Code: `src/series_euler.py`
(shared harness, tested in `tests/test_series_euler.py`) and one script per part in `src/o7/*/run.py`.
Parts O7.2–O7.5 were run by separate subagents. Their full reports are in `docs/O7/*.md`: they were
checked here for their headline numbers, not line by line.

## O7.0 The question

Step N multiplies the Euler factors of the first N primes and evaluates them at an exponent taken from a
series:

  P_N(s) = ∏_{k≤N} (1 + p_k^{−s} + p_k^{−2s} + …) = ∏_{k≤N} 1/(1 − p_k^{−s}),  s = s_N,

where s_N is the N-th partial sum of a series converging to ½. Example: 1/3 + 1/9 + 1/27 + … gives
s = 1/3, 4/9, 13/27, … Alternatively, if the partial sums X_N tend to 2, take s_N = 1/X_N. The
proposal was that some series makes P_N vanish at every step. Two readings were tested:

* **real:** s = s_N;
* **complex** (the intended one): s = s_N + it with t free. Step 1 is (1 + 2^{−(1/3+it)} + 2^{−2(1/3+it)} + …),
  step 2 is the product of the brackets for 2 and 3 at 4/9 + it, step 3 the brackets for 2, 3, 5 at 13/27 + it,
  and so on.

## O7.1 Why no series makes P_N vanish (proved)

**Lemma.** Let σ = Re s > 0 and x = p^{−s}, so |x| = p^{−σ} < 1. Then
1/(1 + p^{−σ}) ≤ |1 + x + x² + …| ≤ 1/(1 − p^{−σ}). Hence, for every t,

  |P_N(σ + it)| ≥ ∏_{k≤N} 1/(1 + p_k^{−σ}) > 0.

* For σ ≤ 0 the brackets diverge. The closed form 1/(1 − x) is still never 0; it has poles on Re s = 0.
* A bracket cut off after K terms, 1 + x + … + x^K = (1 − x^{K+1})/(1 − x), vanishes only when x is a
  (K+1)-th root of unity other than 1. That forces Re s = 0.
* For real s > 0 every bracket exceeds 1, so P_N(s) ≥ 1 + Σ_{k≤N} p_k^{−s}.
* If limsup s_N < 1, then P_N(s_N) → ∞, because log P_N(s_N) ≥ log 2 · Σ_{k≤N} p_k^{−σ} for any fixed
  σ < 1 above the s_N.

The series therefore only chooses σ, and no σ works. By Kronecker's theorem the lower bound is the exact
infimum over t ∈ ℝ. It is not attained for N ≥ 2, and it tends to 0 as N → ∞ whenever σ ≤ 1. Zero can only
be approached in a limit.

## O7.2 Real exponent (reports `O7/monotone.md`, `O7/oscillating.md`)

Thirteen monotone series were tested (1/3^k, 1/2^{k+1}, Σ1/(2k(k+1)), Σ3/(π²k²), slow and very slow ones,
and four of the form 1/X_N with X_N → 2), plus ten oscillating series, including ones whose partial sums
cross 0. Every value under both readings (closed form, and truncated with K = 1, 2, 5) was real and > 1 for
s_N > 0.

| N | 1/3^k | Σ1/(2k(k+1)) | 1/X_N, X = 1+½+¼+… | fixed s = ½ |
|---|---|---|---|---|
| 1 | 4.847 | 6.285 | 2.000 | 3.414 |
| 2 | 9.763 | 15.81 | 5.204 | 8.078 |
| 3 | 15.91 | 28.55 | 10.91 | 14.61 |
| 10 | 123.7 | 212.7 | 123.05 | 123.72 |
| 20 | 583.7 | 903.5 | 583.71 | 583.71 |

* **Growth.** log P_N(½) is 28.5 at N = 10³, 73.2 at N = 10⁴ and 558 at N = 10⁶, close to Li(√p_N).
* **The series matters only through its tail** δ_N = s_N − ½, to first order via
  log P_N(s_N) ≈ log P_N(½) − 2δ_N√p_N. The series 1/3^k cannot be told apart from s = ½ after about 15
  primes.
* **Renormalised, ζ comes back.** P_N(½)·e^{−Li(√p_N)} → √2·|ζ(½)| ≈ 2.065 (2.021 at N = 10⁶). The √2 comes
  from the prime squares; compare K. Conrad, *Partial Euler products on the critical line* (cited from
  memory). The zeros appear only in the fluctuation left over. The product never sees the sign of ζ(½) = −1.46.
* **Sign changes** happen only when s_N ≤ 0 and are poles, not zeros. For real s < 0 the closed form has sign
  (−1)^N; s = 0 is a pole of order N.
* **Adversarial choice of s at each step:** inf over real s of |P_N(s)| is 0, approached only as s → −∞,
  where the brackets diverge. On s > 0 the infimum is 1. Forced near ½, the minimum is P_20 ≈ 584.

## O7.3 Complex exponent s = s_N + it (report `O7/complex.md`, scripts `src/o7/minloc`, `src/series_euler.py`)

The example 1/3 + 1/9 + … with t scanned over (0, 60]:

| step N | s_N | t at min | min_t \|P_N\| | floor ∏1/(1+p^{−σ}) |
|---|---|---|---|---|
| 1 | 1/3 | π/log 2 (mod 2π/log 2) | 0.5575 | 0.5575 |
| 2 | 4/9 | 31.53 | 0.3583 | 0.3572 |
| 3 | 13/27 | 13.84 | 0.2617 | 0.2510 |
| 5 | 0.4979 | 14.24 | 0.1681 | 0.1424 |
| 10 | 0.499992 | 14.08 | 0.1297 | 0.0512 |

From N = 3 the deepest dip sits next to γ₁ = 14.1347. Over t ≤ 60 the local minima of |P_N| lie closer to
the zeta ordinates than chance would give. Checked against the first 1000 zeros (t up to 1419), the share of
zeros where |P_N| is below its median over random t is 0.78 at N = 10, 0.98 at N = 100 and 1.00 at N = 500,
for σ = ½ (KS p-values below 1e−45). The same holds at σ = 0.6 and 0.75, so it is not specific to the
critical line: P_N tracks ζ on every line.

**The dip at γ₁ converges once the pole of ζ is removed.** The product also carries a term
−E₁((s − 1) log p_N), which comes from the pole at s = 1 and grows like √p_N/(|s − 1| log p_N). It makes the
raw minimum near 14.13 jitter by about ±0.2. With log|P_N| + Re E₁((s − 1) log p_N):

| N | p_N | t at min (raw) | t at min (pole removed) | depth (pole removed) | e^{−γ}\|ζ′(ρ₁)\|/log p_N |
|---|---|---|---|---|---|
| 10 | 29 | 14.077 | 13.992 | 0.1319 | 0.1323 |
| 100 | 541 | 14.060 | 14.138 | 0.0722 | 0.0708 |
| 1000 | 7919 | 13.942 | 14.1362 | 0.0509 | 0.0496 |
| 10⁴ | 104729 | 14.018 | 14.1332 | 0.0391 | 0.0385 |
| 5·10⁴ | 611953 | 14.036 | 14.13466 | 0.0342 | 0.0334 |
| 10⁵ | 1299709 | 14.166 | 14.1357 | 0.0315 | 0.0316 |

The depth matches e^{−γ}|ζ′(ρ₁)|/log p_N = 0.4453/log p_N to within 3% over the whole range.

*Heuristic.* log P_X(s) ≈ log ζ(s) − E₁((s − 1) log X) + Σ_ρ E₁((s − ρ) log X), and
E₁(z) ≈ −γ − log z for small z. The term of ρ₁ cancels the factor (s − ρ₁)ζ′(ρ₁) and leaves
e^{−γ}ζ′(ρ₁)/log X. This is the shape of the hybrid Euler–Hadamard product of Gonek, Hughes and Keating
(cited from memory); whether this exact statement is in the literature was not checked. So the dip reaches
0 only as N → ∞, and slowly: going below 0.01 needs p_N ≈ 10¹⁹.

## O7.4 Searching for series that make the minimum small (script `src/o7/search`, snapshot `O7/series-search.txt`)

Smallest min_t |P_N(s_N + it)| over t ∈ (0, 100]:

| series (all → ½) | N = 10 | N = 20 | N = 30 | s_30 |
|---|---|---|---|---|
| 1/3 + 1/9 + … | 0.130 | 0.099 | 0.077 | 0.5 |
| alternating 2/3 − 2/9 + 2/27 − … | 0.130 | 0.099 | 0.077 | 0.5 |
| alternating harmonic/(2 ln 2) | 0.117 | 0.092 | 0.073 | 0.488 |
| geometric with ratio −0.99 (swings between ≈0 and ≈1) | 0.0104 | 2.7e−4 | 2.0e−5 | 0.130 |
| starts at 0.001, creeps up like 1/√N | 0.0064 | 2.5e−5 | 7.8e−8 | 0.008 |

* **Small swings** around ½ change nothing after about 10 steps.
* **Very small values** come only from keeping s_N near 0, where every bracket can drop to about ½. A free
  search over s ∈ [0.001, 1] at each step chooses s = 0.001 every time.
* **No series reached 0.** Every value stays above the floor of O7.1.

## O7.5 Changing the product so that zeros exist

**Catalogue** (report `O7/catalogue.md`). Small modifications that do vanish, each with a series built so
that every partial sum is an exact zero:

| object | where its zeros are | real zero at ½ at every step? | related to ζ's zeros? |
|---|---|---|---|
| brackets cut after K terms; ∏(1 − p^{−s}) | Re s = 0 | no | no; a lattice from single primes |
| ∏(1 − p^{½−s}) | ½ + 2πim/log p | yes, forced by single factors | no; this is 1/ζ(s − ½), limit −2 |
| P_N(s) − χ(s)P_N(1 − s) | ½, and many more on and off the line | yes, forced by χ(½) = 1 | no; ζ − χζ(1 − s) ≡ 0 |
| (1 − 2^{1−2s})P_N(2s) | ½ + iπm/log 2 | yes | no; limit log 2 |
| χ(s)P_N(1 − s) | 0, −2, −4, … | no | the trivial zeros only, from χ |

A zero at every step does not have to survive the limit, and ζ(½) ≠ 0. The genuine version of a real
central zero belongs to L-functions with root number −1. For the elliptic curve 37a1 (rank 1), the
partial Euler products at the centre decay like C/log x: C = 0.1214 measured, against 0.1215 from Goldfeld's
theorem (cited from memory; the constant was computed by the subagent).

**Symmetrised sharp product** Z_N(s) = P_N(s) + χ(s)P_N(s̄) (report `O7/symmetrised.md`). P_N never vanishes
and |P_N(s̄)| = |P_N(s)|, so a zero needs |χ(s)| = 1. In the strip that forces σ = ½ once
t ≥ C₀ = 6.28983598883690, the point where θ′(C₀) = 0 (Gonek's argument; one step uses a numerical check
that is not interval-certified).
* **Along the series:** no series ever lands on a zero, because s_N ≠ ½ at every finite step. Near the
  n-th zero, min_t |Z_N(s_N + it)| ≈ |P_N(½ + it_n)|·2|θ′(t_n)|·|s_N − ½|. For 1/3^k it shrinks by a factor
  of 3 per step, to about 10⁻¹⁶ near γ₁ at N = 30.
* **Its zeros on the line** first approach ζ's zeros (largest error over the first 10: 0.84 with no primes,
  0.12 at N = 10, 0.028 at N = 100), then drift away (0.061 at N = 1000, 0.094 at N = 10⁴). Spurious zeros
  appear, and by N = 10⁴ they reach past γ₁.
* **Off the line**, there are zeros on short arcs where |χ| = 1 in the band 2π ≤ t < C₀, for 98.6% of
  N ≤ 2000. A series built from their real parts would have a zero at every step, but ζ has no zeros there;
  they come from χ.
* **The analytic variant** P_N(s) + χ(s)P_N(1 − s) has many zeros off the line (52 at N = 10, 328 at N = 50
  with t < 40). It has no Riemann hypothesis.

**Zero-tracking series from Gonek's smoothed model** (report `O7/gonek-series.md`). ζ_X with Gonek's weights
(prime powers up to X², tapering above X) and his pole correction (ζ*_X), with X = p_N. Let t_N be the zero
that continues the n-th zero of ζ. The complex series a₁ = ½ + it₁, a_N = i(t_N − t_{N−1}) has partial sums
that are exact zeros of the N-th model, with real part exactly ½ at every step (Gonek: for t ≥ C₀ all zeros
lie on the line, unconditionally).

| N | p_N | t_N − γ₁ | t_N − γ₂ | t_N − γ₃ |
|---|---|---|---|---|
| 1 | 2 | −4.2e−2 | +2.1e−1 | −2.3e−1 |
| 10 | 29 | −6.5e−4 | +8.1e−4 | +4.4e−5 |
| 100 | 541 | −6.0e−6 | +2.3e−5 | +8.9e−5 |
| 1000 | 7919 | −1.0e−5 | −6.1e−5 | +5.9e−5 |
| 5000 | 48611 | −8.0e−6 | +1.7e−6 | +3.0e−5 |

* **Convergence with the correction:** the series converge to ½ + iγ_n for all five zeros tested, oscillating
  rather than monotone. The deviation is interference from the other zeros:
  |t_N − γ_n| ≲ S_n/log³p_N with S_n = Σ_{γ≠γ_n} (γ_n − γ)^{−2}. This is a heuristic expansion of Gonek's
  identity, which itself reproduces t_N to 5·10⁻⁷.
* **Without the correction, no convergence:** errors grow roughly like p^{0.4–0.6}, spurious zeros appear,
  and the track of γ₁ is lost at N = 4972.
* **Proved by Gonek only under RH:** that the corrected zeros cluster at ζ's zeros, with no rate. The
  convergence here is numerical.

## O7.6 Proved and numerical

* **Proved here (elementary):** P_N never vanishes (O7.1), and the lower bound and its sharpness; truncated
  brackets vanish only on Re s = 0; P_N(s_N) → ∞ along any s_N with limsup < 1; the zeros of Z_N with t ≥ C₀
  lie on σ = ½ (modulo one uncertified one-variable check).
* **Numerical only:** everything in the tables, the dip statistics, the convergence of the Gonek series, and
  the off-line zero counts.
* **Heuristic:** the depth law e^{−γ}|ζ′(ρ)|/log p and the rate S_n/log³p.
* **Cited from memory:** Conrad, Goldfeld, Gonek–Hughes–Keating.

## O7.7 Reading

The series only chooses where to evaluate. A finite Euler product is a product of non-zero factors, so a
zero must come from elsewhere. In everything tried, the zeros on Re s = ½ come from the functional equation
(χ), and ζ's zeros enter finite Euler products only in limits. The experiment came closest to its original
aim in two places:
1. The dip of |P_N(½ + it)| at ζ's zero deepens toward 0 like 0.445/log p_N, at the right place, but only
   in the limit.
2. In Gonek's pole-corrected model one can build a series whose every partial sum is an exact zero with real
   part exactly ½, and it converges numerically to ½ + iγ_n. Its zeros are produced by the symmetrisation
   with χ, not by the series.

## O7.8 One term per step (script `src/o7/powers`, snapshot `O7/one-term-per-step.txt`)

Second version of the proposal: each step adds ONE prime-power term, in the order of the prime powers
2, 3, 4, 5, 7, 8, 9, 11, 13, 16, …:

  (1+2^s), (1+2^s)(1+3^s), (1+2^s+2^{2s})(1+3^s), (1+2^s+2^{2s})(1+3^s)(1+5^s), …

The exponent at step N is the partial sum of a series that starts from zero: s_1 = 0, s_2 = a_1,
s_3 = a_1 + a_2, … Both signs p^{s} (as written) and p^{−s} (the zeta form) were run.

**Where the zeros are (proved).** Each bracket is a finite geometric sum 1 + x + … + x^k with
x = p^{±s}. It vanishes exactly when x^{k+1} = 1 and x ≠ 1. That forces |x| = 1, i.e. Re s = 0, at
s = 2πij/((k+1) log p) with (k+1) ∤ j. So **every zero of every step lies on Re s = 0**, for either
sign, and a step has a zero at real part s_N only if s_N = 0. Off that line,
|1 + x + … + x^k| ≥ |1 − r^{k+1}|/(1 + r) with r = p^{±σ}, which is positive. For real s every term is
positive, so there are no real zeros.

**With 1/3 + 1/9 + … started from zero:**
* **Step 1** is at s = 0. There 1 + 2^{it} vanishes at t = (2j+1)π/log 2 = 4.532, 13.597, 22.662, …: a
  genuine zero, exact to 10⁻³⁰.
* **From step 2 on**, s_N > 0 and there are no zeros. For p^{−s}, min_t |F_N(s_N + it)| over t ≤ 60 lies
  between 0.07 and 0.18 up to step 30. The floor falls from 0.063 to 0.0046. As in O7.3, from about step 9
  the deepest dips sit near 14.1–14.4 and 21.03–21.08.
* **Real values** grow for both signs. For p^{−s} they are 2.0, 3.04, 3.67, 5.18, …, 254 at step 30,
  smaller than the full product of O7.2 because the brackets are cut. For p^{s} they reach 5·10¹⁸.
* **The zeros crowd the imaginary axis** as terms are added: 7 with t ≤ 60 at step 1, 716 at step 30. Some
  lie close to the zeta ordinates, but the mean spacing is 0.084 at step 30, so that is what chance gives.

**Reading.** Re s = 0 is where each geometric series stops converging, and that is the only place a cut
bracket can vanish. To get zeros at every step at real part ½, the brackets must be moved there by hand:
1 + p^{½−s} + p^{2(½−s)} + … vanishes exactly on Re s = ½, at ½ + 2πij/((k+1) log p). As in the
catalogue of O7.5, those zeros belong to single primes, not to ζ.

### O7.8b Alternating series in the one-term-per-step products (script `src/o7/powers/alternating.py`, snapshot `O7/one-term-per-step-alternating.txt`)

All series start from zero (s_1 = 0). Partial sums are exact fractions where possible, so s_N = 0 is detected
exactly. Since every zero lies on Re s = 0, a step has an exact zero exactly when s_N = 0.

| series | steps with an exact zero (N ≤ 30) | min_t \|F_N\| at the other steps, p^{−s} |
|---|---|---|
| A: 2/3 − 2/9 + 2/27 − … → ½ | 1 | 0.07–0.20; dips near 14.1–14.4 and 21.03–21.08 |
| B: (2/π)(1 − 1/3 + 1/5 − …) → ½ | 1 | 0.07–0.19 |
| C: alternating harmonic/(2 ln 2) → ½ | 1 | 0.07–0.22 |
| F: ½ − ½ + ½ − ½ + ¼ + ⅛ + … → ½ | 1, 3, 5 | 0.07–0.16 |
| E: ½ − ½ + ¼ − ¼ + ⅛ − ⅛ + … → 0 | every odd step | shrinks with s_N: 0.13, 0.035, 0.016, 0.0033, …, 8·10⁻¹² at step 30 |

* **A series that converges to ½** can return to s_N = 0 only finitely often. So it gives exact zeros at
  finitely many steps, and from then on behaves like the monotone series.
* **Exact zeros at every other step** come from a series whose partial sums keep returning to 0. Then the sum
  is 0, not ½, and the zeros sit on Re s = 0, at the bracket zeros 2πj/((k+1) log p).
* **Moving it to ½.** With brackets moved to ½ (1 + p^{½−s} + …) and the series ½ + E, which converges to ½,
  the same thing happens on Re s = ½: exact zeros at every other step, near-zeros in between. These zeros
  still belong to single primes, not to ζ.

### O7.8c Brackets moved to ½ (script `src/o7/powers/shifted.py`, snapshot `O7/one-term-per-step-shifted.txt`)

The same one-term-per-step order, with every bracket moved to ½:
(1 + 2^{½−s}), (1 + 2^{½−s})(1 + 3^{½−s}), (1 + 2^{½−s} + 2^{2(½−s)})(1 + 3^{½−s}), … This is
G_N(s) = F_N(s − ½), so every zero of every step lies exactly on Re s = ½, at ½ + 2πij/((k+1) log p).
A step has an exact zero if and only if s_N = ½.

| series | exact zeros (N ≤ 30) | min_t \|G_N(s_N + it)\| at the other steps |
|---|---|---|
| S1: ½ + (½ − ½ + ¼ − ¼ + …) → ½ | every odd step, on Re s = ½ (checked to ≤ 2·10⁻¹⁶) | 0.13, 0.035, 0.016, 0.0033, …, 8·10⁻¹² at step 30 |
| S2: 1/3 + 1/9 + … from zero → ½ | none (s_N < ½ at every step) | 0.41, 0.041, 0.013, 0.0019, …, 2·10⁻²¹ at step 30 |
| S3: 2/3 − 2/9 + … from zero → ½ | none | as S2 to within a few %, 2·10⁻²¹ at step 30 |

* **What this gives.** The shift produces what was asked for. S1 lands on an exact zero with real part
  exactly ½ at every other step. The original series S2 comes within 2·10⁻²¹ of a zero by step 30, because
  near a zero |G_N| is proportional to |s_N − ½|, which shrinks like 3^{−N}.
* **These are not ζ's zeros.** They are the zeros of single cut-off brackets: step 1 vanishes at
  ½ + i(2j+1)π/log 2 = ½ + 4.532i, ½ + 13.597i, … At step 30 there are 716 of them with t ≤ 60, against
  13 zeros of ζ. Their spacing, 0.084, accounts for how close some of them come to the γ_n.
* **Where ζ's zeros go.** As more powers are added, each bracket tends to 1/(1 − p^{½−s}) for Re s > ½, so
  the product tends to the Euler product of ζ(s − ½). Its zeros are at ½ + ρ = 1 + iγ, on Re s = 1, and that
  is where the ζ signal moves: |G_N(1 + 14.1347i)| = 0.206, 0.109, 0.063, 0.049 at N = 10, 50, 100, 200.
  This is the dip of O7.3, shifted by ½. On Re s = ½ the brackets stop converging, which is why the cut-off
  zeros collect there.

## O7.9 Series converging to ½ from above (script `src/o7/from_above`, snapshot `O7/from-above.txt`)

All partial sums are > ½: A: 1 − 1/3 − 1/9 − … (s_N = ½ + 1/(2·3^{N−1})); B: s_N = 1/X_N with
X_N = 1 + ½ + ¼ + … → 2 (s = 1, 2/3, 4/7, 8/15, …); C: slow, s_N = ½ + 1/(2√N). Each was run in all four
settings, with min over t of |·| at s_N + it (for (iv), t ≥ C₀; the smallest values were refined with
40-digit arithmetic).

| setting | A, step 30 | B, step 30 | C, step 30 (s = 0.591) | exact zeros? |
|---|---|---|---|---|
| (i) full product P_N | 0.077 at 14.141 | 0.077 at 14.141 | 0.117 at 14.133 | never (O7.1) |
| (ii) one term per step F_N | 0.073 at 14.176 | 0.073 at 14.176 | 0.113 at 14.171 | never (zeros only on Re s = 0) |
| (iii) moved to ½, G_N | 2·10⁻²¹ | 1·10⁻¹⁶ | 5·10⁻⁶ | only if s_N = ½ exactly |
| (iv) symmetrised Z_N | 1.7·10⁻¹⁵ at 30.42 | 1.1·10⁻¹⁰ at 30.42 | 0.0084 at 14.136 | only if s_N = ½ exactly |

* **Above is the mirror of below.** No step has an exact zero in any setting. In (i) and (ii) the minima
  behave exactly as from below: about 0.07–0.3, with dips next to γ₁ once s_N is near ½. In (iii) and (iv)
  the minimum shrinks in proportion to s_N − ½. Series A, a factor of 3 per step, gives 1.95·10⁻²¹ in (iii)
  at step 30, against 1.94·10⁻²¹ for 1/3 + 1/9 + … from below.
* **Slow approach locks onto γ₁.** With the slow series C (still 0.09 above ½ at step 30), the minimum of
  the symmetrised model sits at 14.12–14.16 from step 7 on. That is the horizontal shadow of the zero
  ½ + iγ₁.
* **Real values** at s_N are all > 1 (2.0, 5.20, 11.6, 21.2, 32.3 for A in (i)).

## O7.10 Series oscillating around ½ from both sides (script `src/o7/oscillate`, snapshot `O7/oscillate.txt`)

Four series whose partial sums fall above and below ½ in turn, run in the four settings of O7.9:

* **O1:** 2/3 − 2/9 + 2/27 − …; the gap shrinks by a factor of 3 per step.
* **O2:** (2/π)(1 − 1/3 + 1/5 − …); the gap is about 1/(πN).
* **O3:** s_N = ½ + (−1)^N/(2√N); very slow, with s_1 = 0.
* **O4:** ½ + ½ − ½ − ¼ + ¼ + ⅛ − ⅛ − …; the partial sums are ½, 1, ½, ¼, ½, ⅝, ½, 7/16, …, alternately above
  and below at even steps and exactly ½ at every odd step.

Min over t at step 30 (for O4 also the odd steps):

| series | (i) full product | (ii) one term per step | (iii) moved to ½ | (iv) symmetrised |
|---|---|---|---|---|
| O1, step 30 (below) | 0.077 at 14.141 | 0.073 | 6·10⁻²² | 5.6·10⁻¹⁶ |
| O2, step 30 (below) | 0.075 at 14.142 | 0.071 | 2·10⁻⁹ | 3.2·10⁻⁴ at 14.136 |
| O3, step 30 (above) / 29 (below) | 0.117 / 0.029 | 0.113 / 0.039 | 5·10⁻⁶ / 0.007 | 0.0084 / 0.0038, both at 14.14–14.15 |
| O4, every odd step (s = ½) | 0.08–0.59 | 0.08–0.29 | exact zeros (bracket zeros) | **exact zeros near γ₁**: 14.140, 14.033, 14.211, 14.155, 14.139 at N = 1, 3, 5, 7, 9; 14.118, 14.137, 14.149 at N = 15, 25, 29 (|Z| ≤ 2·10⁻³⁷) |
| O4, even steps | 0.08–0.50 | 0.07–0.34 | shrinking with the gap: 0.13 … 8·10⁻¹² | shrinking with the gap: 0.17 … 7·10⁻⁶ |

* **Exact zeros come only from s_N landing on the zero line.** In (iii) and (iv) that line is Re s = ½;
  in (ii) it is Re s = 0 (O3 at step 1, s = 0). Oscillating does not create zeros. A step on either side
  is a near-miss that shrinks with |s_N − ½|, as in O7.9.
* **Below is not the same as above in (i) and (ii).** A smaller real part lowers the floor
  ∏1/(1 + p^{−σ}). So for O3 the below-side steps give smaller values (0.03 at s = 0.41) than the
  above-side steps (0.12 at s = 0.59), but they are not zeros.
* **O4 in the symmetrised model** is the closest any series has come to the original aim. A series
  oscillating around ½ lands on an exact zero with real part exactly ½ at every other step, at heights
  14.03–14.21, within 0.1 of γ₁. Two caveats: the zero and the ½ come from the χ-symmetrisation (O7.5),
  and the sharp-product zeros drift away from γ₁ again beyond about 100 primes (O7.5,
  `O7/symmetrised.md`).
