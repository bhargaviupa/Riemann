# O5. Gonek's finite Euler products: approximations of ζ whose zeros are all on the line

**Status.** Reading report on someone else's paper, plus numerical checks. Nothing here is proved
in this repository, and nothing is progress toward RH.

**Source.** S. M. Gonek, *Finite Euler Products and the Riemann Hypothesis*, arXiv:0704.3448v1
(26 April 2007). Read first-hand in TeX source on 2026-12-24: sections 1–3, 5, 6, 9, 10 in full;
section 7 except the proof of the unconditional counting theorem; statements only of section 8;
section 4 in part; section 11 (other L-functions) and the appendix not read. Code:
`src/gonek_checks.py`.

**Why it is here.** A suggestion made in this project: approximating ζ by its first N terms is the
wrong finite model; use finitely many Euler factors instead. That is the subject of this paper.

## O5.1 The construction

* **Weighted finite Euler product.** P_X(s) = exp(Σ_{n≤X²} Λ_X(n)/(n^s log n)), with
  Λ_X(n) = Λ(n) for n ≤ X and Λ(n)(2 − log n/log X) for X < n ≤ X². It is an exponential, so it
  has **no zeros anywhere**.
* **Symmetrised model.** ζ_X(s) = P_X(s) + χ(s)·P_X(s̄), where χ is the factor in ζ(s) = χ(s)ζ(1−s).
  It is not analytic (because of s̄). On the critical line it equals P_X(s) + χ(s)P_X(1−s).
* A naive guess P_X(s) + χ(s)P_X(1−s) off the line is rejected in the paper: P_X(1−s) is far too
  large to the right of the line.

## O5.2 What the paper proves

1. **A Riemann Hypothesis for ζ_X, unconditionally** (section 6). Every zero of ζ_X in the strip
   0 ≤ σ ≤ 1 with t ≥ C₀ has σ = ½. Proof in two lines: P_X never vanishes, so a zero needs
   |P_X(s)| = |χ(s)||P_X(s̄)|, and |P_X(s̄)| = |P_X(s)|, so |χ(s)| = 1; and |χ(σ+it)| = 1 in the
   strip forces σ = ½ once t ≥ C₀ (Stirling; the paper remarks C₀ < 6.3).
2. **Where the zeros are.** On the line, ζ_X(½+it) = 0 exactly when F_X(t) ≡ π (mod 2π), with
   F_X(t) = −arg χ(½+it) + 2 arg P_X(½+it) = t log(t/2π) − t − π/4 − 2f_X(t) + O(1/t) and
   f_X(t) = Σ_{n≤X²} Λ_X(n) sin(t log n)/(√n log n).
3. **Counting.** Unconditionally N_X(t) is at least the main term of N(t) minus f_X(t)/π. Assuming
   RH and X < exp(C₃ log t/Φ(t)), equality holds up to O_X(1), and all zeros are simple. Without RH,
   for log X = o(log t), N_X(t) ~ (t/2π) log(t/2π).
4. **Approximation off the line (assuming RH).** For ½ + C·loglog t/log X ≤ σ ≤ 1 and X ≤ t²,
   ζ(s) = P_X(s)(1 + small) and likewise for ζ_X. Conversely, if that approximation holds then ζ has
   only finitely many zeros in that region.
5. **Convergence of zeros (assuming RH)** (section 9). With a corrected product
   P*_X(s) = P_X(s)·exp(−F₂((s−1) log X)), on any closed interval strictly between two consecutive
   zeros of ζ the model ζ*_X has no zeros for X large, and |ζ*_X(½+it)| → 2|ζ(½+it)|. So its zeros
   cluster at the zeros of ζ.
6. **Repulsion** (section 10, part proof, part heuristic). Consecutive zeros of the "first kind"
   are at least ≫ 1/log^a t apart, because F_X cannot rise by 2π faster than its derivative allows.

The paper's own summary of the mechanism: *"the Euler product prevents the zeta-function from
having zeros off the line, the functional equation puts them on it."*

## O5.3 What it does not do

* The Riemann Hypothesis for ζ_X says nothing about ζ. Every statement connecting the two
  (items 3 in sharp form, 4, 5) **assumes RH**.
* ζ_X is not analytic, and the approximation of ζ by P_X fails on and to the left of the line for
  every X: ζ has about (T/2π) log T zeros there and P_X has none.
* The paper states that its results are satisfactory only for X small compared with t, while the
  modelling should be best for X a power of t.

## O5.4 Checks made here

| Statement | Check | Result |
|---|---|---|
| \|χ(σ+it)\| = 1 only on σ = ½ for t ≥ C₀, C₀ < 6.3 | \|χ\| at σ = 0.3, 0.5, 0.7 | t = 6.3: 1.0004, 1, 0.9996; t = 10: 1.097, 1, 0.911; t = 50: 1.514, 1, 0.661 |
| Zeros of ζ_X are close to zeros of ζ even for small X | first 10 zeros, largest distance | X = 3: 0.15; 10: 0.016; 30: 0.004; 100: 0.002; 300: 0.002 |
| Same with the pole correction (ζ*_X) | as above | X = 100: 0.0021; X = 300: 0.0013 |
| \|ζ_X(½+it)\| ≈ 2\|ζ(½+it)\| between zeros | X = 300 | t = 18: 4.705 vs 4.674; t = 27.5: 5.591 vs 5.634; t = 114: 1.255 vs 1.581 |

**Sharp against smooth cutoff.** Before reading the paper the same model was tried here with a sharp
cutoff (all prime powers up to X, unweighted). It stalls: largest distance 0.10 at X = 30, 0.027 at
X = 100, 0.033 at X = 300. Gonek's weights remove the stall (table above). With no primes at all the
zeros are those of cos θ(t), already within about 0.5 of the true ones.

At t = 114 with X = 300 the size agrees only to 20%; the paper's own figures show the same kind of
gap near small values, and its convergence statement is for X → ∞ at fixed t.

## O5.5 Relation to the "quantum system" question (files O4, Q1–Q3)

* In the first-N-terms model (O4) the ½ appears as a damping rate reached in the limit. Here it is
  exact at every stage and comes from the symmetry s ↔ 1 − s; the primes only move the heights.
* The zero condition θ(t) − f_X(t) ≡ π/2 (mod π) is a quantisation condition: a smooth phase
  (from the Gamma factor) plus an oscillating correction, a sum over primes with frequencies log p
  and amplitudes 1/√p. This has the form of the semiclassical quantisation used in quantum chaos
  (file S2), with primes as periodic orbits; that reading is Berry and Keating's, not this paper's.
* What is still missing is the same as before: the model has real "energy levels" for every X, but
  that they converge to the zeros of ζ is proved only under RH.
