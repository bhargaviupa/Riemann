# P1. The announced proof of the Riemann Hypothesis (Alpöge with Claude, 20 November 2026)

**Status of this file.** A report on an announced proof, written on 2026-12-23.
**Nothing in this repository proves the Riemann Hypothesis, and nothing here verifies the announced proof.**
This repository's own work had no part in it.

**What I could and could not read.**

- Read in full, in arXiv source: O. Holtz, *The Riemann Hypothesis for humans*, arXiv:2612.03144
  (30 November 2026). Everything in P1.2 follows that note.
- Read in part (introduction, §2, parts of §4–§5, conclusion): L. Askianakis, *Recombining earlier
  mathematics in an AI-assisted proof: the Alpöge–Claude Lean proof of the Riemann hypothesis*,
  arXiv:2612.00887.
- Read in full (after the session's network settings were extended on 2026-12-23): L. Alpöge,
  untitled four-page announcement, alpo.ge/remark.pdf.
- Read in part (abstract, the fifteen-step outline and "the argument in brief", about 230 of 3430
  lines of extracted text): M. O. Rubinstein, *An outline of the shortened proof of the Riemann
  hypothesis*, version 1.5.15, 11 December 2026. P1.3 follows it.
- **Not read:** the Lean code (reported as about 17 million lines), Sernau's shortened
  formalisation, the body of Rubinstein's outline (§1–§15 and the worked examples), and the news
  articles (Nature redirected to a blocked host; Phys.org refused the request). The statement that
  the Lean proof was certified by the Lean organisations on 21 November comes only from a
  web-search summary of that coverage and is **second-hand**.

## P1.1 What is reported

- On 20 November 2026 Levent Alpöge (Anthropic) announced, with Claude, a proof of the Riemann
  Hypothesis and of the generalised hypothesis for Dirichlet L-functions, with a Lean 4 formalisation.
- The formal proof was reported as certified by the Lean organisations on 21 November (second-hand).
- According to Askianakis, the public Lean edition of 20 November has 175,187 files and
  17,374,215 lines, ending in five statements: two forms of RH for ζ, non-vanishing of L(s,χ) for
  Re s > ½, and two critical-line statements for Dirichlet characters.
- Human understanding is in progress. Askianakis examined 58 steps out of 807,003 formal
  declarations upstream of the conclusions: each uses a technique documented earlier; in 48 an
  earlier argument performs the complete step. He states that deriving "the shared weighted
  prime-power estimate from earlier work remains the test for an end-to-end historical reconstruction".
- Holtz's note proves the analytic half in a few pages and states that the arithmetic bound it
  needs "is not derived here".

## P1.2 The analytic half: a one-sided criterion (after Holtz; conditional)

Fix Q = 18480 = 2⁴·3·5·7·11. Call a prime d *admissible* if d ≡ 9239 (mod Q); then −d ≡ 1 modulo
8, 3, 5, 7, 11, so every prime dividing Q splits in ℚ(√−d). Let χ_d = (·/d) and

    R_d(y) = Σ_{a ≤ y, a ≡ 1 (Q)} Λ(a)(1 − χ_d(a))(1/a − 1/y) − (log y)/φ(Q) − c_d,

with c_d chosen so that R_d(y) → 0. The weight 1 − χ_d keeps the primes inert in ℚ(√−d) (weight 2 log p).

**Theorem (fourth-power criterion; Holtz, Thm 1.1).** If for every ε > 0 and each admissible d

    Σ_{j ≤ T} 4 j³ R_d(j⁴) ≤ C_{d,ε} T^{2+ε}      (T ≥ 2),

then RH holds. (One-sided: only an upper bound is required.)

*Outline of the proof, with the inputs named.*

1. **Mellin transform.** For Re s > 1, ∫_a^∞ (1/a − 1/y) y^{−s} dy = a^{−s}/(s(s−1)), so

       M(s) := ∫_1^∞ R_d(y) y^{−s} dy
             = (1/(φ(Q) s(s−1))) Σ_{ψ mod Q} [ L′/L(s, ψχ_d) − L′/L(s, ψ) ] − 1/(φ(Q)(s−1)²) − c_d/(s−1).

   A zero ρ of ζ (through the principal ψ) gives a pole of M at ρ. All zeros of the untwisted
   L(s, ψ) contribute with the **same sign**. Input: meromorphic continuation of L′/L; the prime
   number theorem in progressions with a log-power saving (not built in this repository).
2. **Sampling.** M(s) − Σ_j 4 j^{3−4s} R_d(j⁴) is holomorphic for Re s > ½ (trapezoid-rule
   estimate using bounded variation of R_d′). So the pole survives sampling at fourth powers.
3. **Choice of d.** For a putative zero ρ with β = Re ρ > ½, all but O(Z^{1−δ}) admissible primes
   d in (Z, 2Z] have L(s, ψχ_d) ≠ 0 at ρ and on the real segment [β, 1], for every ψ mod Q.
   Input: Pólya–Vinogradov and **Heath-Brown's quadratic large sieve** (1995), cited.
4. **Landau's theorem** (proved here in H6.1). Put B(y) = Σ_{j⁴ ≤ y} 4j³R_d(j⁴) and
   g(y) = C y^θ − B(y) ≥ 0 with θ = (2+ε)/4 < β. Then

       ∫_1^∞ g(y) y^{−s−1} dy = C/(s−θ) − (1/s) Σ_j 4 j^{3−4s} R_d(j⁴),

   which continues to Re s > ½ with a pole at ρ. Its abscissa of convergence v is therefore in
   [β, 1], and by Landau the transform is singular at the real point v. It is regular at 1, so
   v < 1. The twisted functions do not vanish at v, so the singularity is a simple pole with
   residue −N/(φ(Q) v²(1−v)) < 0, N ≥ 1 the number of untwisted zeros at v. A negative residue
   makes the transform negative just to the right of v, contradicting g ≥ 0. ∎ (given the inputs)

*My check of this outline:* I verified the algebra of steps 1 and 4 by hand (the single-term
integral, the transform of B, the sign of the residue) and the arithmetic of Q and 9239
numerically (`tests/test_checks.py`). I did not check Lemma 2's variation estimate or Lemma 3's
large-sieve computation line by line. **Status: conditional theorem, transcribed, relying on cited inputs.**

*How it relates to what is already here.* It is the same mechanism as the classical converse
"ψ(x) − x ≪ x^{½+ε} ⇒ RH" (file E1/E2) and as Landau's oscillation argument (H6), with three
changes: only a one-sided bound is needed; the sum is sampled on a sparse set; and subtracting
the χ_d-twist removes the main term and, for a well-chosen d, all interference from other zeros.

## P1.3 The arithmetic half (after Rubinstein's outline and the announcement; described, not verified)

What must be shown: for every admissible d and ε > 0, R_d(y) ≤ y^{−1/2+ε} for large y (one-sided).
Rubinstein's steps 5–14, in his words where quoted:

- **Chebyshev's principle (step 5).** "A positive integer that is divisible by many primes but is
  not too large bounds a sum over those primes from above." This is how Chebyshev bounded prime
  sums with factorials in 1850.
- **Complex multiplication forces divisibility (step 6).** At a prime p inert in K = ℚ(√−d),
  elliptic curves with complex multiplication by K have supersingular reduction, which forces
  extra divisibility by p in combinations of high derivatives of the associated theta functions.
  The classical instance: derivatives of the lemniscate sine at 0, of order ≥ p, are divisible by
  p for p ≡ 3 (mod 4). The weight 1 − χ_d selects exactly these primes.
- **Size against divisibility (step 7).** Vectors of derivatives are measured in a Gaussian norm
  (monomial z^j of squared length j!). The lattice period, through the Chowla–Selberg formula,
  supplies the constant L′/L(1, χ_d) − γ of the prime sum.
- **A Gram determinant instead of one integer (step 8).** The squared volume of many such vectors
  is bounded above by Hadamard's inequality and below by the product formula, "the
  higher-dimensional version of 'a nonzero integer is at least 1'".
- **Iteration (steps 9–10).** A chain of m theta lifts between unitary groups; each lift gains the
  inert-prime divisibility once more (linear in m) while the accumulated costs are bounded
  quadratically in m. Taking m ≍ √x and dividing by m gives the exponent ½. Three theorems
  relative to one enormous main term h, which cancels without being evaluated: A (the lifts are
  short: at most h − m·rem), B (enough of them: a second-moment argument), C (integral forms are
  long: a lower bound from the product formula with twists, Hecke L-values and Euler systems).
- **Seesaw identity (step 11).** Lifts defined by automorphic integrals equal a constant times
  lifts along chains of definite lattices, which are finite matrices of theta derivatives.
- **Dirichlet L-functions (step 15).** Replace Q by Q times the modulus.

From the announcement itself: Alpöge describes the argument as "a descendant of Stepanov's"
(the elementary proof of RH for curves over finite fields, which uses a function vanishing to
high multiplicity). Multiplicity "is hard to find over the integers"; the chain of theta lifts
plays that role, each lift "mimicking multiplicity", and the chain length √X for a von Mangoldt
sum of length X was, he writes, Claude's suggestion. His timeline runs from 6 October to
16 November 2026. He states that he presents "a complete argument before having mastered a
massive neighbourhood around its mathematics", that parts of his own summary paraphrase Claude
and "might make zero sense", and that only the Lean code is offered as the proof. He expects
large simplifications; Rubinstein's outline is of an already shortened version, and notes for
example that the factor 11 in Q is unnecessary.

A link to this repository: file F1–F3 prove RH for some curves over finite fields by Gauss sums
and by Manin's elementary argument for elliptic curves. Stepanov's method, the ancestor named
here, is **not** built in this repository.

I have not read the proofs of Theorems A, B, C and cannot assess them.

## P1.4 What this means for the rest of this repository

- `E.rh` moves from OPEN to CITED: *announced and reported formally verified; not proved or checked here.*
- If the proof stands, every result here stated "under RH" becomes unconditional: von Koch's bound
  (E1), the Mertens bound and Lindelöf (E2), Λ ≤ 0 hence Λ = 0 with Rodgers–Tao (E3), Robin's and
  Nicolas' inequalities (E4, E5), Montgomery's theorem in its proved range (Q2), positivity of the
  Weil form (O1). The files still say "under RH"; that wording is deliberately left in place
  until the proof has been absorbed by the community.
- **Still open regardless:** a Hilbert–Pólya operator (O2), the Bender–Brody–Müller operator,
  the Keating–Snaith moment conjecture (Q4), the full pair-correlation conjecture, simplicity of
  the zeros, convergence in the Connes–Consani–Moscovici construction (O1). RH does not imply these.
- An earlier statement of mine in this project is now out of date: on 2026-12-13 I answered that
  "nothing" bore on a proof and that the missing structure "has not transferred to number fields
  in seventy years". The announced proof is, as described, an arithmetic-geometric argument
  (a descendant of Stepanov's function-field proof); I was unaware of it.

A concrete small-scale illustration of steps 5–7 is in file P2.

## P1.5 Not done

- Reading the body of Rubinstein's outline or any Lean file; building Stepanov's method here as the
  function-field model of the argument.
- Any numerical evaluation of R_d(y) (the constant c_d converges slowly; not attempted).
- Any independent check of the arithmetic half.
