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
- **Not read:** Alpöge's four-page announcement, the Lean code (reported as about 17 million lines),
  Sernau's shortened formalisation, Rubinstein's 49-page outline, and the news articles themselves.
  Their hosts are blocked by this session's network settings. Statements about the announcement
  date, the Lean certification and press reaction come from a web-search summary of news coverage
  (Nature, Phys.org, heise, IBM, The Rundown) and are **second-hand**.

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

## P1.3 The arithmetic half (described, not read)

The upper bound in the criterion is the new mathematics. From Holtz §4–§5 and Askianakis:

- The prime sum is realised as an "excess" r_x in a construction with **iterated theta lifts on
  unitary groups**, along a tower with about √x stages.
- One selected subspace W of "theta columns" has a height H(W), the sum of a contribution at the
  complex places and at all primes. A determinant identity at auxiliary twists and the **product
  formula** give G(W) ≤ H(W)/n + K (Holtz, Prop. 5.1, elementary). An upper estimate for H(W)
  contains −m·r_x and a lower estimate for G(W) does not; subtracting gives m·r_x ≤ (finite-place
  terms) + small errors.
- What remains is a signed sum over primes of local terms (largest minors of a trace pairing on
  explicit lattices, and valuations of torus periods): Holtz's estimate (A). In her words a
  bound "at the strength of (A) is, however, outside the scope of this note".
- The tower is chosen with a set of integers avoiding weighted three-term relations, built from
  points on a sphere as in **Behrend's 1946 construction** (Askianakis §5, crediting Alpöge).

I cannot say more than this. I have not seen the argument that proves (A).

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
  in seventy years". The announced proof is, as described, an arithmetic-geometric positivity
  argument; I was unaware of it.

## P1.5 Not done

- Reading the announcement, Rubinstein's outline, or any Lean file.
- Any numerical evaluation of R_d(y) (the constant c_d converges slowly; not attempted).
- Any independent check of the arithmetic half.
