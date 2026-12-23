# P3. Rubinstein's outline of the shortened proof, read in full

**Status of this file.** A reading report, written 2026-12-23, on M. O. Rubinstein, *An outline of
the shortened proof of the Riemann hypothesis*, version 1.5.15 (11 December 2026, 62 pages).
**Nothing here proves the Riemann Hypothesis or verifies the announced proof.** The outline itself
proves only part of the argument (see P3.1), and I have not read any Lean file.

**What I read.** The whole text, from an automatic text extraction of the PDF: abstract, outline and
change table, §1–§15, "What is classical and what is new", and Appendix A.1–A.7. Displayed formulas
are garbled in the extraction, so formulas quoted below were reconstructed from context; where a
reconstruction mattered I checked it numerically (P3.6). I did not read the reference list item by
item, and I followed none of the references.

## P3.1 What the outline proves and what it only reports

Rubinstein labels every statement. Using his labels:

| Part | Content | His label |
|---|---|---|
| §1–§3 | Landau's lemma; the prime sum over inert primes; the one-sided criterion (Thm 3.2) | proved |
| §4 | Choice of the prime d by a zero-density estimate (Thm 4.1) | from the Lean, outlined |
| §5–§7 | Chebyshev's principle; the partner congruence (Lemma 6.1); lemniscate model; Chowla–Selberg | proved or computed |
| §9 | Two-scale identity (Prop 9.2); deduction of the main inequality (M) from Theorems A, B, C | proved, given A, B, C |
| §10 | From (M) to R(y) ≤ y^{−1/2+η} (Thm 10.3) | proved, given (M) |
| §11–§14 | Seesaw identity; Theorems A, B, C | from the Lean: stated and outlined, **not proved** |
| §15 | Dirichlet L-functions | from the Lean, reduction sketched |

So the text is a proof of "A, B, C ⇒ RH and GRH for Dirichlet L-functions" together with a
description of how A, B and C are proved in the formal development. In his words, Sections 11–14
are "where the length of the Lean development lies: we describe each step and name its inputs, but
we do not prove them." He also states that the outline "was extracted from the formal proof with
the help of" several AI models, which "did most of the writing".

Two facts about provenance that P1 did not have:

- The outline follows a **shortened formal proof** released by L. Sernau and collaborators five days
  after the announcement: about 300,000 lines of Lean (76,000 in a compact edition) against about
  17 million. It keeps Alpöge's central idea and replaces several arguments; in particular "the
  product formula for a Gram determinant replaces the earlier comparison of lattice slopes".
- Rubinstein reports rebuilding both editions with Q = 1680 in place of 18480: the factor 11 is
  unnecessary. The number 1680 = 2⁴·3·5·7 is forced by the construction (P3.3).

## P3.2 The analytic half, as Rubinstein gives it (differs from Holtz in P1.2)

Same sum as in P1.2: for a prime d ≡ Q/2 − 1 (mod Q), K = ℚ(√−d),

    S_d(y) = Σ_{n ≤ y, n ≡ 1 (Q)} Λ(n)(1 − χ_d(n))(1/n − 1/y),     R(y) = S_d(y) − log y/φ(Q) − c_d.

Differences from the version in P1.2:

1. **No sampling at fourth powers.** The criterion (Thm 3.2) is applied to R directly: if
   R(y) ≤ y^{β−1} for large y and no twist L(s, ψχ_d), ψ mod Q, vanishes in the box
   Re s ≥ β, |Im s| ≤ H, then no L(s, ψ) vanishes at a point ρ ≠ 1 with Re ρ > β, |Im ρ| ≤ H.
   The transform is Φ_d(s) = ∫₁^∞ R(y) y^{−s} dy, with residue (N(z) − N_d(z))/(φ(Q) z(1−z)) at a
   zero z: zeros of the L(s, ψ) and of the twists enter with **opposite signs**.
2. **Why n ≡ 1 (mod Q).** Detecting n ≡ a uses weights ψ̄(a); only for a = 1 are all weights 1, so
   zeros shared by several L(s, ψ) add and cannot cancel within a family.
3. **Siegel zeros are harmless.** A real zero of an untwisted L(s, ψ) in (β, 1) has a residue of
   the favourable sign. Only zeros of the twists must be avoided, and only in a bounded box.
4. **The choice of d needs less than Heath-Brown's large sieve.** Thm 4.1: for β = ½ + 9δ, at most
   K X^{1−δ/2} primes d ≤ X have a twist with a zero in the box. The formal proof uses a mollified
   theta-series integral J(c, T), the three-lines theorem, and a mean-square bound "proved from
   the Pólya–Vinogradov inequality alone". Heath-Brown's and Jutila's estimates are quoted only
   for comparison.
5. **Order of choices.** The bound for R is proved for every admissible d with no information
   about zeros; only afterwards, given a putative zero, the box and then d are chosen.

Statements 1–3 and 5 are short and I followed them line by line; they are consistent with the
hand check of Holtz's version recorded in P1.2. I did not check Thm 4.1.

## P3.3 The local arithmetic (§5–§7)

- **Chebyshev with one rounding per prime.** Legendre's formula loses up to 1 per prime power.
  The construction proves a smooth bound, a sum of ramps (a/pʰ − w)₊ = a(1/pʰ − 1/x)₊ with
  x = a/w, and rounds once per prime. Summed with log p over odd powers of inert primes this is a
  times a sum of the shape S_d(x): the ramp *is* the weight 1/n − 1/x.
- **The partner residue (Lemma 6.1, proved).** E = K(ζ_q); embeddings indexed by τ ∈ (ℤ/q)^×.
  For p inert in K and p ∤ q: α(τ)^{pʰ} ≡ α(−pʰτ) (mod p) for odd h. The sign is there because
  Frobenius at an inert prime acts on K as complex conjugation. This congruence is the stated
  source of the ramps, of the coupling of variables, and of the restriction n ≡ 1 (mod Q).
  It requires every prime dividing q to split in K, which is what d ≡ Q/2 − 1 (mod Q) arranges.
- **Why 2⁴·3·5·7.** d ≡ 7 (mod 8) is needed twice (2 must split; the normalisation of the theta
  function uses the half-period killed by neither (1±√−d)/2). q is Q times powers of 2 and 3.
  The CM-field lemmas need roots of unity of order 5040 = lcm(80, 63) so that every rational
  prime has at least six places in E (p⁴ ≡ 1 mod 80 gives ≥ 8 above p ≠ 2, 5; p⁶ ≡ 1 mod 63 gives
  ≥ 6 above p ≠ 3, 7).
- **Why inert primes divide.** If f(z) = g(z/ϖ) with g p-integral and v_p(ϖ) = λ, then
  v_p(f^{(j)}(0)) ≥ v_p(j!) − jλ. For the lemniscate sine and p ≡ 3 (mod 4), multiplication by p
  is pT + … + unit·T^{p²}, so λ = 1/(p²−1) and the rate is 1/(p−1) − 1/(p²−1) = p/(p²−1). For
  p ≡ 1 (mod 4), λ = 1/(p−1): gain and loss cancel. (Supersingular reduction, height two.)
- **Elliptic functions are the model, theta functions are the proof.** The proof differentiates
  an entire function θ, a normalised translate of the Weierstrass sigma function, whose
  derivatives are *less* divisible than those of an elliptic function. What is used is a normal
  form θ(ϖz) = W(z)·exp((ϖ^{p+1}/p) Ξ(z)) with W, Ξ p-integral; the exponential factor couples the
  variable at τ to the variable at the partner residue.
- **The period.** Chowla–Selberg, derived in the text from Lerch's formula, Kronecker's limit
  formula and the eta function: |ω_CS|² = 2π² exp(γ − L′/L(1, χ_d)). So the factor |ω|^{−2j} in a
  squared length contributes j(L′/L(1, χ_d) − γ), which is the principal-character part of the
  constant c_d of the prime sum.

## P3.4 The global structure (§8–§10)

- **Parameters at scale x** (ε < 1/100): x₁ = ⌊exp(x^{ε/6})⌋; x^ε ≤ log b ≤ x^ε + 1; a = xb;
  √x ≤ m ≤ 2√x lifts; rank r between x⁵ and 3x⁵; f = φ(q) between x¹¹ and x¹²; level M = p₀p₁
  between b²⁰ and b²²; an auxiliary prime N with log N ≍ m log b. Heuristically the number of
  vectors has log n ≍ x^{21+ε}. Neither n nor the dimension D is ever computed.
- **Two-scale identity (Prop 9.2, proved).** Weights κ = a/x on a sparse set Φ_b of residues
  ≡ −1 (mod Q) and κ = a/x₁ elsewhere give

      rem = a [ B₀ (R(x) − R(x₁)) + A₀ R₁(x₁) ],

  where rem is guaranteed divisibility minus what size allows on average. The constant c_d
  cancels in R(x) − R(x₁); the terms at x₁ are removed by the classical prime number theorem,
  because a saving (log x₁)^{−B} at x₁ ≈ exp(x^{ε/6}) is already a power of x.
- **Three theorems and one cancellation.** With E = f a (log b)⁴ and an enormous h ≥ 0:
  (A) short integral source forms span the source space, lifts of squared length ≤ exp(h − m·rem + E)
  at every conjugate, with index ≤ |T|·dim S·2fa(log b)³; (B) translates fill ≥ (1 − 4/b²)D
  dimensions; (C) such a family of index ≤ δ and covolume ≤ c satisfies D(h − 3E) ≤ c + 2δ.
  Hadamard gives c = n(h − m·rem + E). Then n·m·rem ≤ (n − D)h + (3D + n)E + 2δ, the term
  (n − D)h ≤ 0 is dropped, and m·rem ≤ f a (log b)⁵ follows. h is never evaluated.
- **The exponent ½.** Dividing by m ≥ √x gives R(x) ≤ x^{−1/2+6ε}. The gain is linear in m; three
  costs have bounds quadratic in m; they balance at m ≍ √x. "Raising one number to the m-th power
  would not help: it multiplies the error by m as well."
- **A correction to P1.3.** The product formula is not applied to the n×n Gram determinant of the
  chosen vectors. It is applied to the determinant of a *completed basis* (n vectors plus at most
  4D/b² auxiliary forms); Theorem C is a lower bound for the covolume parameter c, not for the
  norm of H. Rubinstein gives a two-line example where the two differ.
- **Remarks by others, quoted in the text.** W. Sawin and K. Pratt: in a lattice model Theorem C
  is a lower bound for covolumes of saturated sublattices of nearly full rank, i.e. a statement
  about slopes. An unrefereed report compares the uncontrolled cofactor with the class number in
  the class number formula; Rubinstein: "no such integer C has been identified, and the analogy
  is not used".

## P3.5 Theorems A, B, C as described (§11–§14; none of this is proved in the outline)

- **Seesaw (§11).** Θ_ξ(Pφ) = c_ss·L_ξφ for source forms ramified at N: the lift of a Poincaré
  series on an indefinite unitary group equals a constant times a finite combination of chains of
  m class-sum lifts between definite lattices, restricted and divided by a power of π̄_N. The set
  Φ_b is built from a set "of Behrend's type" so that no residue has two partners inside it.
- **Theorem A (§12).** Size from the Gaussian norm: a derivative of order j is charged
  s_∞(j) = log j! + j log(M/Ω), Ω the normalised period. Divisibility from the normal form: removing
  the coupling costs min(a/pʰ, κ(−pʰτ)), leaving the ramp (a/pʰ − κ(−pʰτ))₊. After Stirling the
  terms a log a, −a, −γa and a·L′/L(1, χ_d) agree between size and divisibility; the leftover
  a(log κ̄ + G₀) per lift is compensated by the choice of N, which is "pinned from below by (A) and
  from above by (B)". Exceptional primes, the ramified prime d and N are treated separately.
- **Theorem B (§13).** A second-moment bound Σ_g ‖P*gP‖²_HS ≤ (1 + 9/b⁴)(dim S)²/(deg·mass), computed
  by unfolding the Poincaré series; the mass cancels against the dimension bound; translates are
  then chosen greedily.
- **Theorem C (§14).** Complete to a basis; apply the product formula; at each ℓ-adic embedding
  read the valuation in a family twisted by a character of conductor prime to ℓ; reduce the chain
  ratio Z(1)/Z(ξ) to m one-step ratios by exchange identities (m² applications); evaluate the
  one-step ratios through partial Hecke L-values of E at integers 1 ≤ z ≤ t (Siegel–Weil only in
  Weil's convergent range, by the doubling method); bound denominators (congruence numbers) by
  Selmer groups, with a finite-level Euler system for odd classes and Taylor–Wiles-type relations
  for even classes. Named as the deepest input and "the one non-classical input": Galois
  representations attached to automorphic forms on definite unitary groups, built in the Lean from
  the cohomology of Shimura varieties in a weakened form.
- **His summary.** Classical: the analytic reduction, Chebyshev's principle, the mechanism of the
  local arithmetic. New: "the global object and its lower bound". "Whether the proof can be
  simplified … or a more transparent proof of Theorem C, is open."

I cannot assess §11–§14. They name their inputs but give no proofs, and several of those inputs
(Rallis inner product, Galois representations for unitary groups, Euler systems) are far outside
what this repository builds.

## P3.6 Checks run here (`src/rubinstein_checks.py`)

Each tests one displayed statement on small or toy data. They check algebra and classical facts.

| Statement | Check | Result |
|---|---|---|
| §2 example | p = 21121 is inert for d = 9239, p ≡ 2641 (mod Q), p³ ≡ 1 (mod Q) | holds |
| Lemma 6.1 | α^p − F_p(α) ∈ p·ℤ[ζ₁₆, √−7] for random α, p = 3, 5, 13 (exact arithmetic) | holds in all 60 trials |
| §6 | A₁, A₅, A₉, A₁₃ = 1, −12, 3024, −4390848 | holds |
| Prop 6.4 | A_{a+p−1} ≡ A_p·A_a (mod p) and the formula for A_p, p ∈ {3,5,7,11,13,17,29,37}, a ≤ 420 | holds |
| Remark 6.5 | 157 divides A_a exactly for a ≡ 101 (mod 156); no split prime below 157 divides any A_a | a = 101, 257, 413 up to 420; none of the 16 split primes below 157 |
| (7.11) | L′/L(1, χ_d) = γ + log 2π − (e_K/2h_K) Σ χ_d(a) log Γ(a/d), d = 4, 7, 23 | agrees to 20 digits with an independent evaluation |
| A.3 | L′/L(1, χ₂₃) − γ − 1 = −1.99934 | −1.999337 |
| (7.18), ℚ(i) | 4ϖ² = 2π² exp(γ − L′/L(1, χ₄)), ϖ the lemniscate constant | both 27.50074327208149131 |
| Prop 9.2 | the two-scale identity, exactly, on a toy case (d = 7, Q = 8, q = 32, x = 40, x₁ = 400, b = 6) | exact equality of rationals |
| (9.14)–(9.17) | m·rem ≤ 7E + 4δ/D from the two bounds, 2000 random cases | never violated |
| §6 | p⁴ ≡ 1 (mod 80), p⁶ ≡ 1 (mod 63), φ(80)/4 = 8, φ(63)/6 = 6, lcm = 5040 | holds |

Notes. The two-scale check replaces each log p by an arbitrary rational weight and log x, log x₁,
log a by independent rationals, so it tests the bookkeeping and nothing analytic. The
"independent evaluation" of L′/L(1, χ) uses the digamma function and the first Stieltjes constants
of the Hurwitz zeta function. In the extraction the Chowla–Selberg example reads as ω_CS = √2·ϖ;
the numbers show the intended statement is ω_CS = 2ϖ.

Not checked: anything in §4, §8, §11–§14; the worked examples A.3–A.6 (three classes of ℚ(√−23),
a chain of lifts, rank-two lattices, the Siegel–Weil identity for the nine classes of a genus),
which would need CM elliptic curves over a cubic field.

## P3.7 What reading the whole text changes

- P1.2 described the analytic half after Holtz. Rubinstein's version is simpler in two places
  (no sampling; no large sieve) and I now regard P3.2 as the better description.
- P1.3 said the Gram determinant is bounded "below by the product formula". That is too short:
  see the correction in P3.4.
- The division of labour is clearer. Everything from the criterion to "A, B, C ⇒ RH" is a few
  pages of classical mathematics that a reader can follow, and the parts I checked hold. All of
  the difficulty sits in Theorem C, and to a lesser extent A and B, which exist as checked formal
  proofs and as outlines, not yet as mathematics that people have read.
- For this repository's question "could this be derived more simply?": the outline itself lists
  that as open, and names the specific obstacle in §9: any single integer whose inert-prime part
  is all but a proportion x^{−1/2} of it would give the bound at once, and "no number we know
  comes close" (the lemniscate numbers stay near one half, as in P2).
