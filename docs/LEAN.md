# Lean formalisation: status

**Summary.** Two files out of about fifty have a Lean 4 counterpart, in `lean/RiemannLean/`:
file 01 (continuation and the functional equation) completely, and file 02 (order one and the
Hadamard product) up to the point where Hadamard's factorisation theorem is needed. Everything
compiles with Lean 4.38.0-rc2 against the Mathlib revision pinned by TauCeti, with no `sorry`, and each of the 25 named theorems depends only on
Lean's three standard axioms (`propext`, `Classical.choice`, `Quot.sound`). **Nothing else in this
repository is formally verified here.** Much of the classical chain is, however, already formalised
in other public libraries; `docs/LEAN-MAP.md` lists what was found where, and which write-ups have
no formal counterpart anywhere we looked. Formal work in this repository is from now on aimed at
those gaps, not at restating what exists.

**Dependency.** The project requires the TauCeti library (which supplies, among much else,
Hadamard's factorisation and the Hadamard product for ξ) so that gap-filling proofs can build on
it. Its prebuilt cache is not downloaded; the modules actually imported are compiled from source,
which can take an hour.

**What "formalised" means here, precisely.** Mathlib already contains the Riemann zeta function, its
continuation and its functional equation. So for most of file 01 the Lean file *states* the claim in
the form the write-up uses and *derives it from Mathlib's theorems*. That confirms the statements are
true as written. It does not check the prose proofs in `docs/01-…md` line by line: where Mathlib
proves a result by a different route, the route in the write-up remains unchecked.

## File 01

| Claim in file 01 | Lean name | How it is proved in Lean |
|---|---|---|
| Lemma 1: θ(1/x) = √x·θ(x) | `theta_inv` | from Mathlib's Poisson-summation identity for Gaussians (same route as the write-up) |
| θ = 1 + 2ψ | `theta_eq` | proved here (splitting the sum over ℤ; summability by comparison with a geometric series) |
| Equation (1): ψ(1/x) = √x·ψ(x) + (√x − 1)/2 | `psi_inv` | proved here from the two lines above |
| Lemma 2: π^{−s/2}Γ(s/2)ζ(s) = ∫₀^∞ ψ(x)x^{s/2−1}dx for Re s > 1 | `mellin_psi` | proved here from Mathlib's term-by-term Mellin lemma (same route as the write-up) |
| The Mellin integrand of ψ is integrable on (0, ∞) for Re s > 1 | `integrableOn_mellin_psi` | proved here (a non-integrable integrand would give integral 0, but the value Γ-factor·ζ(s) is non-zero) |
| Substitution x → 1/x on (0, 1] | `integral_Ioc_eq_integral_Ioi_inv` | proved here from Mathlib's Mellin inversion lemma |
| **Formula (2)** for Re s > 1: Λ(s) = 1/(s(s−1)) + ∫₁^∞ ψ(x)(x^{s/2−1} + x^{−(s+1)/2})dx | `formula_two` | proved here, **following the write-up's derivation** (split at 1, substitute, use equation (1), integrate the two pure powers) |
| The right side of (2) is unchanged under s ↦ 1−s | `formula_two_rhs_symm` | proved here (algebra) |
| ψ(x) ≤ e^{−πx}/(1 − e^{−π}) for x ≥ 1 | `psi_le` | proved here (comparison with a geometric series) |
| Λ(s) = π^{−s/2}Γ(s/2)ζ(s) away from the poles of Γ(s/2) | `completed_eq` | unfolding Mathlib's definition |
| Theorem 1: Λ(1−s) = Λ(s) | `functional_equation` | **Mathlib's theorem, restated** |
| Simple pole at 1 with residue 1; ζ(0) = −½; ζ(−2k) = 0 | `zeta_residue_one`, `zeta_zero`, `zeta_trivial_zeros` | **Mathlib's theorems, restated** |
| Corollary: ξ entire | `xi_differentiable` | proved here from Mathlib's pole-free Λ₀ |
| ξ(s) = ½s(s−1)Λ(s) for s ≠ 0, 1 | `xi_eq` | proved here |
| ξ(1−s) = ξ(s); ξ(0) = ξ(1) = ½ | `xi_one_sub`, `xi_zero`, `xi_one` | proved here |
| ξ(s̄) = conj ξ(s); ξ real on the real axis and on Re s = ½ | `xi_conj`, `xi_real_axis_real`, `xi_critical_line_real` | proved here, using Mathlib's conjugation symmetry of Λ |
| Zeros of ξ = zeros of ζ other than the trivial ones | `xi_eq_zero_iff` | proved here |

| The integral in (2) converges for every s and is an entire function of s | `mellinConvergent_psiTail`, `differentiable_J`, `J_eq_integral` | proved here from Mathlib's Mellin-transform lemmas, using `psi_le` |
| **Formula (2) for every s ≠ 0, 1** | `formula_two_all` (pole-free form: `completedZeta₀_eq_J`) | proved here: `formula_two` plus the identity theorem |
| The functional equation, derived from (2) as in the write-up | `functional_equation_from_formula_two` | proved here (the integral is symmetric) |
| ξ(s) = ½ + ½s(s−1)·I(s), I the integral of (2) | `xi_eq_integral` | proved here |

**Not formalised from file 01.** The write-up's derivations of ζ(0) = −½ and of the trivial zeros
*from formula (2)*; the facts themselves are checked through Mathlib.

**A caveat on independence.** `formula_two_all` extends (2) from Re s > 1 by the identity theorem,
comparing with Mathlib's Λ₀, whose analyticity Mathlib proves by its own route. So the write-up's
route is checked step by step, but the final chain still leans on Mathlib's continuation for the
*definition* of ζ outside Re s > 1.

## File 02

| Claim in file 02 | Lean name | How it is proved in Lean |
|---|---|---|
| Lemma 3: every zero of ξ has 0 ≤ Re ≤ 1 | `xi_ne_zero_of_one_lt_re`, `xi_zero_re_mem_Icc` | proved here from Mathlib's non-vanishing of ζ for Re s > 1 and ξ(1−s) = ξ(s) |
| x^a ≤ a^a·e^x for a, x > 0 | `rpow_le_mul_exp` | proved here |
| Bound for the integral I(s) when Re s ≥ ½ | `norm_integral_le` | proved here |
| **Theorem 2:** there is A with \|ξ(s)\| ≤ A·exp(4\|s\| log\|s\|) for \|s\| ≥ 2 | `xi_growth` | proved here, same plan as the write-up (bound for Re s ≥ ½, then reflect) |

The Lean proof of Theorem 2 takes a shorter path than the write-up at one point: it bounds x^{σ/2}
by (σ/2)^{σ/2}·e^x directly and never mentions the Gamma function, so the write-up's intermediate
estimates \|I(s)\| ≤ 3π^{−σ/2}Γ(σ/2) and Γ(a) ≤ 2(2a)^a are **not** checked. The constant A is
½ + 2c₀/(1 − e^{−π}) with c₀ = ∫₁^∞ e^{−(π−1)x}dx.

**The rest of file 02 exists elsewhere, and is not repeated here.** Hadamard's factorisation
theorem is not in Mathlib, but it is in TauCeti (`TauCeti.hadamard_of_orderLE_one`), together with
the product for ξ (`TauCeti.LFunctions.zetaEntireCompletion_hadamard`), infinitely many zeros
(`infinite_support_zetaZeroMult`) and ξ'/ξ(1) = 1 + γ/2 − ½ log 4π (`logDeriv_riemannXi_one`).
These were read in the TauCeti sources and its Hadamard modules compiled here without error; no
axiom check was run on them here. Riemann's symmetric product formula (Theorem 3) was not found.

**Two technical remarks.**

- ξ is defined in Lean as (s(s−1)Λ₀(s) + 1)/2 with Mathlib's pole-free Λ₀, so that it is defined at
  0 and 1; `xi_eq` shows this is ½s(s−1)Λ(s) elsewhere.
- Mathlib's `mellin` is a Bochner integral, which is 0 by convention when the integrand is not
  integrable. `mellin_psi` therefore asserts the value of the integral; integrability is implied by
  the lemma used but is not stated separately.

**What the formalisation found.** No error in the statements of file 01 or in Lemma 3 and Theorem 2 of file 02. One thing the write-up
skips: it splits ∫₀^∞ at 1 without saying why each piece is integrable; Lean required that
(`integrableOn_mellin_psi` and the three integrability facts inside `formula_two`).

**Reproducing.** From `lean/`: run `./setup.sh` (installs Lean, downloads the prebuilt Mathlib, about
8 GB, and builds). `lake env lean RiemannLean/Axioms.lean` prints the axioms each theorem uses.
The directory `lean/.lake` is not committed.
