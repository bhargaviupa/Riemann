# Lean formalisation: status

**Summary.** One file out of about fifty has a Lean 4 counterpart: file 01 (continuation and the
functional equation), in `lean/RiemannLean/File01.lean` and `lean/RiemannLean/Formula2.lean`. It compiles against Mathlib v4.37.1 with no
`sorry`, and every theorem in it depends only on Lean's three standard axioms (`propext`,
`Classical.choice`, `Quot.sound`). **Nothing else in this repository is formally verified.**

**What "formalised" means here, precisely.** Mathlib already contains the Riemann zeta function, its
continuation and its functional equation. So for most of file 01 the Lean file *states* the claim in
the form the write-up uses and *derives it from Mathlib's theorems*. That confirms the statements are
true as written. It does not check the prose proofs in `docs/01-…md` line by line: where Mathlib
proves a result by a different route, the route in the write-up remains unchecked.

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

**Not formalised from file 01.**

- One step of the write-up's own route to the continuation: that the integral in (2) converges for
  every complex s and is an entire function of s, so that (2), proved in Lean only for Re s > 1,
  *defines* the continuation and makes the functional equation visible. The ingredients are in
  place (`formula_two`, `formula_two_rhs_symm`, `psi_le`), but holomorphy of the integral in s and the
  identity-theorem step are not done. The continuation and functional equation themselves are
  machine-checked through Mathlib's independent proof (`functional_equation`).
- Consequently the write-up's derivations of ζ(0) = −½ and of the trivial zeros *from (2)* are not
  checked; the facts themselves are (Mathlib).

**Two technical remarks.**

- ξ is defined in Lean as (s(s−1)Λ₀(s) + 1)/2 with Mathlib's pole-free Λ₀, so that it is defined at
  0 and 1; `xi_eq` shows this is ½s(s−1)Λ(s) elsewhere.
- Mathlib's `mellin` is a Bochner integral, which is 0 by convention when the integrand is not
  integrable. `mellin_psi` therefore asserts the value of the integral; integrability is implied by
  the lemma used but is not stated separately.

**What the formalisation found.** No error in the statements of file 01. One thing the write-up
skips: it splits ∫₀^∞ at 1 without saying why each piece is integrable; Lean required that
(`integrableOn_mellin_psi` and the three integrability facts inside `formula_two`).

**Reproducing.** From `lean/`: run `./setup.sh` (installs Lean, downloads the prebuilt Mathlib, about
8 GB, and builds). `lake env lean RiemannLean/Axioms.lean` prints the axioms each theorem uses.
The directory `lean/.lake` is not committed.
