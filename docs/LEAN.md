# Lean formalisation: status

**Summary.** One file out of about fifty has a Lean 4 counterpart: file 01 (continuation and the
functional equation), in `lean/RiemannLean/File01.lean`. It compiles against Mathlib v4.37.1 with no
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
| Λ(s) = π^{−s/2}Γ(s/2)ζ(s) away from the poles of Γ(s/2) | `completed_eq` | unfolding Mathlib's definition |
| Theorem 1: Λ(1−s) = Λ(s) | `functional_equation` | **Mathlib's theorem, restated** |
| Simple pole at 1 with residue 1; ζ(0) = −½; ζ(−2k) = 0 | `zeta_residue_one`, `zeta_zero`, `zeta_trivial_zeros` | **Mathlib's theorems, restated** |
| Corollary: ξ entire | `xi_differentiable` | proved here from Mathlib's pole-free Λ₀ |
| ξ(s) = ½s(s−1)Λ(s) for s ≠ 0, 1 | `xi_eq` | proved here |
| ξ(1−s) = ξ(s); ξ(0) = ξ(1) = ½ | `xi_one_sub`, `xi_zero`, `xi_one` | proved here |
| ξ(s̄) = conj ξ(s); ξ real on the real axis and on Re s = ½ | `xi_conj`, `xi_real_axis_real`, `xi_critical_line_real` | proved here, using Mathlib's conjugation symmetry of Λ |
| Zeros of ξ = zeros of ζ other than the trivial ones | `xi_eq_zero_iff` | proved here |

**Not formalised from file 01.**

- Formula (2), the representation Λ(s) = 1/(s(s−1)) + ∫₁^∞ ψ(x)(x^{s/2−1} + x^{−(s+1)/2})dx, and the
  write-up's own derivation of the continuation and functional equation from it (splitting the
  integral at 1 and substituting x → 1/x). Mathlib reaches the same conclusions through a general
  framework for such pairs of functions, so the conclusions are checked but this derivation is not.
- The bound ψ(x) ≤ C·e^{−πx} for x ≥ 1.

**Two technical remarks.**

- ξ is defined in Lean as (s(s−1)Λ₀(s) + 1)/2 with Mathlib's pole-free Λ₀, so that it is defined at
  0 and 1; `xi_eq` shows this is ½s(s−1)Λ(s) elsewhere.
- Mathlib's `mellin` is a Bochner integral, which is 0 by convention when the integrand is not
  integrable. `mellin_psi` therefore asserts the value of the integral; integrability is implied by
  the lemma used but is not stated separately.

**What the formalisation found.** No error in the statements of file 01.

**Reproducing.** From `lean/`: run `./setup.sh` (installs Lean, downloads the prebuilt Mathlib, about
8 GB, and builds). `lake env lean RiemannLean/Axioms.lean` prints the axioms each theorem uses.
The directory `lean/.lake` is not committed.
