# Which write-ups already exist as formal Lean theorems elsewhere

**What this is.** A survey, made on 24 December 2026, of two public Lean libraries against the
write-ups in this folder: Mathlib (ML) and TauCeti (TC, `github.com/TauCetiProject/TauCeti`, an
AI-written library with human-set roadmaps; revision `6126d8b4e2`).

**How far to trust it.** The survey was a text search of the library sources. Theorem names and
files were read in the sources, but nothing in this table has been compiled or axiom-checked here
unless `docs/LEAN.md` says so. "Not found" means keyword searches failed; in a library of about
79,000 files that is not proof of absence. Some TC theorems take an external bound as a hypothesis
and are therefore conditional.

FULL = same content up to notation or constants. PARTIAL = weaker, different or incomplete.

| Write-up | Status | Lean theorem(s) |
|---|---|---|
| 01 functional equation | FULL | ML; re-derived in `lean/RiemannLean/` |
| 02 Hadamard product for ξ | FULL | TC `LFunctions.zetaEntireCompletion_hadamard`, `infinite_support_zetaZeroMult`, `logDeriv_riemannXi_one`; restated in `lean/RiemannLean/File02Hadamard.lean` |
| 03 no zeros on Re s = 1 | FULL | ML `riemannZeta_ne_zero_of_one_le_re`; TC `riemannZeta_lt_zero`, `re_mem_Ioo_of_riemannZeta_eq_zero` |
| 04 N(T) | PARTIAL | TC `exists_abs_riemannZetaS_le_mul_log` (S(T) = O(log T)), a contour identity for πN(T), `abs_riemannSiegelTheta_sub_le`; the assembled formula for N(T) was not found |
| 05 explicit formula for ψ₀ | PARTIAL | TC `exists_norm_integral_riemannZeta_perron_div_sub_residue_le` (contour half); final formula not found. An explicit formula for an integrated remainder is complete (`rieszRemainder_one_eq_riemannZetaRieszZeroSide`) |
| 05b von Koch (RH ⇒ error √x log²x) | not found | only the converse direction (see E1) |
| 05b error term exp(−c√log x) | FULL for ψ | TC `Chebyshev.exists_abs_psi_sub_le_mul_exp_neg_mul_sqrt_log`; the π(x) version not found |
| 05b Riemann's formula for J(x) | not found | only the starting identity |
| 06 prime number theorem | FULL | ML `Chebyshev.isEquivalent_psi_id`, `Nat.isEquivalent_primeCounting`; Newman's Tauberian theorem in TC |
| 07 approximate functional equation, Riemann–Siegel | not found | only Hardy's Z and θ are defined |
| H1 zero-free region | FULL | TC `LFunctions.riemannZeta_zeroFreeRegion` |
| H2 Hardy 1914 | not found | |
| H4 convexity bound | FULL | TC `exists_norm_LFunction_one_half_add_mul_I_le_rpow` (σ = ½), `norm_riemannZeta_le_rademacher` (strip) |
| H5 mean square, H8 Levinson | not found | |
| H6 Littlewood oscillation | PARTIAL | ψ-version of the first step in contrapositive form; Littlewood's theorem not found |
| L0-1 Abel, Euler–Maclaurin | FULL | ML `sum_mul_eq_sub_sub_integral_mul`; TC `sum_Ioc_floor_eq_eulerMaclaurin_one`, `riemannZeta_eq_one_add_inv_sub_integral_fract` |
| L0-2 Euler product | FULL | ML `riemannZeta_eulerProduct_hasProd` and companions |
| L0-3 Poisson summation | FULL | ML `Real.tsum_eq_tsum_fourier_of_rpow_decay`, `Real.tsum_exp_neg_mul_int_sq` |
| L0-4 Gamma function | mostly FULL | ML Beta.lean (reflection, duplication, Euler limit); TC Stirling (`norm_stirlingRemainder_lt`), digamma series; Weierstrass product only partially |
| L0-5 Mellin, Perron | near FULL | ML `mellinInv_mellin_eq`; TC `norm_truncatedPerronKernel_sub_step_le` (without the min(1, ·) refinement) |
| L0-6 Phragmén–Lindelöf | FULL except three circles | ML `PhragmenLindelof.vertical_strip`, three lines; TC polynomial-growth version |
| L0-7 Jensen, Borel–Carathéodory | FULL | ML `AnalyticOnNhd.circleAverage_log_norm`, `Complex.borelCaratheodory`; TC `sum_divisor_le_log_div_log` |
| L0-8 Hadamard factorisation | FULL | TC `hadamard_of_orderLE_one`, `finite_order_hadamard` |
| E1 RH equivalences | PARTIAL | TC `riemannHypothesis_of_eventually_psi_sub_le_rpow` (prime error ⇒ RH, one-sided), `riemannHypothesis_iff_liCoeff_nonneg` (Li); Mertens-function version not found |
| E2, E3 (de Bruijn–Newman) | not found | |
| E4 Mertens' theorems | FULL | TC `tendsto_prod_primesLE_one_sub_inv_inv_div_log`; Grönwall, Nicolas, Robin not found |
| Q2 pair correlation, S1 Selberg trace formula | not found | |
| F1 function fields | genus 1 only | TC `WeierstrassCurve.hasse_bound`; general curves not found |

**Cheapest gaps to close** (judgement, not checked): assembling N(T) = θ(T)/π + 1 + S(T) for file
04 from the three TC pieces; combining the contour half of the explicit formula with a Perron
estimate for file 05.
