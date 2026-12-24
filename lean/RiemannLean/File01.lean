import Mathlib.NumberTheory.Harmonic.ZetaAsymp
import Mathlib.Analysis.SpecialFunctions.Gaussian.PoissonSummation

open Complex ComplexConjugate Filter Topology
open Real (pi)
open scoped Real

namespace RiemannLean

/-! ## Lemma 1: theta inversion -/

/-- `θ(x) = ∑_{n ∈ ℤ} exp(-π n² x)`. -/
noncomputable def theta (x : ℝ) : ℝ := ∑' n : ℤ, Real.exp (-π * x * (n : ℝ) ^ 2)

/-- `ψ(x) = ∑_{n ≥ 1} exp(-π n² x)`. -/
noncomputable def psi (x : ℝ) : ℝ := ∑' n : ℕ, Real.exp (-π * x * ((n : ℝ) + 1) ^ 2)

lemma summable_psi {x : ℝ} (hx : 0 < x) :
    Summable fun n : ℕ ↦ Real.exp (-π * x * ((n : ℝ) + 1) ^ 2) := by
  have hr : 0 < π * x := mul_pos Real.pi_pos hx
  have h := Real.summable_pow_mul_exp_neg_nat_mul 0 hr
  simp only [pow_zero, one_mul] at h
  refine Summable.of_nonneg_of_le (fun n ↦ (Real.exp_pos _).le) (fun n ↦ ?_) h
  apply Real.exp_le_exp.mpr
  have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  nlinarith [mul_nonneg hr.le hn, mul_nonneg hr.le (sq_nonneg (n : ℝ))]

theorem theta_eq {x : ℝ} (hx : 0 < x) : theta x = 1 + 2 * psi x := by
  have h1 := summable_psi hx
  have e1 : ∀ n : ℕ, Real.exp (-π * x * (((n + 1 : ℕ) : ℤ) : ℝ) ^ 2) =
      Real.exp (-π * x * ((n : ℝ) + 1) ^ 2) := fun n ↦ by
    simp only [Nat.cast_add, Nat.cast_one, Int.cast_add, Int.cast_natCast, Int.cast_one]
  have e2 : ∀ n : ℕ, Real.exp (-π * x * ((-((n : ℤ) + 1) : ℤ) : ℝ) ^ 2) =
      Real.exp (-π * x * ((n : ℝ) + 1) ^ 2) := fun n ↦ by
    simp only [Int.cast_neg, Int.cast_add, Int.cast_natCast, Int.cast_one, neg_sq]
  have h0 : Summable fun n : ℕ ↦ Real.exp (-π * x * ((n : ℤ) : ℝ) ^ 2) := by
    rw [← summable_nat_add_iff 1]
    exact h1.congr fun n ↦ (e1 n).symm
  have hneg : Summable fun n : ℕ ↦ Real.exp (-π * x * ((-((n : ℤ) + 1) : ℤ) : ℝ) ^ 2) :=
    h1.congr fun n ↦ (e2 n).symm
  have hf : theta x = ∑' n : ℕ, Real.exp (-π * x * ((n : ℤ) : ℝ) ^ 2) +
      ∑' n : ℕ, Real.exp (-π * x * ((-((n : ℤ) + 1) : ℤ) : ℝ) ^ 2) :=
    tsum_of_nat_of_neg_add_one (f := fun n : ℤ ↦ Real.exp (-π * x * (n : ℝ) ^ 2)) h0 hneg
  have hz : ∑' n : ℕ, Real.exp (-π * x * ((n : ℤ) : ℝ) ^ 2) = 1 + psi x := by
    have := h0.tsum_eq_zero_add
    rw [this, psi, tsum_congr e1]
    simp
  have hn : ∑' n : ℕ, Real.exp (-π * x * ((-((n : ℤ) + 1) : ℤ) : ℝ) ^ 2) = psi x := by
    rw [psi, tsum_congr e2]
  rw [hf, hz, hn]
  ring

theorem theta_inv {x : ℝ} (hx : 0 < x) : theta (1 / x) = Real.sqrt x * theta x := by
  have h := Real.tsum_exp_neg_mul_int_sq hx
  have hx' : 0 < x ^ (1 / 2 : ℝ) := Real.rpow_pos_of_pos hx _
  have e : theta (1 / x) = ∑' n : ℤ, Real.exp (-π / x * (n : ℝ) ^ 2) := by
    unfold theta
    congr 1 with n
    congr 1
    ring
  rw [e, Real.sqrt_eq_rpow, theta, h]
  field_simp

/-- Equation (1) of file 01. -/
theorem psi_inv {x : ℝ} (hx : 0 < x) :
    psi (1 / x) = Real.sqrt x * psi x + (Real.sqrt x - 1) / 2 := by
  have h := theta_inv hx
  rw [theta_eq hx, theta_eq (one_div_pos.mpr hx)] at h
  linarith

/-! ## Lemma 2: Mellin representation for `Re s > 1` -/

theorem mellin_psi {s : ℂ} (hs : 1 < s.re) :
    mellin (fun t ↦ (psi t : ℂ)) (s / 2) = (π : ℂ) ^ (-s / 2) * Gamma (s / 2) * riemannZeta s := by
  have hs0 : 0 < s.re := zero_lt_one.trans hs
  have hF : ∀ t ∈ Set.Ioi (0 : ℝ), HasSum (fun i : ℕ ↦ if (i : ℝ) + 1 = 0 then 0
      else (1 : ℂ) * Real.exp (-π * ((i : ℝ) + 1) ^ 2 * t)) (psi t : ℂ) := by
    intro t ht
    have h := (summable_psi ht).hasSum
    have h' : HasSum (fun i : ℕ ↦ ((Real.exp (-π * t * ((i : ℝ) + 1) ^ 2) : ℝ) : ℂ)) (psi t : ℂ) :=
      hasSum_ofReal.mpr h
    convert h' using 2 with i
    have : (i : ℝ) + 1 ≠ 0 := by positivity
    simp only [this, ite_false, one_mul]
    congr 2
    ring
  have hsum : Summable fun i : ℕ ↦ ‖(1 : ℂ)‖ / |(i : ℝ) + 1| ^ s.re := by
    have := (Real.summable_one_div_nat_add_rpow 1 s.re).mpr hs
    simpa using this
  have key := hasSum_mellin_pi_mul_sq (a := fun _ : ℕ ↦ (1 : ℂ)) (r := fun i : ℕ ↦ (i : ℝ) + 1)
    hs0 hF hsum
  rw [← key.tsum_eq, zeta_eq_tsum_one_div_nat_add_one_cpow hs, ← Gammaℝ_def, ← tsum_mul_left]
  congr 1 with i
  rw [abs_of_nonneg (by positivity)]
  push_cast
  ring

/-! ## Theorem 1 -/

theorem completed_eq {s : ℂ} (hs : Gammaℝ s ≠ 0) :
    completedRiemannZeta s = (π : ℂ) ^ (-s / 2) * Gamma (s / 2) * riemannZeta s := by
  have h0 : s ≠ 0 := by
    rintro rfl
    exact hs (Gammaℝ_eq_zero_iff.mpr ⟨0, by simp⟩)
  rw [riemannZeta_def_of_ne_zero h0, ← Gammaℝ_def, mul_div_cancel₀ _ hs]

theorem functional_equation (s : ℂ) :
    completedRiemannZeta (1 - s) = completedRiemannZeta s :=
  completedRiemannZeta_one_sub s

/-! ## Corollary: the function ξ -/

/-- `ξ(s) = ½ s (s-1) Λ(s)`, written through the pole-free `Λ₀` so that it is defined everywhere. -/
noncomputable def xi (s : ℂ) : ℂ := (s * (s - 1) * completedRiemannZeta₀ s + 1) / 2

theorem xi_eq {s : ℂ} (h0 : s ≠ 0) (h1 : s ≠ 1) :
    xi s = s * (s - 1) * completedRiemannZeta s / 2 := by
  have h1' : (1 : ℂ) - s ≠ 0 := sub_ne_zero.mpr (Ne.symm h1)
  rw [xi, completedRiemannZeta_eq]
  field_simp
  ring

theorem xi_differentiable : Differentiable ℂ xi := by
  have h := differentiable_completedZeta₀
  unfold xi
  fun_prop

theorem xi_one_sub (s : ℂ) : xi (1 - s) = xi s := by
  simp only [xi, completedRiemannZeta₀_one_sub]
  ring

theorem xi_zero : xi 0 = 1 / 2 := by simp [xi]

theorem xi_one : xi 1 = 1 / 2 := by simp [xi]

theorem xi_conj (s : ℂ) : xi (conj s) = conj (xi s) := by
  have h2 : conj (2 : ℂ) = 2 := map_ofNat _ 2
  by_cases h0 : s = 0
  · subst h0; simp [xi_zero, h2]
  by_cases h1 : s = 1
  · subst h1; simp [xi_one, h2]
  have h0' : conj s ≠ 0 := by simpa using h0
  have h1' : conj s ≠ 1 := by
    intro h; apply h1; simpa using congrArg conj h
  rw [xi_eq h0 h1, xi_eq h0' h1', completedRiemannZeta_conj]
  simp [h2]

/-- `ξ` is real on the critical line. -/
theorem xi_critical_line_real (t : ℝ) : (xi (1 / 2 + t * I)).im = 0 := by
  have h2 : conj (2 : ℂ) = 2 := map_ofNat _ 2
  have h : conj (1 / 2 + t * I : ℂ) = 1 - (1 / 2 + t * I) := by
    simp [h2]; ring
  have := xi_conj (1 / 2 + t * I)
  rw [h, xi_one_sub] at this
  exact conj_eq_iff_im.mp this.symm

/-- `ξ` is real on the real axis. -/
theorem xi_real_axis_real (x : ℝ) : (xi x).im = 0 := by
  have := xi_conj x
  rw [conj_ofReal] at this
  exact conj_eq_iff_im.mp this.symm

/-- Away from the trivial zeros, the zeros of `ξ` are exactly the zeros of `ζ`. -/
theorem xi_eq_zero_iff {s : ℂ} (hs : ∀ n : ℕ, s ≠ -2 * (n + 1)) :
    xi s = 0 ↔ riemannZeta s = 0 := by
  by_cases h0 : s = 0
  · subst h0; simp [xi_zero, riemannZeta_zero]
  by_cases h1 : s = 1
  · subst h1; simp [xi_one, riemannZeta_one_ne_zero]
  have hG : Gammaℝ s ≠ 0 := by
    intro h
    obtain ⟨n, hn⟩ := Gammaℝ_eq_zero_iff.mp h
    rcases n with _ | n
    · exact h0 (by simpa using hn)
    · exact hs n (by rw [hn]; push_cast; ring)
  rw [xi_eq h0 h1, riemannZeta_def_of_ne_zero h0]
  have h1' : s - 1 ≠ 0 := sub_ne_zero.mpr h1
  simp [h0, h1', hG]

/-! ## Statements of Theorem 1 about ζ itself (all from Mathlib) -/

theorem zeta_residue_one : Tendsto (fun s ↦ (s - 1) * riemannZeta s) (𝓝[≠] 1) (𝓝 1) :=
  riemannZeta_residue_one

theorem zeta_differentiable_away_from_one {s : ℂ} (hs : s ≠ 1) :
    DifferentiableAt ℂ riemannZeta s := differentiableAt_riemannZeta hs

theorem zeta_zero : riemannZeta 0 = -1 / 2 := riemannZeta_zero

theorem zeta_trivial_zeros (n : ℕ) : riemannZeta (-2 * (n + 1)) = 0 :=
  riemannZeta_neg_two_mul_nat_add_one n

end RiemannLean
