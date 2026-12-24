import RiemannLean.Entire
import Mathlib.MeasureTheory.Integral.ExpDecay
import Mathlib.Analysis.Real.Pi.Bounds

open Complex MeasureTheory Set
open scoped Real

namespace RiemannLean

/-! ## Lemma 3: zeros of ξ lie in the closed strip -/

theorem xi_ne_zero_of_one_lt_re {s : ℂ} (hs : 1 < s.re) : xi s ≠ 0 := by
  have hz := riemannZeta_ne_zero_of_one_lt_re hs
  have ht : ∀ n : ℕ, s ≠ -2 * (n + 1) := by
    intro n h
    have hre : ((-2 : ℂ) * ((n : ℂ) + 1)).re = -2 * ((n : ℝ) + 1) := by simp
    rw [h, hre] at hs
    linarith [Nat.cast_nonneg (α := ℝ) n]
  exact fun h ↦ hz ((xi_eq_zero_iff ht).mp h)

theorem xi_zero_re_mem_Icc {s : ℂ} (h : xi s = 0) : 0 ≤ s.re ∧ s.re ≤ 1 := by
  constructor
  · by_contra hneg
    rw [not_le] at hneg
    have : 1 < (1 - s).re := by simp; linarith
    exact xi_ne_zero_of_one_lt_re this (by rw [xi_one_sub]; exact h)
  · by_contra hgt
    rw [not_le] at hgt
    exact xi_ne_zero_of_one_lt_re hgt h

/-! ## Theorem 2: growth of ξ -/

lemma rpow_le_mul_exp {a x : ℝ} (ha : 0 < a) (hx : 0 < x) : x ^ a ≤ a ^ a * Real.exp x := by
  rw [Real.rpow_def_of_pos hx, Real.rpow_def_of_pos ha, ← Real.exp_add]
  apply Real.exp_le_exp.mpr
  have h := Real.log_le_sub_one_of_pos (div_pos hx ha)
  rw [Real.log_div hx.ne' ha.ne'] at h
  have h2 : (Real.log x - Real.log a) * a ≤ (x / a - 1) * a := mul_le_mul_of_nonneg_right h ha.le
  have h3 : (x / a - 1) * a = x - a := by field_simp
  rw [h3] at h2
  linarith

/-- The constant `∫₁^∞ e^{-(π-1)x} dx`. -/
noncomputable def c0 : ℝ := ∫ x in Ioi (1 : ℝ), Real.exp (-(π - 1) * x)

lemma c0_nonneg : 0 ≤ c0 :=
  setIntegral_nonneg measurableSet_Ioi fun _ _ ↦ (Real.exp_pos _).le

lemma kpos : 0 < 1 - Real.exp (-π) := by
  have : Real.exp (-π) < 1 := by rw [Real.exp_lt_one_iff]; linarith [Real.pi_pos]
  linarith

lemma norm_integral_le {s : ℂ} (hs : 1 / 2 ≤ s.re) :
    ‖∫ t in Ioi (1 : ℝ), (psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2))‖ ≤
      2 / (1 - Real.exp (-π)) * (s.re / 2) ^ (s.re / 2) * c0 := by
  set a := s.re / 2 with ha_def
  have ha : 0 < a := by rw [ha_def]; linarith
  have hπ : 0 < π - 1 := by linarith [Real.pi_gt_three]
  have hg : IntegrableOn (fun x : ℝ ↦ 2 / (1 - Real.exp (-π)) * a ^ a * Real.exp (-(π - 1) * x))
      (Ioi 1) := (exp_neg_integrableOn_Ioi 1 hπ).const_mul _
  have key : ∀ᵐ t ∂(volume.restrict (Ioi (1 : ℝ))),
      ‖(psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2))‖ ≤
        2 / (1 - Real.exp (-π)) * a ^ a * Real.exp (-(π - 1) * t) := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
    have ht1 : (1 : ℝ) ≤ t := le_of_lt ht
    have ht0 : 0 < t := zero_lt_one.trans ht
    rw [norm_mul, norm_real, Real.norm_of_nonneg (psi_nonneg t)]
    have n1 : ‖(t : ℂ) ^ (s / 2 - 1)‖ = t ^ (a - 1) := by
      rw [norm_cpow_eq_rpow_re_of_pos ht0]; congr 1; simp [ha_def]
    have n2 : ‖(t : ℂ) ^ (-(s + 1) / 2)‖ = t ^ (-(s.re + 1) / 2) := by
      rw [norm_cpow_eq_rpow_re_of_pos ht0]; congr 1; simp
    have b1 : t ^ (a - 1) ≤ t ^ a := Real.rpow_le_rpow_of_exponent_le ht1 (by linarith)
    have b2 : t ^ (-(s.re + 1) / 2) ≤ t ^ a :=
      Real.rpow_le_rpow_of_exponent_le ht1 (by rw [ha_def]; linarith)
    have b3 := rpow_le_mul_exp ha ht0
    have b4 := psi_le ht1
    have hsum : ‖(t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2)‖ ≤ 2 * (a ^ a * Real.exp t) := by
      refine (norm_add_le _ _).trans ?_
      rw [n1, n2]
      linarith
    calc psi t * ‖(t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2)‖
        ≤ (Real.exp (-π * t) / (1 - Real.exp (-π))) * (2 * (a ^ a * Real.exp t)) :=
          mul_le_mul b4 hsum (norm_nonneg _) (div_nonneg (Real.exp_pos _).le kpos.le)
      _ = 2 / (1 - Real.exp (-π)) * a ^ a * Real.exp (-(π - 1) * t) := by
          rw [show -(π - 1) * t = -π * t + t by ring, Real.exp_add]
          ring
  have := norm_integral_le_of_norm_le hg key
  rw [integral_const_mul] at this
  exact this

/-- The constant in the growth bound. -/
noncomputable def K0 : ℝ := 2 / (1 - Real.exp (-π)) * c0

lemma K0_nonneg : 0 ≤ K0 := mul_nonneg (div_nonneg zero_le_two kpos.le) c0_nonneg

lemma xi_bound_right {s : ℂ} (hs : 1 / 2 ≤ s.re) (hr : 2 ≤ ‖s‖) :
    ‖xi s‖ ≤ (1 / 2 + K0) * ‖s‖ ^ (‖s‖ + 1) := by
  set r := ‖s‖ with hr_def
  have hI := norm_integral_le hs
  have ha0 : 0 < s.re / 2 := by linarith
  have har : s.re / 2 ≤ r / 2 := by have := re_le_norm s; linarith
  have h1 : (s.re / 2) ^ (s.re / 2) ≤ r ^ (r / 2) :=
    (Real.rpow_le_rpow ha0.le (by linarith) ha0.le).trans
      (Real.rpow_le_rpow_of_exponent_le (by linarith) har)
  have hn : ‖s * (s - 1) / 2‖ ≤ r ^ 2 := by
    have h2 : ‖s - 1‖ ≤ r + 1 := by simpa using norm_sub_le s 1
    rw [norm_div, norm_mul]
    simp only [Complex.norm_ofNat]
    nlinarith [norm_nonneg s, norm_nonneg (s - 1)]
  have hpow : r ^ 2 * r ^ (r / 2) ≤ r ^ (r + 1) := by
    rw [← Real.rpow_natCast r 2, ← Real.rpow_add (by linarith)]
    exact Real.rpow_le_rpow_of_exponent_le (by linarith) (by push_cast; linarith)
  have hone : (1 : ℝ) ≤ r ^ (r + 1) := Real.one_le_rpow (by linarith) (by linarith)
  have hk : 0 ≤ 2 / (1 - Real.exp (-π)) := div_nonneg zero_le_two kpos.le
  have hI' : ‖∫ t in Ioi (1 : ℝ), (psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2))‖ ≤
      2 / (1 - Real.exp (-π)) * r ^ (r / 2) * c0 :=
    hI.trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h1 hk) c0_nonneg)
  rw [xi_eq_integral]
  have step1 : ‖(1 : ℂ) / 2 + s * (s - 1) / 2 *
      ∫ t in Ioi (1 : ℝ), (psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2))‖ ≤
      1 / 2 + r ^ 2 * (2 / (1 - Real.exp (-π)) * r ^ (r / 2) * c0) := by
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul]
    have : ‖(1 : ℂ) / 2‖ = 1 / 2 := by simp
    rw [this]
    have := mul_le_mul hn hI' (norm_nonneg _) (sq_nonneg r)
    linarith
  refine step1.trans ?_
  have hkc : 0 ≤ 2 / (1 - Real.exp (-π)) * c0 := mul_nonneg hk c0_nonneg
  have := mul_le_mul_of_nonneg_left hpow hkc
  unfold K0
  nlinarith

/-- **Theorem 2 of file 02.** `|ξ(s)| ≤ A·exp(4|s| log|s|)` for `|s| ≥ 2`. -/
theorem xi_growth :
    ∃ A : ℝ, ∀ s : ℂ, 2 ≤ ‖s‖ → ‖xi s‖ ≤ A * Real.exp (4 * ‖s‖ * Real.log ‖s‖) := by
  refine ⟨1 / 2 + K0, fun s hr ↦ ?_⟩
  have hA : 0 ≤ 1 / 2 + K0 := by linarith [K0_nonneg]
  have hr0 : 0 < ‖s‖ := by linarith
  have hexp : Real.exp (4 * ‖s‖ * Real.log ‖s‖) = ‖s‖ ^ (4 * ‖s‖) := by
    rw [Real.rpow_def_of_pos hr0]; ring_nf
  rw [hexp]
  by_cases hs : 1 / 2 ≤ s.re
  · exact (xi_bound_right hs hr).trans (mul_le_mul_of_nonneg_left
      (Real.rpow_le_rpow_of_exponent_le (by linarith) (by linarith)) hA)
  · rw [not_le] at hs
    have hre : 1 / 2 ≤ (1 - s).re := by simp; linarith
    have hge : ‖s‖ ≤ ‖1 - s‖ := by
      rw [Complex.norm_eq_sqrt_sq_add_sq, Complex.norm_eq_sqrt_sq_add_sq]
      apply Real.sqrt_le_sqrt
      simp only [sub_re, one_re, sub_im, one_im, zero_sub, neg_sq]
      nlinarith
    have hle : ‖1 - s‖ ≤ ‖s‖ + 1 := by
      have := norm_sub_le (1 : ℂ) s
      simpa [add_comm] using this
    have h := xi_bound_right hre (hr.trans hge)
    rw [xi_one_sub] at h
    refine h.trans (mul_le_mul_of_nonneg_left ?_ hA)
    have hb : ‖1 - s‖ ≤ ‖s‖ ^ (2 : ℝ) := by
      rw [Real.rpow_two]; nlinarith
    calc ‖1 - s‖ ^ (‖1 - s‖ + 1) ≤ (‖s‖ ^ (2 : ℝ)) ^ (‖1 - s‖ + 1) :=
          Real.rpow_le_rpow (norm_nonneg _) hb (by linarith [norm_nonneg (1 - s)])
      _ = ‖s‖ ^ (2 * (‖1 - s‖ + 1)) := by rw [← Real.rpow_mul hr0.le]
      _ ≤ ‖s‖ ^ (4 * ‖s‖) := Real.rpow_le_rpow_of_exponent_le (by linarith) (by linarith)

end RiemannLean
