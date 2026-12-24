import RiemannLean.File01
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals

open Complex MeasureTheory Set
open scoped Real

namespace RiemannLean

/-- For `Re s > 1` the Mellin integrand of `ψ` is integrable on `(0, ∞)`. -/
lemma integrableOn_mellin_psi {s : ℂ} (hs : 1 < s.re) :
    IntegrableOn (fun t : ℝ ↦ (t : ℂ) ^ (s / 2 - 1) * (psi t : ℂ)) (Ioi 0) := by
  by_contra h
  have h0 : mellin (fun t ↦ (psi t : ℂ)) (s / 2) = 0 := by
    simp only [mellin, smul_eq_mul]
    exact integral_undef h
  rw [mellin_psi hs] at h0
  have h1 : (π : ℂ) ^ (-s / 2) ≠ 0 := by
    simp [cpow_eq_zero_iff, Real.pi_ne_zero]
  have h2 : Gamma (s / 2) ≠ 0 :=
    Gamma_ne_zero_of_re_pos (by simp only [div_ofNat_re]; linarith)
  exact mul_ne_zero (mul_ne_zero h1 h2) (riemannZeta_ne_zero_of_one_lt_re hs) h0

/-- Substitution `x = 1/t` on `(0, 1]`. -/
lemma integral_Ioc_eq_integral_Ioi_inv (g : ℝ → ℂ) (z : ℂ) :
    ∫ t in Ioc (0 : ℝ) 1, (t : ℂ) ^ (z - 1) * g t =
      ∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (-z - 1) * g t⁻¹ := by
  set f : ℝ → ℂ := (Ioc (0 : ℝ) 1).indicator g with hf
  have hA : mellin f z = ∫ t in Ioc (0 : ℝ) 1, (t : ℂ) ^ (z - 1) * g t := by
    have : ∀ t : ℝ, (t : ℂ) ^ (z - 1) • f t =
        (Ioc (0 : ℝ) 1).indicator (fun t : ℝ ↦ (t : ℂ) ^ (z - 1) * g t) t := by
      intro t
      by_cases ht : t ∈ Ioc (0 : ℝ) 1 <;> simp [hf, ht]
    simp only [mellin, this]
    rw [setIntegral_indicator measurableSet_Ioc]
    congr 2
    ext t
    simp only [mem_inter_iff, mem_Ioi, mem_Ioc]
    tauto
  have hB : mellin (fun t ↦ f t⁻¹) (-z) = ∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (-z - 1) * g t⁻¹ := by
    have : ∀ t ∈ Ioi (0 : ℝ), (t : ℂ) ^ (-z - 1) • f t⁻¹ =
        (Ici (1 : ℝ)).indicator (fun t : ℝ ↦ (t : ℂ) ^ (-z - 1) * g t⁻¹) t := by
      intro t ht
      have ht0 : (0 : ℝ) < t := ht
      have hiff : t⁻¹ ∈ Ioc (0 : ℝ) 1 ↔ t ∈ Ici (1 : ℝ) := by
        simp only [mem_Ioc, mem_Ici, inv_pos, ht0, true_and]
        exact inv_le_one₀ ht0
      by_cases h1 : t ∈ Ici (1 : ℝ)
      · simp [hf, hiff.mpr h1, h1]
      · have : t⁻¹ ∉ Ioc (0 : ℝ) 1 := fun h ↦ h1 (hiff.mp h)
        simp [hf, this, h1]
    rw [mellin, setIntegral_congr_fun measurableSet_Ioi this,
      setIntegral_indicator measurableSet_Ici, ← integral_Ici_eq_integral_Ioi]
    congr 2
    ext t
    simp only [mem_inter_iff, mem_Ioi, mem_Ici]
    constructor
    · exact fun h ↦ h.2
    · exact fun h ↦ ⟨lt_of_lt_of_le zero_lt_one h, h⟩
  rw [← hA, ← hB, mellin_comp_inv, neg_neg]

/-- **Formula (2) of file 01**, for `Re s > 1`. -/
theorem formula_two {s : ℂ} (hs : 1 < s.re) :
    completedRiemannZeta s = 1 / (s * (s - 1)) +
      ∫ t in Ioi (1 : ℝ), (psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2)) := by
  have hs0 : s ≠ 0 := fun h ↦ by simp [h] at hs; linarith
  have hs1 : s - 1 ≠ 0 := fun h ↦ by
    have : s = 1 := sub_eq_zero.mp h
    simp [this] at hs
  have hI := integrableOn_mellin_psi hs
  have hI1 : IntegrableOn (fun t : ℝ ↦ (t : ℂ) ^ (s / 2 - 1) * (psi t : ℂ)) (Ioi 1) :=
    hI.mono_set (Ioi_subset_Ioi zero_le_one)
  have hI0 : IntegrableOn (fun t : ℝ ↦ (t : ℂ) ^ (s / 2 - 1) * (psi t : ℂ)) (Ioc 0 1) :=
    hI.mono_set Ioc_subset_Ioi_self
  have hsplit : mellin (fun t ↦ (psi t : ℂ)) (s / 2) =
      (∫ t in Ioc (0 : ℝ) 1, (t : ℂ) ^ (s / 2 - 1) * (psi t : ℂ)) +
        ∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (s / 2 - 1) * (psi t : ℂ) := by
    simp only [mellin, smul_eq_mul]
    rw [← Ioc_union_Ioi_eq_Ioi (zero_le_one' ℝ),
      setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi hI0 hI1]
  have hI2 : IntegrableOn (fun t : ℝ ↦ (t : ℂ) ^ (-(s + 1) / 2) * (psi t : ℂ)) (Ioi 1) := by
    have hb : IntegrableOn (fun t : ℝ ↦ (t : ℂ) ^ (-s + 1 / 2) *
        ((t : ℂ) ^ (s / 2 - 1) * (psi t : ℂ))) (Ioi 1) := by
      refine Integrable.bdd_mul (c := 1) hI1 ?_ ?_
      · refine ContinuousOn.aestronglyMeasurable (fun t ht ↦ ?_) measurableSet_Ioi
        exact (continuousAt_ofReal_cpow_const t _
          (Or.inr (zero_lt_one.trans ht).ne')).continuousWithinAt
      · filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
        rw [norm_cpow_eq_rpow_re_of_pos (zero_lt_one.trans ht)]
        refine Real.rpow_le_one_of_one_le_of_nonpos (le_of_lt ht) ?_
        simp only [add_re, neg_re, one_div, inv_re]
        norm_num
        linarith
    refine hb.congr_fun (fun t ht ↦ ?_) measurableSet_Ioi
    have ht0 : (t : ℂ) ≠ 0 := ofReal_ne_zero.mpr (zero_lt_one.trans ht).ne'
    simp only
    rw [← mul_assoc, ← cpow_add _ _ ht0]
    congr 2
    ring
  have hp1 : IntegrableOn (fun t : ℝ ↦ (t : ℂ) ^ (-s / 2 - 1 / 2)) (Ioi 1) :=
    integrableOn_Ioi_cpow_of_lt (by simp; linarith) zero_lt_one
  have hp2 : IntegrableOn (fun t : ℝ ↦ (t : ℂ) ^ (-s / 2 - 1)) (Ioi 1) :=
    integrableOn_Ioi_cpow_of_lt (by simp; linarith) zero_lt_one
  have hpt : ∀ t ∈ Ioi (1 : ℝ), (t : ℂ) ^ (-(s / 2) - 1) * (psi t⁻¹ : ℂ) =
      (t : ℂ) ^ (-(s + 1) / 2) * (psi t : ℂ) +
        ((t : ℂ) ^ (-s / 2 - 1 / 2) - (t : ℂ) ^ (-s / 2 - 1)) / 2 := by
    intro t ht
    have ht0 : 0 < t := zero_lt_one.trans ht
    have hc : (t : ℂ) ≠ 0 := ofReal_ne_zero.mpr ht0.ne'
    have hsq : ((Real.sqrt t : ℝ) : ℂ) = (t : ℂ) ^ ((1 : ℂ) / 2) := by
      rw [Real.sqrt_eq_rpow, ofReal_cpow ht0.le]
      norm_num
    have e1 : (t : ℂ) ^ (-(s + 1) / 2) = (t : ℂ) ^ (-(s / 2) - 1) * (t : ℂ) ^ ((1 : ℂ) / 2) := by
      rw [← cpow_add _ _ hc]; congr 1; ring
    have e2 : (t : ℂ) ^ (-s / 2 - 1 / 2) = (t : ℂ) ^ (-(s / 2) - 1) * (t : ℂ) ^ ((1 : ℂ) / 2) := by
      rw [← cpow_add _ _ hc]; congr 1; ring
    have e3 : (t : ℂ) ^ (-s / 2 - 1) = (t : ℂ) ^ (-(s / 2) - 1) := by
      congr 1; ring
    rw [← one_div, psi_inv ht0, e1, e2, e3]
    push_cast
    rw [hsq]
    ring
  have h0 : ∫ t in Ioc (0 : ℝ) 1, (t : ℂ) ^ (s / 2 - 1) * (psi t : ℂ) =
      (∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (-(s + 1) / 2) * (psi t : ℂ)) + (1 / (s - 1) - 1 / s) := by
    have hT := integral_Ioc_eq_integral_Ioi_inv (fun t ↦ (psi t : ℂ)) (s / 2)
    beta_reduce at hT
    have hq : IntegrableOn (fun t : ℝ ↦ ((t : ℂ) ^ (-s / 2 - 1 / 2) - (t : ℂ) ^ (-s / 2 - 1)) / 2)
        (Ioi 1) := (hp1.sub hp2).div_const 2
    have i1 : ∫ t in Ioi (1 : ℝ), ((t : ℂ) ^ (-(s + 1) / 2) * (psi t : ℂ) +
          ((t : ℂ) ^ (-s / 2 - 1 / 2) - (t : ℂ) ^ (-s / 2 - 1)) / 2) =
        (∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (-(s + 1) / 2) * (psi t : ℂ)) +
          ∫ t in Ioi (1 : ℝ), ((t : ℂ) ^ (-s / 2 - 1 / 2) - (t : ℂ) ^ (-s / 2 - 1)) / 2 :=
      integral_add hI2 hq
    have i2 : ∫ t in Ioi (1 : ℝ), ((t : ℂ) ^ (-s / 2 - 1 / 2) - (t : ℂ) ^ (-s / 2 - 1)) / 2 =
        ((∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (-s / 2 - 1 / 2)) -
          ∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (-s / 2 - 1)) / 2 := by
      rw [integral_div]
      congr 1
      exact integral_sub hp1 hp2
    have i3 : ∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (-s / 2 - 1 / 2) = 2 / (s - 1) := by
      rw [integral_Ioi_cpow_of_lt (by simp; linarith) zero_lt_one]
      simp only [ofReal_one, one_cpow]
      have e : -s / 2 - 1 / 2 + 1 = -(s - 1) / 2 := by ring
      rw [e]
      field_simp
    have i4 : ∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (-s / 2 - 1) = 2 / s := by
      rw [integral_Ioi_cpow_of_lt (by simp; linarith) zero_lt_one]
      simp only [ofReal_one, one_cpow]
      have e : -s / 2 - 1 + 1 = -s / 2 := by ring
      rw [e]
      field_simp
    rw [hT, setIntegral_congr_fun measurableSet_Ioi hpt, i1, i2, i3, i4]
    congr 1
    field_simp
  have hsum : ∫ t in Ioi (1 : ℝ), (psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2)) =
      (∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (s / 2 - 1) * (psi t : ℂ)) +
        ∫ t in Ioi (1 : ℝ), (t : ℂ) ^ (-(s + 1) / 2) * (psi t : ℂ) := by
    rw [← integral_add hI1 hI2]
    refine integral_congr_ae (Filter.Eventually.of_forall fun t ↦ ?_)
    simp only
    ring
  rw [completed_eq (Gammaℝ_ne_zero_of_re_pos (zero_lt_one.trans hs)), ← mellin_psi hs, hsplit, h0,
    hsum]
  have hfrac : 1 / (s - 1) - 1 / s = 1 / (s * (s - 1)) := by
    field_simp
    ring
  rw [← hfrac]
  ring

/-- The right side of formula (2) is visibly symmetric under `s ↦ 1 - s`. -/
theorem formula_two_rhs_symm (s : ℂ) :
    1 / ((1 - s) * ((1 - s) - 1)) + ∫ t in Ioi (1 : ℝ), (psi t : ℂ) *
        ((t : ℂ) ^ ((1 - s) / 2 - 1) + (t : ℂ) ^ (-((1 - s) + 1) / 2)) =
      1 / (s * (s - 1)) +
        ∫ t in Ioi (1 : ℝ), (psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2)) := by
  have e1 : (1 - s) / 2 - 1 = -(s + 1) / 2 := by ring
  have e2 : -((1 - s) + 1) / 2 = s / 2 - 1 := by ring
  have e3 : (1 - s) * ((1 - s) - 1) = s * (s - 1) := by ring
  have h : ∀ t : ℝ, (psi t : ℂ) * ((t : ℂ) ^ (-(s + 1) / 2) + (t : ℂ) ^ (s / 2 - 1)) =
      (psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2)) := fun t ↦ by ring
  rw [e1, e2, e3]
  simp only [h]

/-- Exponential decay of `ψ`: `ψ(x) ≤ e^{-πx} / (1 - e^{-π})` for `x ≥ 1`. -/
theorem psi_le {x : ℝ} (hx : 1 ≤ x) : psi x ≤ Real.exp (-π * x) / (1 - Real.exp (-π)) := by
  have hx0 : 0 < x := zero_lt_one.trans_le hx
  have hr0 : 0 ≤ Real.exp (-π) := (Real.exp_pos _).le
  have hr1 : Real.exp (-π) < 1 := by
    rw [Real.exp_lt_one_iff]; linarith [Real.pi_pos]
  have hgeo := (hasSum_geometric_of_lt_one hr0 hr1).mul_left (Real.exp (-π * x))
  have hle : ∀ n : ℕ, Real.exp (-π * x * ((n : ℝ) + 1) ^ 2) ≤
      Real.exp (-π * x) * Real.exp (-π) ^ n := by
    intro n
    rw [← Real.exp_natCast_mul, ← Real.exp_add]
    apply Real.exp_le_exp.mpr
    have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    have hpi := Real.pi_pos
    nlinarith [mul_nonneg hpi.le hn, mul_nonneg (mul_nonneg hpi.le hn) (sub_nonneg.mpr hx),
      mul_nonneg (mul_nonneg hpi.le hx0.le) (mul_nonneg hn hn),
      mul_nonneg (mul_nonneg hpi.le hx0.le) hn]
  rw [div_eq_mul_inv]
  exact hasSum_le hle (summable_psi hx0).hasSum hgeo

end RiemannLean
