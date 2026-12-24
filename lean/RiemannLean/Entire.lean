import RiemannLean.Formula2
import Mathlib.Analysis.MellinTransform

open Complex MeasureTheory Set Filter Asymptotics Topology
open scoped Real

namespace RiemannLean

lemma psi_nonneg (x : ℝ) : 0 ≤ psi x := tsum_nonneg fun _ ↦ (Real.exp_pos _).le

/-- `ψ` cut off below 1. -/
noncomputable def psiTail : ℝ → ℂ := (Ioi (1 : ℝ)).indicator (fun t ↦ (psi t : ℂ))

lemma integrableOn_psi : IntegrableOn (fun t : ℝ ↦ (psi t : ℂ)) (Ioi 0) := by
  have h := integrableOn_mellin_psi (s := 2) (by norm_num)
  refine h.congr_fun (fun t _ ↦ ?_) measurableSet_Ioi
  simp

lemma psiTail_locallyIntegrableOn : LocallyIntegrableOn psiTail (Ioi 0) :=
  (integrableOn_psi.indicator measurableSet_Ioi).locallyIntegrableOn

lemma psiTail_isBigO_atTop : psiTail =O[atTop] fun t : ℝ ↦ Real.exp (-π * t) := by
  refine IsBigO.of_bound (1 / (1 - Real.exp (-π))) ?_
  filter_upwards [eventually_gt_atTop (1 : ℝ)] with t ht
  have h1 : psiTail t = (psi t : ℂ) := by simp [psiTail, indicator, ht]
  rw [h1, norm_real, Real.norm_of_nonneg (psi_nonneg t), Real.norm_of_nonneg (Real.exp_pos _).le]
  have := psi_le ht.le
  rw [div_eq_mul_inv] at this
  rw [one_div, mul_comm]
  exact this

lemma psiTail_isBigO_zero (b : ℝ) : psiTail =O[𝓝[>] 0] fun t : ℝ ↦ t ^ (-b) := by
  refine IsBigO.of_bound 0 ?_
  filter_upwards [Ioo_mem_nhdsGT (zero_lt_one' ℝ)] with t ht
  have : psiTail t = 0 := by simp [psiTail, indicator, not_lt.mpr ht.2.le]
  simp [this]

lemma mellinConvergent_psiTail (z : ℂ) : MellinConvergent psiTail z :=
  mellinConvergent_of_isBigO_rpow_exp Real.pi_pos psiTail_locallyIntegrableOn psiTail_isBigO_atTop
    (psiTail_isBigO_zero (z.re - 1)) (by linarith)

/-- The Mellin transform of the cut-off `ψ` is entire. -/
theorem differentiable_mellin_psiTail : Differentiable ℂ (mellin psiTail) := fun z ↦
  mellin_differentiableAt_of_isBigO_rpow_exp Real.pi_pos psiTail_locallyIntegrableOn
    psiTail_isBigO_atTop (psiTail_isBigO_zero (z.re - 1)) (by linarith)

/-- The integral in formula (2), as a function of `s`. -/
noncomputable def J (s : ℂ) : ℂ := mellin psiTail (s / 2) + mellin psiTail ((1 - s) / 2)

/-- The integral in formula (2) is an entire function of `s`. -/
theorem differentiable_J : Differentiable ℂ J := by
  have h := differentiable_mellin_psiTail
  unfold J
  fun_prop

theorem J_one_sub (s : ℂ) : J (1 - s) = J s := by
  unfold J
  rw [show (1 - (1 - s)) / 2 = s / 2 by ring, add_comm]

/-- `J` is the integral displayed in formula (2), for every `s`. -/
theorem J_eq_integral (s : ℂ) :
    J s = ∫ t in Ioi (1 : ℝ), (psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2)) := by
  have h1 := mellinConvergent_psiTail (s / 2)
  have h2 := mellinConvergent_psiTail ((1 - s) / 2)
  unfold MellinConvergent at h1 h2
  unfold J mellin
  rw [← integral_add h1 h2]
  have : ∀ t : ℝ, (t : ℂ) ^ (s / 2 - 1) • psiTail t + (t : ℂ) ^ ((1 - s) / 2 - 1) • psiTail t =
      (Ioi (1 : ℝ)).indicator (fun t : ℝ ↦ (psi t : ℂ) *
        ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2))) t := by
    intro t
    have e : (1 - s) / 2 - 1 = -(s + 1) / 2 := by ring
    by_cases ht : t ∈ Ioi (1 : ℝ)
    · simp only [psiTail, indicator_of_mem ht, smul_eq_mul, e]
      ring
    · simp [psiTail, indicator_of_notMem ht]
  simp only [this]
  rw [setIntegral_indicator measurableSet_Ioi]
  congr 2
  ext t
  simp only [mem_inter_iff, mem_Ioi]
  exact ⟨fun h ↦ h.2, fun h ↦ ⟨zero_lt_one.trans h, h⟩⟩

/-- **Formula (2) for every `s`**, in pole-free form: Mathlib's `Λ₀(s) = Λ(s) + 1/s + 1/(1-s)`
equals the integral. Proved for `Re s > 1` by `formula_two`, extended by the identity theorem. -/
theorem completedZeta₀_eq_J : completedRiemannZeta₀ = J := by
  have hf : AnalyticOnNhd ℂ completedRiemannZeta₀ univ := fun z _ ↦
    differentiable_completedZeta₀.analyticAt z
  have hg : AnalyticOnNhd ℂ J univ := fun z _ ↦ differentiable_J.analyticAt z
  refine hf.eq_of_eventuallyEq hg (z₀ := 2) ?_
  have hopen : {s : ℂ | 1 < s.re} ∈ 𝓝 (2 : ℂ) :=
    (isOpen_lt continuous_const continuous_re).mem_nhds (by simp)
  filter_upwards [hopen] with s hs
  have hs' : 1 < s.re := hs
  have hs0 : s ≠ 0 := fun h ↦ by simp [h] at hs'; linarith
  have hs1 : (1 : ℂ) - s ≠ 0 := fun h ↦ by
    have : s = 1 := (sub_eq_zero.mp h).symm
    simp [this] at hs'
  have h := completedRiemannZeta_eq s
  rw [formula_two hs', ← J_eq_integral] at h
  have : completedRiemannZeta₀ s = 1 / (s * (s - 1)) + J s + 1 / s + 1 / (1 - s) := by
    rw [h]; ring
  rw [this]
  have hs1' : s - 1 ≠ 0 := fun h ↦ hs1 (by rw [← neg_sub, h, neg_zero])
  field_simp
  ring

/-- **Formula (2) for every `s ≠ 0, 1`.** -/
theorem formula_two_all {s : ℂ} (h0 : s ≠ 0) (h1 : s ≠ 1) :
    completedRiemannZeta s = 1 / (s * (s - 1)) +
      ∫ t in Ioi (1 : ℝ), (psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2)) := by
  have h1' : (1 : ℂ) - s ≠ 0 := sub_ne_zero.mpr (Ne.symm h1)
  have h1'' : s - 1 ≠ 0 := sub_ne_zero.mpr h1
  rw [completedRiemannZeta_eq, completedZeta₀_eq_J, ← J_eq_integral]
  field_simp
  ring

/-- The functional equation, derived from formula (2) as in the write-up (the integral is
symmetric), rather than quoted from Mathlib. -/
theorem functional_equation_from_formula_two (s : ℂ) :
    completedRiemannZeta (1 - s) = completedRiemannZeta s := by
  rw [completedRiemannZeta_eq, completedRiemannZeta_eq, completedZeta₀_eq_J, J_one_sub]
  rw [show (1 : ℂ) - (1 - s) = s by ring]
  ring

/-- `ξ(s) = ½ + ½ s (s-1) I(s)` with `I` the integral of formula (2): the form used in file 02. -/
theorem xi_eq_integral (s : ℂ) :
    xi s = 1 / 2 + s * (s - 1) / 2 *
      ∫ t in Ioi (1 : ℝ), (psi t : ℂ) * ((t : ℂ) ^ (s / 2 - 1) + (t : ℂ) ^ (-(s + 1) / 2)) := by
  rw [xi, completedZeta₀_eq_J, ← J_eq_integral]
  ring

end RiemannLean
