import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

noncomputable section
namespace FiniteGap

theorem frequency (u b M : ℝ) (hd : u^2+b^2=1)
    (hu : 0 ≤ u) (hu' : u ≤ 1) (hm : 0 ≤ M) (hm' : M ≤ 1) :
    u*(M-u)-b^2=M*u-1 ∧ b^2 ≤ 2*(1-M*u) ∧
    1-M ≤ 1-M*u ∧ (1-M)^2 ≤ (M-u)^2+b^2 := by
  refine ⟨?_,?_,?_,?_⟩ <;> nlinarith [sq_nonneg (1-u), mul_nonneg hu (sub_nonneg.mpr hm'),
    mul_nonneg hm (sub_nonneg.mpr hu')]

theorem support (s h k : ℝ) (hh : 0 < h) (hk : 0 ≤ k) (hk' : k < 1)
    (hR : h-s-k*|s| ≤ 0) : 0 < s ∧ h/(1+k) ≤ s := by
  have pos : 0 < s := by
    by_contra! h
    rw [abs_of_nonpos h] at hR
    nlinarith [mul_nonneg (sub_nonneg.mpr hk'.le) (neg_nonneg.mpr h)]
  rw [abs_of_pos pos] at hR
  exact ⟨pos, (div_le_iff₀ (by linarith)).2 (by linarith)⟩

theorem lean_shorter (u y m t : ℝ) (h : u^2+y^2 ≤ 1)
    (hm : 0 < m) (ht : 0 < t) (h₀ : m^2+t^2=1) (hy : t < y) : u < m := by
  by_contra! hm'
  nlinarith

#print axioms frequency
#print axioms support
#print axioms lean_shorter
end FiniteGap
