import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace ResidueSigns
open Finset
set_option maxHeartbeats 320000
variable {ι : Type*}

theorem envelope (L s M : ℝ)
    (hs : s = max 1 (L/(13/10)))
    (bern : (959/1000)*M ≤ (628/1000)*s) (hl : L ≤ (628/1000)*s+M) :
    s = 1 ∧ L ≤ (13/10) := by
  rcases le_total (L/(13/10)) 1 with h|h
  · rw [hs, max_eq_left h]
    exact ⟨rfl, by linarith⟩
  · rw [max_eq_right h] at hs
    exfalso
    linarith

theorem finiteRemainder (s : Finset ι) (d b : ι → ℝ)
    (u v : ℝ) (hu : ∑ i ∈ s, d i ^ 2 ≤ u^2)
    (hv : ∑ i ∈ s, b i ^ 2 ≤ v^2)
    (pu : 0 ≤ u) (pv : 0 ≤ v) :
    |∑ i ∈ s, d i * b i| ≤ u*v := by
  have hc := sum_mul_sq_le_sq_mul_sq s d b
  have hpos : 0 ≤ ∑ i ∈ s, b i ^ 2 := sum_nonneg (fun _ _ => sq_nonneg _)
  have he := hc.trans (mul_le_mul hu hv hpos (sq_nonneg u))
  rw [← mul_pow, ← sq_abs] at he
  exact le_of_sq_le_sq he (mul_nonneg pu pv)

theorem evenActive (F₁ F₂ β : ℝ)
    (near : |F₁-F₂| ≤ 0.186) (odd : 0.08 < F₁) (even : 0.17 < β) :
    0 < β+F₂ := by
  linarith [(abs_le.mp near).2]

theorem unusedSeven (c b : ℝ) (lc : 0.006 < c) (uc : c ≤ 1)
    (lb : 0 ≤ b) (ub : b < 0.106) : (1-c)^2+b^2 < 1 := by
  nlinarith

theorem paired (z a h : ℝ) (za : z ≠ a) (zb : z ≠ -a) :
    z * (h/(z-a) + h/(z+a)) - 2*h = 2*a^2*h / ((z-a)*(z+a)) := by
  have h1 := sub_ne_zero.mpr za
  have h2 : z + a ≠ 0 := by simpa only [sub_neg_eq_add] using sub_ne_zero.mpr zb
  rw [div_add_div _ _ h1 h2, ← mul_div_assoc, sub_eq_iff_eq_add,
    div_eq_iff (mul_ne_zero h1 h2), add_mul, div_mul_cancel₀ _ (mul_ne_zero h1 h2)]
  ring

theorem positiveMoment (s : Finset ι) (w r : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ w i * r i ^ 2) (j : ι) (hj : j ∈ s)
    (hw : 0 < w j) (hr : r j ≠ 0) :
    0 < ∑ i ∈ s, w i * r i ^ 2 := by
  exact lt_of_lt_of_le (mul_pos hw (sq_pos_of_ne_zero hr)) (single_le_sum h hj)



#print axioms envelope
#print axioms finiteRemainder
#print axioms evenActive
#print axioms unusedSeven
#print axioms paired
#print axioms positiveMoment
end ResidueSigns
