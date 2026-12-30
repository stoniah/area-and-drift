import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

noncomputable section
namespace BalancedCycles
set_option maxHeartbeats 3200000

/-- For signs with means r and zero joint moment. -/
theorem law {a b c d r : ℝ} (h : a+b+c+d=1)
    (h₁ : a+b-c-d=r) (h₂ : a-b+c-d=r) (he : a-b-c+d=0)
    (ha : 0 ≤ a) (hd : 0 ≤ d) :
    a=(1+2*r)/4 ∧ d=(1-2*r)/4 ∧ b=1/4 ∧ c=1/4 ∧
    -(1/2) ≤ r ∧ r ≤ 1/2 := by
  constructor <;> [linarith; skip]
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

/-- Scalar two-by-two estimate in the sign-constant plane. -/
theorem mix {u v h s : ℝ} (hn : u^2+v^2=1)
    (hh : s^2=h) :
    (2*s*u*v+(1-h)*v^2)^2 ≤ (1+h)^2*v^2 ∧
    2*s*u*v+(1-h)*v^2 ≤ 1 := by
  constructor
  · have hc : (1+h)^2-(2*s*u+(1-h)*v)^2 = ((1-h)*u-2*s*v)^2 := by
      linear_combination (1+h)^2 * (-hn) - 4*(u^2+v^2)*hh
    nlinarith only [mul_nonneg (sq_nonneg v)
      (show 0 ≤ (1+h)^2-(2*s*u+(1-h)*v)^2 by rw [hc]; exact sq_nonneg _)]
  · nlinarith [sq_nonneg (u-s*v), congrArg (fun x => x*v^2) hh]

theorem disk {x m c t : ℝ} (hc : 1/2 ≤ c) (hx : -c ≤ x) (hm : -1/3 ≤ m)
    (hm' : m ≤ 1) (xx : x ≤ 1) (he : 1+4/3*(1-x^2) ≤ (1+c)^2)
    (ht : t ≤ 1-x^2) (ht' : t ≤ 4/3*(1-x^2)*(1-m)) :
    (1-x*m)^2 + t ≤ (1+c)^2 := by
  by_cases hn : 0 ≤ m
  · have h1 : (1-x)^2 ≤ (1+c)^2 ∨ x > 1+c+1 := by
      by_cases h : x ≤ 1+c+1
      · left
        nlinarith [mul_nonneg (show 0 ≤ x+c by linarith) (show 0 ≤ 2+c-x by linarith)]
      right
      linarith
    have hb : (1-x)^2 ≤ (1+c)^2 := h1.resolve_right (by nlinarith)
    nlinarith only [ht',mul_le_mul_of_nonneg_left hb hn,
      mul_le_mul_of_nonneg_left he (sub_nonneg.mpr hm'),
      mul_nonneg (mul_nonneg hn (sub_nonneg.mpr hm')) (sq_nonneg x)]
  · have ha : m^2 ≤ 1/9 := by nlinarith
    nlinarith [sq_nonneg (8*x+9*m), mul_le_mul_of_nonneg_right ha (sq_nonneg x)]



#print axioms law
#print axioms mix
#print axioms disk
end BalancedCycles
