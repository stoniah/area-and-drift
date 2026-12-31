import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace VolterraTest
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

/-- If every possible maximizing row is strictly improved, no inflation is needed. -/
theorem bootstrap (s : ℝ) (hs : 1 ≤ s)
    (att : 1 < s → ∃ a b : ℝ, a < b ∧ s * b ≤ s * a) : s = 1 := by
  by_contra h
  obtain ⟨a,b,hab,hba⟩ := att (lt_of_le_of_ne hs (Ne.symm h))
  exact (not_lt.mpr hba) (mul_lt_mul_of_pos_left hab (by linarith))

theorem exclude_near_zero (x m : ℝ) (hx : x ≤ 3) (hm : 0 < m)
    (h : m ≤ 0.283 * x * m) : False := by
  nlinarith [mul_le_mul_of_nonneg_right hx hm.le]

theorem seventh (β L : ℝ) (base : 0.112 + (0.86 - L) * (2 * 0.18 * 0.29) ≤ β)
    (slope : L ≤ 0.350 + β + 0.142) : 0.13 < β := by
  linarith

theorem exp_cost (x : ℝ) (hx : 0 ≤ x) (h : x ≤ 2.411 * 0.09) :
    x + x^2/2 + x^3/6/(1-x/4) < 0.244 := by
  have h2 := pow_le_pow_left₀ hx h 2
  have h3 := pow_le_pow_left₀ hx h 3
  have h4 : x^3/6/(1-x/4) < 0.00181 := by
    rw [div_lt_iff₀ (by linarith : 0 < 1-x/4)]
    linarith
  linarith

theorem finite_pairing (s : Finset ι) (m : ℝ) (a f : ι → ℝ)
    (h : ∀ i ∈ s, |f i| ≤ m) :
    |∑ i ∈ s, a i * f i| ≤ (∑ i ∈ s, |a i|) * m := by
  rw [sum_mul]
  refine le_trans (Finset.abs_sum_le_sum_abs _ _) (sum_le_sum ?_)
  intro i hi
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (h i hi) (abs_nonneg _)

theorem overlap_positive (r main cost : ℝ) (hr : 0 < r)
    (h : 0.13 * r ≤ main) (hc : |cost| ≤ 0.5 * 0.244 * r) :
    0 < main + cost ∧ 0.008 * r ≤ main + cost := by
  constructor <;> linarith [(abs_le.mp hc).1]

theorem good_index (s : Finset ι) (r q p w : ι → ℝ) (c : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (hr : (∑ i ∈ s, w i * r i) ≤ c * ∑ i ∈ s, w i * p i)
    (hq : (∑ i ∈ s, w i * q i) < c * ∑ i ∈ s, w i * p i) :
    ∃ i ∈ s, r i + q i < 2 * c * p i := by
  by_contra! h
  have ht : (∑ i ∈ s, w i * (2 * c * p i)) ≤
      ∑ i ∈ s, w i * (r i + q i) :=
    sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi)
  have hid (i : ι) : w i * (2 * c * p i) = (2 * c) * (w i * p i) := by ring
  simp_rw [hid, mul_add, ← mul_sum, sum_add_distrib] at ht
  linarith



#print axioms bootstrap
#print axioms exclude_near_zero
#print axioms seventh
#print axioms exp_cost
#print axioms finite_pairing
#print axioms overlap_positive
#print axioms good_index
end VolterraTest
