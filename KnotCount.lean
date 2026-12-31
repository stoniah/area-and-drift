import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace KnotCount
open Finset
set_option maxHeartbeats 2600000

theorem consecutive {K : Type*} [Field K] (s : Finset K)
    (a : K → K) (hz : ∀ j : ℕ, j < s.card → ∑ x ∈ s, a x * x ^ j = 0) :
    ∀ x ∈ s, a x = 0 := by
  classical
  induction s using Finset.induction_on generalizing a with
  | empty => simp
  | @insert b s hb ih =>
    have diff : ∀ j : ℕ, j < s.card →
        ∑ x ∈ s, (a x * (x-b)) * x ^ j = 0 := by
      intro j hj
      have h := hz j (by rw [card_insert_of_notMem hb]; omega)
      have k := hz (j+1) (by rw [card_insert_of_notMem hb]; omega)
      rw [sum_insert hb] at h k
      calc
        _ = ∑ x ∈ s, a x * x ^ (j+1) - b * ∑ x ∈ s, a x * x ^ j := by
          rw [mul_sum, ← sum_sub_distrib]
          apply sum_congr rfl
          intro x _
          ring
        _ = 0 := by
          rw [pow_succ] at k
          rw [show ∑ x ∈ s, a x * x ^ j = -(a b * b ^ j) from eq_neg_of_add_eq_zero_left
            (by rw [add_comm]; exact h)]
          rw [show ∑ x ∈ s, a x * x ^ (j+1) = -(a b * (b ^ j * b)) from
            eq_neg_of_add_eq_zero_left (by rw [add_comm]; exact k)]
          ring
    have old : ∀ x ∈ s, a x = 0 := by
      intro x hx
      have ne : x ≠ b := by intro e; exact hb (e ▸ hx)
      exact (mul_eq_zero.mp (ih (fun t => a t * (t-b)) diff x hx)).resolve_right
        (sub_ne_zero.mpr ne)
    intro x hx
    rcases mem_insert.mp hx with rfl | hx
    · have h := hz 0 (by rw [card_insert_of_notMem hb]; omega)
      rw [sum_insert hb, pow_zero, mul_one, sum_eq_zero (fun t ht => by rw [old t ht, zero_mul]),
        add_zero] at h
      exact h
    · exact old x hx

theorem shifted {K : Type*} [Field K] (s : Finset K)
    (a : K → K) (m : ℕ) (nz : ∀ x ∈ s, x ≠ 0)
    (hz : ∀ j : ℕ, j < s.card → ∑ x ∈ s, a x * x ^ (m+j) = 0) :
    ∀ x ∈ s, a x = 0 := by
  have t := consecutive s (fun x => a x * x ^ m) (by
    intro j hj
    simpa only [pow_add, mul_assoc] using hz j hj)
  intro x hx
  exact (mul_eq_zero.mp (t x hx)).resolve_right (pow_ne_zero _ (nz x hx))

theorem translated {K : Type*} [Field K] (s : Finset K) (a : K → K)
    (v : ℕ → K) (series : ∀ j, v j = ∑ x ∈ s, a x * x ^ j) (h : ℕ)
    (hz : ∀ j, 0 < j → j < s.card → v j = 0 ∧ v (h+j) = 0) :
    ∀ j, v h * v j = v 0 * v (h+j) := by
  have identity (j : ℕ) : v h * v j - v 0 * v (h+j) =
      ∑ x ∈ s, ((v h - v 0 * x ^ h) * a x) * x ^ j := by
    conv_lhs =>
      arg 1
      arg 2
      rw [series j]
    conv_lhs =>
      arg 2
      arg 2
      rw [series (h+j)]
    rw [mul_sum, mul_sum, ← sum_sub_distrib]
    apply sum_congr rfl
    intro x _
    ring
  have coeff := consecutive s (fun x => (v h - v 0 * x ^ h) * a x) (by
    intro j hj
    rw [← identity]
    by_cases hj0 : j = 0
    · rw [hj0, add_zero, mul_comm, sub_self]
    · have h' := hz j (Nat.pos_of_ne_zero hj0) hj
      rw [h'.1, h'.2, mul_zero, mul_zero, sub_self])
  intro j
  apply sub_eq_zero.mp
  rw [identity]
  exact sum_eq_zero fun x hx => by rw [coeff x hx, zero_mul]

theorem squeeze (L R T q s p : ℝ) (hq : 0 < q) (hp : 0 < p)
    (width : R ≤ T) (arc : T < p)
    (primal : (q-s)*p ≤ q*R) (dual : s*p ≤ q*(p-L)) :
    L ≤ R ∧ 0 < s := by
  constructor
  · apply (mul_le_mul_iff_right₀ hq).mp
    linarith
  · apply (mul_lt_mul_iff_left₀ hp).mp
    linarith [mul_lt_mul_of_pos_left (lt_of_le_of_lt width arc) hq]

theorem excludeEleven (h : ℝ) (rate : 1 ≤ h*(9/100)) (roots : h - 11 ≤ (h - 11)/2) :
    False := by linarith

theorem differenceCount (m : ℕ) (count : 13 ≤ 1 + m*(m-1)) : 4 ≤ m := by
  by_contra ht
  have a : m ≤ 3 := by omega
  have b : m - 1 ≤ 2 := by omega
  have c := Nat.mul_le_mul a b
  omega

theorem interiorCount (m : ℕ) (count : 13 ≤ 1 + 2*(m+1)) : 5 ≤ m := by omega

#print axioms consecutive
#print axioms shifted
#print axioms translated
#print axioms squeeze
#print axioms excludeEleven
#print axioms differenceCount
#print axioms interiorCount
end KnotCount
