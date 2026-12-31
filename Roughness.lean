import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace Roughness
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

/-- Eventual one-sidedness, including possibly infinitely many zero
coefficients. The point j lies beyond every negative sample. -/
theorem cannotVanish (a r : ι → ℝ) (s : Finset ι) (j : ι) (R : ℝ)
    (pos : 0 < R) (nonneg : ∀ i, 0 ≤ r i)
    (neg : ∀ i ∉ s, 0 ≤ a i) (bound : ∀ i ∈ s, r i ≤ R)
    (big : R < r j) (mass : 0 < a j) :
    ¬ ∀ m : ℕ, HasSum (fun i => a i * (r i)^m) 0 := by
  classical
  intro vanish
  let B := ∑ i ∈ s, |a i|
  have h : 1 < r j / R := (one_lt_div pos).mpr big
  obtain ⟨m, hm⟩ := pow_unbounded_of_one_lt (B / a j) h
  rw [div_pow, div_lt_div_iff₀ mass (pow_pos pos m)] at hm
  let g := fun i => if i ∈ s then -(|a i| * R^m) else (0 : ℝ)
  have hg : HasSum g (-(B * R^m)) := by
    have hu : HasSum g (∑ i ∈ s, g i) :=
      hasSum_sum_of_ne_finset_zero (fun i hi => ite_eq_right hi)
    have he : (∑ i ∈ s, g i) = -(B * R^m) := by
      unfold B
      rw [sum_mul, ← sum_neg_distrib]
      exact sum_congr rfl fun i hi => ite_eq_left hi
    rwa [he] at hu
  have ht := hg.add (hasSum_ite_eq j (a j * r j ^ m))
  have hz : -(B*R^m) + a j * r j^m ≤ 0 := by
    apply hasSum_le _ ht (vanish m)
    intro i
    by_cases hj : i = j
    · subst i
      have out : j ∉ s := fun hj => big.not_ge (bound j hj)
      simp [g, out]
    simp only [ite_eq_right hj, add_zero]
    by_cases hi : i ∈ s
    · dsimp [g]
      rw [ite_eq_left hi]
      have hpow := pow_le_pow_left₀ (nonneg i) (bound i hi) m
      have ha := mul_le_mul_of_nonneg_left hpow (abs_nonneg (a i))
      have hb := mul_le_mul_of_nonneg_right (neg_le_abs (a i)) (pow_nonneg (nonneg i) m)
      linarith
    · dsimp [g]
      rw [ite_eq_right hi]
      exact mul_nonneg (neg i hi) (pow_nonneg (nonneg i) m)
  linarith

theorem eliminateActive (A B J P : ℝ) (hc : A * P = 0) :
    (A-B-J)*P+J*P = -B*P := by linarith

theorem commonFrequency (s : Finset ι) (a b : ι → ℂ)
    (h : ∑ i ∈ s, a i * b i ≠ 0) :
    ∃ i ∈ s, a i ≠ 0 ∧ b i ≠ 0 := by
  by_contra hn
  apply h
  apply sum_eq_zero
  intro i hi
  by_cases ha : a i = 0
  · rw [ha, zero_mul]
  · have hb : b i = 0 := by
      by_contra he
      exact hn ⟨i,hi,ha,he⟩
    rw [hb, mul_zero]

theorem difference (a x h : ℝ) :
    2 * Real.cos (a*x) - Real.cos (a*(x+h)) - Real.cos (a*(x-h)) =
       (2-2*Real.cos (a*h))*Real.cos (a*x) := by
  rw [mul_add,mul_sub a x h,Real.cos_add,Real.cos_sub]
  ring

theorem differencePos (a h : ℝ) (m : ℕ) :
    0 ≤ (2-2*Real.cos (a*h))^m :=
  pow_nonneg (by linarith [Real.cos_le_one (a*h)]) _

#print axioms cannotVanish
#print axioms eliminateActive
#print axioms commonFrequency
#print axioms difference
#print axioms differencePos
end Roughness
