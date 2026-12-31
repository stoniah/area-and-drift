import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace BoundaryDefect
open Finset
set_option maxHeartbeats 2600000

theorem cancellation {ι : Type*} (s : Finset ι) (c a : ι → ℂ) (z : ℂ)
    (r : ι → ℝ) (bound : ∀ i ∈ s, ‖a i - z‖ ≤ r i) :
    ‖(∑ i ∈ s, c i * a i) - (∑ i ∈ s, c i) * z‖ ≤ ∑ i ∈ s, ‖c i‖ * r i := by
  rw [sum_mul, ← sum_sub_distrib]
  apply le_trans (norm_sum_le _ _)
  apply sum_le_sum
  intro i hi
  rw [← mul_sub, norm_mul]
  exact mul_le_mul_of_nonneg_left (bound i hi) (norm_nonneg _)

theorem shiftOne (a : ℕ → ℂ) (n k : ℕ) (B : ℝ) (h : ∀ i, ‖a i‖ ≤ B) :
    ‖(∑ i ∈ range n, a (k+1+i)) - (∑ i ∈ range n, a (k+i))‖ ≤ 2*B := by
  have t : (∑ i ∈ range n, a (k+1+i)) - (∑ i ∈ range n, a (k+i)) =
      a (k+n) - a k := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [sum_range_succ, sum_range_succ, show k+1+n = k+n.succ by omega]
      linear_combination ih
  rw [t]
  exact le_trans (norm_sub_le _ _) (by linarith [h (k+n), h k])

theorem squareTranslation {ι : Type*} (s : Finset ι) (g : ι → ℝ)
    (w : ℝ) (hw : ∀ i ∈ s, |g i| ≤ w) :
    ∑ i ∈ s, (g i)^2 ≤ w * ∑ i ∈ s, |g i| := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  have t := mul_le_mul_of_nonneg_right (hw i hi) (abs_nonneg (g i))
  rwa [← sq, sq_abs] at t

theorem shiftBound (a : ℕ → ℂ) (n k : ℕ) (B : ℝ) (h : ∀ i, ‖a i‖ ≤ B) :
    ‖(∑ i ∈ range n, a (k+i)) - (∑ i ∈ range n, a i)‖ ≤
      2*B*min (n:ℝ) (k:ℝ) := by
  let S : ℕ → ℂ := fun j => ∑ i ∈ range n, a (j+i)
  have bound (j : ℕ) : ‖S j‖ ≤ n*B := by
    apply le_trans (norm_sum_le _ _)
    calc
      _ ≤ ∑ _i ∈ range n, B := sum_le_sum (fun i _ => h (j+i))
      _ = _ := by simp
  have cumulative (m : ℕ) : ‖S m - S 0‖ ≤ 2*B*m := by
    induction m with
    | zero => simp
    | succ m ih =>
      have t : ‖S (m+1)-S m‖ ≤ 2*B := shiftOne a n m B h
      apply le_trans (norm_sub_le_norm_sub_add_norm_sub _ (S m) _)
      push_cast
      linarith
  have eq : S 0 = ∑ i ∈ range n, a i := by simp [S]
  rw [← eq]
  change ‖S k - S 0‖ ≤ _
  rcases le_total (n:ℝ) (k:ℝ) with hnk | hkn
  · rw [min_eq_left hnk]
    apply le_trans (norm_sub_le _ _)
    linarith [bound k, bound 0]
  · rw [min_eq_right hkn]
    exact cumulative k

#print axioms cancellation
#print axioms shiftOne
#print axioms squareTranslation
#print axioms shiftBound
end BoundaryDefect
