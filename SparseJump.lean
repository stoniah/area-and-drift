import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

noncomputable section
namespace SparseJump
open Finset
set_option maxHeartbeats 2600000

/-- The nonnegative average in the tent argument, after evaluation of the
Fourier transform. Applies to a finite test or a single tail bucket. -/
theorem tent (n : ℕ) (a e : Fin n → ℝ) (z : Fin n)
    (ha : ∀ i, 0 ≤ a i) (he : ∀ i, e i ≤ 1) (hz : e z = 0)
    (M : ℝ) (ev : ∑ i, a i*(1-e i) = 1-M) : M ≤ 1-a z := by
  have t := single_le_sum (f := fun i => a i*(1-e i))
    (fun i _ => mul_nonneg (ha i) (sub_nonneg.mpr (he i))) (mem_univ z)
  rw [ev,hz,sub_zero,mul_one] at t
  linarith

/-- An arbitrary finite table of tests gives a rigorous mass bound.
Each row corresponds to one real direction of one disk. -/
theorem certificate (n m : ℕ) (w : Fin n → ℝ) (v : Fin m → ℝ)
    (T : Fin m → Fin n → ℝ) (p : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hv : ∀ j, 0 ≤ v j)
    (test : ∀ j, ∑ i, w i*T j i ≤ 1)
    (certificateLower : ∀ i, p ≤ ∑ j, v j*T j i) :
    p*(∑ i, w i) ≤ ∑ j, v j := by
  rw [mul_sum]
  calc
    _ ≤ ∑ i, ∑ j, w i * (v j * T j i) := by
      apply sum_le_sum
      intro i _
      rw [← mul_sum, mul_comm p]
      exact mul_le_mul_of_nonneg_left (certificateLower i) (hw i)
    _ = ∑ j, v j * (∑ i, w i * T j i) := by
      rw [sum_comm]
      apply sum_congr rfl
      intro j _
      rw [mul_sum]
      apply sum_congr rfl
      intro i _
      ring
    _ ≤ _ := sum_le_sum fun j _ => by
      simpa using mul_le_mul_of_nonneg_left (test j) (hv j)

/-- Scalar conclusion of the sparse packing argument. -/
theorem packing (n w M : ℝ) (hn : 0 < n)
    (res : 1 ≤ (n+1)*(1-M^2-w)) (cauchy : M^2 ≤ n*w) :
    M*(n+1) ≤ n := by
  have h : (M*(n+1))^2 ≤ n^2 := by
    nlinarith [mul_le_mul_of_nonneg_left res hn.le,
      mul_le_mul_of_nonneg_left cauchy (show 0 ≤ n+1 by linarith)]
  by_contra! h'
  nlinarith [mul_pos (sub_pos.mpr h') (show 0 < M*(n+1)+n by linarith)]

theorem twoPhase (e : ℝ) (he : 0 ≤ e) (h : e ≤ 3*(355/113)/15) :
    (3:ℝ) < (837/1000)*(4-e^2) := by
  nlinarith [mul_self_le_mul_self he h]

theorem gap_at_four : (1:ℝ)-2/9 < (1-(355/113/10)^2/2+
    (355/113/10)^4/24-(355/113/10)^6/720)^5 := by norm_num



#print axioms tent
#print axioms certificate
#print axioms packing
#print axioms twoPhase
#print axioms gap_at_four
end SparseJump
