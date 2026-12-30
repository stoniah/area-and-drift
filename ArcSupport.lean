import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite sine and residual bounds. The extremal-measure and distributional
arguments supplying the limiting hypotheses are outside Lean. -/
noncomputable section
namespace ArcSupport
open Finset
set_option maxHeartbeats 1500000

theorem sine_multiple (t : ℝ) (n : ℕ) :
    |Real.sin (n*t)| ≤ n * |Real.sin t| := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.cast_succ, add_mul, one_mul, Real.sin_add]
    apply (abs_add_le _ _).trans
    rw [abs_mul, abs_mul]
    have h1 := mul_le_mul_of_nonneg_left (Real.abs_cos_le_one t)
      (abs_nonneg (Real.sin (n*t)))
    have h2 := mul_le_mul_of_nonneg_right (Real.abs_cos_le_one (n*t))
      (abs_nonneg (Real.sin t))
    linarith

theorem finite_odd (a b : ℕ → ℝ) (s : Finset ℕ) (t : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) :
    |∑ i ∈ s, a i * b i * Real.sin (i*t)| ≤
      (∑ i ∈ s, (i:ℝ)*a i*|b i|) * |Real.sin t| := by
  apply (abs_sum_le_sum_abs _ _).trans
  rw [sum_mul]
  apply sum_le_sum
  intro i hi
  rw [abs_mul, abs_mul, abs_of_nonneg (ha i hi)]
  have hh := mul_le_mul_of_nonneg_left (sine_multiple t i)
    (mul_nonneg (ha i hi) (abs_nonneg (b i)))
  linarith

theorem barrier {A B D y : ℝ} (hA : 0 ≤ A) (hB : |B| ≤ D*y)
    (hy : 0 < y) (hd : D < 1) :
    0 < A-B+y := by
  linarith [le_abs_self B, mul_lt_mul_of_pos_right hd hy]

theorem scaled_tail {C D M V : ℝ} (hd : 0 ≤ D) (hm : 0 ≤ M)
    (hc : 2*C ≤ M^2) (hb : 2*D ≤ M) (hv : V ≤ M) :
    C + D*V ≤ M^2 := by
  nlinarith [mul_le_mul_of_nonneg_left hv hd,mul_le_mul_of_nonneg_right hb hm]

#print axioms sine_multiple
#print axioms finite_odd
#print axioms barrier
#print axioms scaled_tail
end ArcSupport
