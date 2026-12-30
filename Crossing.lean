import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace Crossing
set_option maxHeartbeats 3200000

/-- The factor in the consecutive sine product. -/
theorem sine_pair (x z : ℝ) :
    Real.sin (x-z)*Real.sin (x+z) = Real.sin x ^2 - Real.sin z ^2 := by
  rw [Real.sin_sub, Real.sin_add]
  nlinarith only [congrArg (fun t => Real.sin x ^ 2 * t)
    (Real.sin_sq_add_cos_sq z), congrArg (fun t => Real.sin z ^ 2 * t)
    (Real.sin_sq_add_cos_sq x)]

theorem tail (s : ℕ) (hs : 3 ≤ s) :
    9 * (2*s+1) < 4^s := by
  induction s, hs using Nat.le_induction with
  | base => decide
  | succ n hn ih =>
    rw [pow_succ]
    omega

theorem large (s : ℕ) (hs : 3 ≤ s) :
    5 < (4/9:ℝ)*(9/5)*(16/5)^(2*s)*(2/7)^(s+1) := by
  induction s, hs using Nat.le_induction with
  | base => norm_num
  | succ n hn ih =>
    rw [Nat.mul_succ, pow_add, pow_succ (2/7:ℝ) (n+1)]
    linarith

theorem five :
    5 < (9/5:ℝ)*(4*25/5)^4/24^2 * ((9/11)*(7/13)*(5/15))^2 := by
  norm_num

theorem three :
    5 < (3/7:ℝ)^2*(9/5)*(4/3)^2*(4*9/5)^2/4 := by
  norm_num

theorem impossible {T A L p : ℝ} (ha : 1 < A) (ht : T ≤ 1 + 2*A)
    (hl : p*A ≤ |L|) (hp : 0 ≤ p) (h : 5 < p^2*A) :
    L^2 ≠ 2*T-1 := by
  have h2 := pow_le_pow_left₀ (mul_nonneg hp (show 0 ≤ A by linarith)) hl 2
  rw [sq_abs] at h2
  nlinarith [mul_lt_mul_of_pos_right h (show 0 < A by linarith)]

#print axioms sine_pair
#print axioms tail
#print axioms large
#print axioms five
#print axioms three
#print axioms impossible
end Crossing
