import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace PowerCenter
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

theorem midpoint (u v c d : ℝ) (he : c+d=0) :
    16*u*v ≤ ((2*u+2*v)^2-(c+d)^2) - ((2*u-2*v)^2-(c-d)^2) := by
  nlinarith [sq_nonneg (c-d)]

theorem signed_correction (W U V y L : ℝ) (hw : 16*U*V ≤ W)
    (ht : y*L < 2*U*V) : 0 < W + (-4*y)*(2*L) := by
  linarith

theorem affine_comparison (w a b r : ℝ) (hw : 0 ≤ w) (h1 : w ≤ 1)
    (ha : r < a) (hb : r < b) : r < (1-w)*a+w*b := by
  rcases eq_or_lt_of_le hw with he|hl
  · rw [← he]; linarith
  nlinarith [mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr ha.le),
    mul_pos hl (sub_pos.mpr hb)]

theorem single (z m a w R : ℝ) (hw : 0 ≤ w) (h1 : w ≤ 1)
    (ha : R-2*a*z < m*(1+2*a)) (hb : R-6*a*z < 6*a*m) :
    R < 2*a*(z+m)*(1+2*w)+m*(1-w) := by
  have h := affine_comparison w (2*a*(z+m)+m) (6*a*(z+m)) R hw h1
    (by linarith) (by linarith)
  linarith

theorem chord (z a k c q A d R : ℝ) (hz : 0 ≤ z)
    (hq : 0 < q) (h1 : q ≤ 1)
    (ha : R ≤ 1+2*a+2*z*a) (hb : R < k+2*z*a*(1+c))
    (hA : (1-q)*(1+2*a)+q*k ≤ A) (hd : a*(1+c*q) ≤ d) :
    R < A + 2*z*d := by
  have h := mul_lt_mul_of_pos_left hb hq
  have j := mul_le_mul_of_nonneg_left ha (sub_nonneg.mpr h1)
  have f := mul_le_mul_of_nonneg_left hd hz
  linarith

theorem balance (q y d v l : ℝ) (hd : 0 ≤ d)
    (hl : 0 ≤ l) (h : q ≤ y → d ≤ l)
    (hv : q*d+|y-q| * l ≤ v) : y*d ≤ v := by
  rcases le_total q y with he | he
  · rw [abs_of_nonneg (sub_nonneg.mpr he)] at hv
    nlinarith [mul_le_mul_of_nonneg_left (h he) (sub_nonneg.mpr he)]
  · nlinarith [mul_le_mul_of_nonneg_right he hd,mul_nonneg (abs_nonneg (y-q)) hl]

theorem sign_cost (q y d a U : ℝ) (hq : 0 ≤ q) (ha : 0 ≤ a)
    (hy : 2*y ≤ 1-q) (hd : (1-q)*d^2 ≤ a^2) (hu : a ≤ 2*U) :
    2*y*q*d^2 ≤ 2*U*a*q := by
  have hh : 2*y*d^2 ≤ 2*U*a := by
    nlinarith [mul_le_mul_of_nonneg_right hy (sq_nonneg d), mul_le_mul_of_nonneg_right hu ha]
  linarith [mul_le_mul_of_nonneg_right hh hq]

theorem pair_slack (A B H K w v : ℝ) (hw : w*v=1) :
    (w*A+v*B)*(w*H+v*K) = A*K+B*H+w^2*A*H+v^2*B*K := by
  have h := congrArg (fun x => (A*K+B*H)*x) hw
  linarith



#print axioms midpoint
#print axioms signed_correction
#print axioms affine_comparison
#print axioms single
#print axioms chord
#print axioms balance
#print axioms sign_cost
#print axioms pair_slack
end PowerCenter
