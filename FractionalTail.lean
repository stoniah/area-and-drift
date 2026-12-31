import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace FractionalTail
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

theorem two_points (t p : ℝ) (hp : p ≠ 0) :
    (1-t/p)*t+(t/p)*(t-p)=0 := by
  field_simp
  ring

theorem projection_loss (a b u v : ℝ) (hw : a^2+b^2=1)
    (hu : u^2+v^2≤1) : a*u+b*v≤1 := by
  nlinarith [sq_nonneg (u-a),sq_nonneg (v-b)]

theorem contact_diff (p q d c : ℝ) (hc : 0<c)
    (hp : p ≤ 1) (hq : c*(1-q) ≤ d) :
    c*(p-q) ≤ d := by
  linarith [mul_nonneg hc.le (sub_nonneg.mpr hp)]

theorem complex_projection (a b x y q : ℝ) :
    a*(x+q*y)-b*(y-q*x) = (a*x-b*y)+q*(a*y+b*x) := by
  ring

theorem polynomial_margin (p q : ℝ)
    (hp : 7/1000 ≤ p) (he : |p-q| ≤ 2/1000) :
    1/200 ≤ q := by
  linarith [(abs_le.mp he).2]

theorem truncate_cost (M A B C L D : ℝ)
    (h : M-A-B-C ≤ L) (u : L ≤ D) : M ≤ A+B+C+D := by
  linarith


theorem scale_inequality (m t d n p k w : ℝ) (hw : 0 ≤ w) (ht : 0 ≤ t)
    (hk : 0 ≤ k) (hm : m ≤ k*(w*(t+d)+n))
    (hn : n ≤ w*p) : m+w*(d+p) ≤ (k+1)*w*(t+d+p) := by
  linarith [mul_le_mul_of_nonneg_left hn hk,mul_nonneg hw ht]

theorem scale_growth (F G K S B T : ℝ) (hS : 0 ≤ S)
    (h₁ : B ≤ F) (h₂ : S*F ≤ G) (h₃ : G ≤ K*T) :
    S*B ≤ K*T := by
  exact le_trans (mul_le_mul_of_nonneg_left h₁ hS) (le_trans h₂ h₃)

#print axioms two_points
#print axioms projection_loss
#print axioms contact_diff
#print axioms complex_projection
#print axioms polynomial_margin
#print axioms truncate_cost
#print axioms scale_inequality
#print axioms scale_growth
end FractionalTail
