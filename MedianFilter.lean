import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

noncomputable section
namespace MedianFilter
set_option maxHeartbeats 2400000
def F (u : ℝ) := 3*u^2 - 2*u^3

theorem median (u : ℝ) : F u = u^3 + 3*u^2*(1-u) := by unfold F; ring

theorem margin {u : ℝ} (h : 0 ≤ u) (h' : u ≤ 1) :
    3*(u*(1-u))^2 ≤ F u * (1-F u) := by
  have he : F u * (1-F u) = (u*(1-u))^2 * (3+4*u*(1-u)) := by
    unfold F
    ring
  rw [he]
  have h0 := mul_nonneg (sq_nonneg (u*(1-u))) (mul_nonneg h (sub_nonneg.mpr h'))
  linarith only [h0]

theorem tangent {a b d x : ℝ} (ha : 0 < a) (h : b^2=a^2+2*a*x+d) :
    b ≤ a+x+d/(2*a) := by
  have hh : 0 < 2*a := by linarith
  rw [← sub_le_iff_le_add', le_div_iff₀ hh]
  nlinarith [sq_nonneg (a-b)]

theorem ellipse {a b c d x : ℝ} (ha : 0 < a) (ha' : a < 1)
    (hb : b^2=a^2+2*a*x+d) (hc : c^2=(1-a)^2+2*(1-a)*(-x)+d) :
    b+c ≤ 1+d/(2*a*(1-a)) := by
  have hu := add_le_add (tangent ha hb) (tangent (sub_pos.mpr ha') hc)
  have he : a+x+d/(2*a)+(1-a+-x+d/(2*(1-a)))=1+d/(2*a*(1-a)) := by
    have hh : 0 < 1-a := by linarith
    field_simp
    ring
  exact hu.trans_eq he

theorem target {x b a : ℝ} (hx : x ≤ 1) (ha : 0 ≤ a)
    (hb : a ≤ b^2/16) :
    1+3*b^2/16 ≤ 1-(x*a-b*(b/4)) := by
  nlinarith [mul_le_mul_of_nonneg_right hx ha]

theorem target_circle {b a : ℝ} (ha : 0 ≤ a) (ha' : a ≤ 1)
    (h : (1-a)^2+(b/4)^2=1) :
    a ≤ b^2/16 := by
  nlinarith



#print axioms median
#print axioms margin
#print axioms tangent
#print axioms ellipse
#print axioms target
#print axioms target_circle
end MedianFilter
