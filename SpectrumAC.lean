import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Scalar estimates for the stratification of quadratic areas by the scalar
atomic condition. The exterior-algebra reduction is by hand. -/
noncomputable section
namespace SpectrumAC
set_option maxHeartbeats 2400000

theorem chord {a t : ℝ} (ha : t ≤ a) (hb : a ≤ 1+t) :
    a^2+t*(1+t) ≤ (1+2*t)*a := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]

theorem inverse_chord {a t : ℝ} (ht : 0 < t) (ha : t ≤ a) (hb : a ≤ 1+t) :
    t*(1+t)*(1+2*t) / a ≤ 1+3*t+3*t^2-a^2 := by
  rw [div_le_iff₀ (lt_of_lt_of_le ht ha)]
  have hn := mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)
  nlinarith [mul_nonneg hn (show 0 ≤ a+1+2*t by linarith)]

theorem sum_lower {a b m t : ℝ} (ht : 0 ≤ t) (hu : t ≤ 1) (hm : 0 ≤ m)
    (ha : m+t*(1+t) ≤ (1+2*t)*a)
    (hb : m+(1-t)*(2-t) ≤ (3-2*t)*b) :
    m+2/3 ≤ a+b := by
  have hp : 0 < 3-2*t := by linarith
  have hq : 0 < 1+2*t := by linarith
  apply le_of_mul_le_mul_left _ (mul_pos hp hq)
  nlinarith [mul_le_mul_of_nonneg_left ha hp.le,
    mul_le_mul_of_nonneg_left hb hq.le,
    mul_nonneg hm (sq_nonneg (1-2*t)),
    mul_nonneg ht (sub_nonneg.mpr hu)]

theorem inverse_sum {a b t : ℝ} (ht : 0 < t) (hu : t ≤ 1/2)
    (ha : t*(1+t)*(1+2*t)*a ≤ 1+3*t+3*t^2-(1-t)^2)
    (hb : (1-t)*b ≤ 1) : a+b ≤ 6 := by
  have hp : 0 < 1-t := by linarith
  have hq : 0 < (1+t)*(1+2*t) := mul_pos (by linarith) (by linarith)
  have hc : (1+t)*(1+2*t)*a ≤ 5+2*t := by
    apply le_of_mul_le_mul_left _ ht
    nlinarith
  have hr : 0 ≤ 2-t-2*t^2 := by nlinarith
  apply le_of_mul_le_mul_left _ (mul_pos hp hq)
  nlinarith [mul_le_mul_of_nonneg_left hc hp.le,
    mul_le_mul_of_nonneg_left hb hq.le, mul_nonneg ht.le hr]

theorem angle_budget {B C m d : ℝ} (hb : 0 ≤ B) (hm : 0 ≤ m) (hB : B ≤ 6)
    (hC : C ≤ 3*m) (hd : m+2/3 ≤ d) : 4*B*C ≤ 27*d^2 := by
  have hl : 8*m ≤ 3*d^2 := by nlinarith [sq_nonneg (m-2/3)]
  nlinarith [mul_le_mul_of_nonneg_left hC hb,
    mul_le_mul_of_nonneg_right hB hm]

theorem mixed_sign {d W a b B C q : ℝ} (hd : 0 < d) (hw : 0 < W)
    (hq : q^2 = B*C) (hc : 4*B*C ≤ 27*d^2)
    (ha : (d-q)*W ≤ 2*(a*b)) : 0 < W + a*b/d := by
  have hk : q < 3*d := by nlinarith
  have hdiv : -W < a*b/d := by
    rw [lt_div_iff₀ hd]
    nlinarith [mul_lt_mul_of_pos_right hk hw]
  linarith

theorem endpoint (z : ℝ) :
    1+z^2-(1+z)^2/2 = (1-z)^2/2 := by ring

theorem trace_convex {a b : ℝ} (ha : 0 ≤ a) (ha' : a ≤ 1)
    (hb : 0 ≤ b) (hb' : b ≤ 1) : 0 ≤ a*b - max 0 (a+b-1) := by
  apply sub_nonneg.mpr
  apply max_le (mul_nonneg ha hb)
  nlinarith [mul_nonneg (sub_nonneg.mpr ha') (sub_nonneg.mpr hb')]



#print axioms chord
#print axioms inverse_chord
#print axioms sum_lower
#print axioms inverse_sum
#print axioms angle_budget
#print axioms mixed_sign
#print axioms endpoint
#print axioms trace_convex
end SpectrumAC
