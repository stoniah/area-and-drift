import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

noncomputable section
namespace PowerLocal

/-- The factor left after taking the power difference out of R'. -/
theorem derivative (a b k x y : ℝ) (ha : 0 < a) (hb : 0 < b) (hb' : b < 1)
    (hx : 1 ≤ x) (hy : 1 ≤ y) (hk : k-1 ≤ 2*a) :
    a*(x^2-y^2)-(k-1)*b*(x-y) = (x-y)*(a*(x+y)-(k-1)*b) ∧
    0 < a*(x+y)-(k-1)*b := by
  constructor
  · ring
  · nlinarith [mul_le_mul_of_nonneg_right hk hb.le, mul_pos ha (sub_pos.mpr hb')]

/-- At the threshold the only possible cancellation is of order two. -/
theorem criticalJet (a k : ℝ) (ha : 0 < a) (hk : k = 1+2*a) :
    16*a*(1+k)-8*(k^2-1)=0 ∧
    16*((a+a^3)/6*(1+k)+a*(1+a^2)/2)-8*((k^2-1)/3-2*a^2)
      = 8*a/3*(2-k+6*a+a^2*(4+k)) ∧
    0 < 8*a/3*(2-k+6*a+a^2*(4+k)) := by
  subst k
  refine ⟨by ring, by ring, ?_⟩
  apply mul_pos (by positivity)
  have h : 0 < a^2*(4+(1+2*a)) := by positivity
  linarith

/-- At a zero coordinate, the continuous Q term is eventually small. -/
theorem zeroChart (W D Q L d a : ℝ) (ha : 0 < a) (hd : 0 ≤ d)
    (hl : a*d ≤ L) (hh : L ≤ 1) (hw : L*(1-L/4) ≤ W)
    (hd' : |D| ≤ d/2) (hq : |Q| ≤ a/2) :
    a*d/2 ≤ W+D*Q := by
  have hc : |D*Q| ≤ d/2*(a/2) := by
    rw [abs_mul]
    exact mul_le_mul hd' hq (abs_nonneg _) (by positivity)
  have h0 := le_trans (mul_nonneg ha.le hd) hl
  nlinarith [neg_le_abs (D*Q),mul_nonneg h0 (sub_nonneg.mpr hh)]

/-- Loss control for both endpoints from the midpoint and positive quartic jet.
The normalized chart bound is distance from each endpoint at most m+r. -/
theorem midpoint (A B R r m l u p c : ℝ)
    (ha : c*(p+m^2) ≤ A) (hb : c ≤ B)
    (hr : -(c/2)*r^4 ≤ R) (hc : 0 ≤ c) (hp : 0 ≤ p)
    (hl : 0 ≤ l) (hu : 0 ≤ u) (hl' : l ≤ m+r) (hu' : u ≤ m+r) :
    c/8*r^2*(p+l^2+u^2) ≤ A*r^2+B*r^4+R := by
  have h : p+l^2+u^2 ≤ 8*(p+m^2)+4*r^2 := by
    nlinarith [mul_self_le_mul_self hl hl',mul_self_le_mul_self hu hu',sq_nonneg (m-r)]
  linarith [mul_le_mul_of_nonneg_left h (show 0 ≤ c*r^2 by positivity),
    mul_le_mul_of_nonneg_right ha (sq_nonneg r),
    mul_le_mul_of_nonneg_right hb (show 0 ≤ r^4 by positivity)]

#print axioms derivative
#print axioms criticalJet
#print axioms zeroChart
#print axioms midpoint
end PowerLocal
