import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace RankOrder
open Real
set_option maxHeartbeats 3200000

/-- The diagonal logarithm contribution in the two determinants. -/
theorem cosineLog (x : ℝ) (hx : x ≤ 1/2) :
    -log (1-x) ≤ x + 2*x^2 := by
  have hp : 0 < 1-x := by linarith
  have h := log_le_sub_one_of_pos (inv_pos.mpr hp)
  rw [log_inv] at h
  refine h.trans ?_
  rw [sub_le_iff_le_add, ← one_div, div_le_iff₀ hp]
  linarith [mul_nonneg (sq_nonneg x) (show 0 ≤ 1-2*x by linarith)]

theorem changeAngle (s c : ℝ) (hc : 0<c) (h : c^2+s^2=1) :
    s/c - c*s = s^3/c := by
  rw [sub_eq_iff_eq_add, div_eq_iff hc.ne', add_mul, div_mul_cancel₀ _ hc.ne']
  linarith [congrArg (fun z : ℝ => z*s) h]

theorem small (s η : ℝ) (hp : 0≤s) (he : 0≤η) (h : s≤16*η) :
    2*s^4+4*η*s^3+16*η^2*s^2 ≤ 592*η^2*s^2 := by
  have hh : s^2≤256*η^2 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right hh (sq_nonneg s),
    mul_le_mul_of_nonneg_right h (show 0≤η*s^2 by positivity)]

theorem large (s η : ℝ) (hp : 0≤s) (h : 16*η≤s) :
    4*η*s ≤ s^2-2*η*s := by
  linarith [mul_le_mul_of_nonneg_right (show 6*η≤s by linarith) hp]

theorem compare (x a b lo hi m η L : ℝ)
    (low : b - x - a ≤ 0) (high : x - a - hi ≤ 0)
    (logs : lo - b + hi ≤ 592*η^2*L) (cost : 2*a≤6*η*m) :
    lo ≤ 592*η^2*L+6*η*m := by linarith

theorem meanDistance (m L r η : ℝ) (hr : 0≤r) (hm : 0≤m)
    (h : (m+L)^2≤η^2*r*L) (hl : 0≤L) : L≤r*η^2 := by
  rcases hl.eq_or_lt with h0|h0
  · subst L
    positivity
  · apply le_of_mul_le_mul_right _ h0
    nlinarith [mul_nonneg hm hl]

theorem order (m r η L Y : ℝ) (hm : 0≤m) (he : 0≤η)
    (h : η≤1/128) (cost : L≤r*η^2)
    (avg : Y ≤ η^2*(m/2+L)) (pointwise : m ≤ Y+592*η^2*L+6*η*m) :
    m ≤ 700*η^4*r := by
  have e : 6*η+η^2/2≤1/10 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right e hm,
    mul_le_mul_of_nonneg_right cost (sq_nonneg η)]

theorem numerator (lam τ b R : ℝ) :
    let a := lam*τ^4*R^2/4
    let δ := lam*τ^2*b^2*R^2/8
    2*δ*(τ*R)^2+(a-lam*τ^4*R^2)*(b*R)^2= -lam*τ^4*b^2*R^4/2 := by
  dsimp
  ring

theorem endpoint (x g : ℝ) (hx : 0≤x) (hg : 0<g) (hb : g≤2) :
    -x/(4*g)≤ -x/8 := by
  rw [div_le_div_iff₀ (by positivity) (by norm_num)]
  linarith [mul_le_mul_of_nonneg_left hb hx]



#print axioms cosineLog
#print axioms changeAngle
#print axioms small
#print axioms large
#print axioms compare
#print axioms meanDistance
#print axioms order
#print axioms numerator
#print axioms endpoint
end RankOrder
