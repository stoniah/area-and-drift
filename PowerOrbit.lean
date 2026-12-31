import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

noncomputable section
namespace PowerOrbit
set_option maxHeartbeats 2600000

theorem balance (p q u v : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hu : 0 < u) (hv : 0 < v) (e : u*v = 1) :
    2*p*q ≤ (u+v)*p*q := by
  have a : 2 ≤ u+v := by nlinarith [sq_nonneg (u-v)]
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right a hp) hq

theorem subadditive (a w s z : ℝ) (h : 0 ≤ a) (h' : a ≤ 1) (hw : w ≤ z) (hs : s ≤ z) :
    a*s+(1-a)*w ≤ z := by
  linarith [mul_le_mul_of_nonneg_left hs h, mul_le_mul_of_nonneg_left hw (sub_nonneg.mpr h')]

theorem adverse (U V P T C K L d Z v : ℝ)
    (hu : 0 ≤ U) (hv : 0 ≤ V) (hd : 0 < d)
    (e1 : d*(C-Z)=2*P*T) (e2 : d*K=P) (e3 : d*L=T)
    (hv' : v < C+2*K*V+2*L*U) :
    8*d*(v-Z) < 16*(P+U)*(T+V) := by
  linarith [mul_lt_mul_of_pos_left hv' hd, mul_nonneg hu hv,
    congrArg (fun z : ℝ => z*V) e2, congrArg (fun z : ℝ => z*U) e3]

theorem threshold (k a : ℝ) (hk : k ≤ 1+2*a) (h : 0 < k) :
    k^2 ≤ 1+2*a+2*k*a := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hk) (show 0 ≤ k+1 by linarith)]

theorem mid_slope (a : ℝ) (h : a ≤ 2/5) :
    (3-a)/2*(1+a) ≤ 7/10*(37/15+a^2) := by
  nlinarith [sq_nonneg (a-2/5)]

theorem mid_tangent (k K L C u e v m t : ℝ)
    (hu : m*(e-k) ≤ u) (he : k ≤ e) (hL : K ≤ L)
    (base : k^2 < C+2*k*K) (slope : t ≤ 2*(K+m*(L-K)))
    (line : v ≤ k^2+t*(e-k)) :
    v < C+2*K*(e-u)+2*L*u := by
  linarith [mul_le_mul_of_nonneg_left hu (sub_nonneg.mpr hL),
    mul_le_mul_of_nonneg_right slope (sub_nonneg.mpr he)]

theorem margins :
    (4/3:ℝ)^12 < 2^5 ∧ (2:ℝ)^5 < (134/100:ℝ)^12 ∧
    (129/100:ℝ)^5*(52/100)^2 < 1 ∧ (108/100:ℝ)^5*(56/100)^2 < 1 := by norm_num



#print axioms balance
#print axioms subadditive
#print axioms adverse
#print axioms threshold
#print axioms mid_slope
#print axioms mid_tangent
#print axioms margins
end PowerOrbit
