import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace EdgeRoot
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

/-- Small-argument bounds used by the integer certificate, before
the repeated squarings. -/
theorem exponential (x : ℝ) (hx : 0 ≤ x) :
    1-x ≤ Real.exp (-x) ∧ Real.exp (-x) ≤ 1-x+x^2/2 := by
  constructor
  · linarith [Real.add_one_le_exp (-x)]
  rw [Real.exp_neg, inv_le_iff_one_le_mul₀ (Real.exp_pos _)]
  have hp : 0 ≤ 1-x+x^2/2 := by nlinarith [sq_nonneg (x-1)]
  have h := mul_le_mul_of_nonneg_right (Real.quadratic_le_exp_of_nonneg hx) hp
  nlinarith only [h, sq_nonneg (x^2)]

theorem repeated (x : ℝ) (hx : 0 ≤ x) (hb : x ≤ 1) (n : ℕ) :
    (1-x)^n ≤ Real.exp (↑n*(-x)) ∧ Real.exp (↑n*(-x)) ≤ (1-x+x^2/2)^n := by
  rw [Real.exp_natCast_mul]
  exact ⟨pow_le_pow_left₀ (sub_nonneg.mpr hb) (exponential x hx).1 n,
    pow_le_pow_left₀ (Real.exp_pos _).le (exponential x hx).2 n⟩

theorem gammaMonotone (x y : ℝ) (hx : 0 ≤ x) (hxy : x ≤ y) :
    1-Real.exp (-x)*(1+x+x^2/2) ≤ 1-Real.exp (-y)*(1+y+y^2/2) := by
  have hp : 0 ≤ 1+x+x^2/2 := by positivity
  have h := mul_le_mul_of_nonneg_right
    (Real.quadratic_le_exp_of_nonneg (sub_nonneg.mpr hxy)) hp
  have h₂ : 1+y+y^2/2 ≤ Real.exp (y-x)*(1+x+x^2/2) := by
    nlinarith only [h, mul_nonneg (sq_nonneg x) (sub_nonneg.mpr hxy),
      mul_nonneg hx (sq_nonneg (y-x)), mul_nonneg (sq_nonneg x) (sq_nonneg (y-x))]
  have h₃ := mul_le_mul_of_nonneg_left h₂ (Real.exp_pos (-y)).le
  rw [← mul_assoc, ← Real.exp_add, show -y+(y-x) = -x by ring] at h₃
  linarith

theorem angular (c x y : ℝ) (hc : -1 ≤ c) (hx : 0 ≤ x)
    (hxy : x ≤ y) (hy : y < 1) :
    x^2*(1+x*c)/(1-x^2) ≤ y^2*(1+y*c)/(1-y^2) := by
  have py : 0 ≤ y := hx.trans hxy
  rw [div_le_div_iff₀ (by nlinarith : 0 < 1-x^2) (by nlinarith : 0 < 1-y^2)]
  have h : 0 ≤ (y-x) * ((1-x)*(1-y)*(x+y+x*y)
           +(1+c)*(x*x+y*y+x*y-x*x*y*y)) := by
    have q : 0 ≤ x*x+y*y+x*y-x*x*y*y := by
      nlinarith [mul_nonneg (sq_nonneg x) (show 0 ≤ 1-y^2 by nlinarith)]
    have := sub_nonneg.mpr hxy
    have := sub_nonneg.mpr (hxy.trans hy.le)
    have := sub_nonneg.mpr hy.le
    have := show 0 ≤ 1+c by linarith
    positivity
  linarith only [h]

theorem determinant (s k a b c : ℝ) :
    ((1+s)+k*s*a)*((1+s)+k*s*b)-(k*s*c)^2 =
       (1+s)^2 + (1+s)*k*s*(a+b)+(k*s)^2*(a*b-c^2) := by ring

theorem polar (s x u v : ℝ) (hu : u^2+v^2=1) :
    (s/2*(1+x*u))*(s/2*(1-x*u)) - (s/2*x*v)^2 = s^2*(1-x^2)/4 := by
  linarith only [congrArg (fun t => s^2*x^2*t) hu]

theorem rootBracket (G : ℝ → ℝ) (h : StrictAnti G) (d : ℝ) (hd : G d = 0)
    (lo : 0 < G (48/100)) (hi : G (49/100) < 0) :
    48/100 < d ∧ d < 49/100 := by
  constructor
  · by_contra! h'
    linarith [h.antitone h']
  · by_contra! h'
    linarith [h.antitone h']



#print axioms exponential
#print axioms repeated
#print axioms gammaMonotone
#print axioms angular
#print axioms determinant
#print axioms polar
#print axioms rootBracket
end EdgeRoot
