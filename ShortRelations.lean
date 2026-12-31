import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace ShortRelations
open Finset Real
set_option maxHeartbeats 2600000

theorem sineStep (s h : ℝ) :
    sin (s-h)+sin (s+h) = 2*cos h*sin s := by
  rw [sin_sub,sin_add]
  ring

theorem correlation (n : ℕ) (p l r m : Fin n → ℝ) (c : ℝ)
    (hp : ∀ i, 0 ≤ p i)
    (step : ∀ i, 2*c*m i ≤ l i+r i) :
    2*c*(∑ i, p i*m i) ≤ (∑ i, p i*l i)+(∑ i, p i*r i) := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i _
  linarith [mul_le_mul_of_nonneg_left (step i) (hp i)]

theorem attenuation (n : ℕ) (l r m : Fin n → ℝ) (c : ℝ)
    (sym : ∑ i, l i = ∑ i, r i)
    (step : ∀ i, 2*c*m i ≤ l i+r i)
    (denom : 0 < ∑ i, m i) :
    c ≤ (∑ i, r i)/(∑ i, m i) := by
  apply (le_div_iff₀ denom).mpr
  have h := sum_le_sum (s:=univ) (fun i _ => step i)
  rw [← mul_sum, sum_add_distrib, sym] at h
  linarith

theorem twoDisks (M d x y : ℝ) (hd : 0<d) (hu : d≤1)
    (first : (M-d*M+x)^2+y^2 ≤ 1) (second : (x-d*M)^2+y^2 ≤ (d*M)^2) :
    d*(M-d*M)^2+x^2+y^2 ≤ d := by
  linarith [mul_le_mul_of_nonneg_left first hd.le,
    mul_le_mul_of_nonneg_left second (sub_nonneg.mpr hu)]

theorem bound (M d B Z : ℝ) (hd : 0<d) (hb : 0<B)
    (upper : d*(M-d*M)^2+Z ≤ d)
    (lower : (d*M)^2 ≤ B^2*Z) :
    M^2*((1-d)^2+d/B^2) ≤ 1 := by
  rw [mul_add, ← mul_div_assoc, ← le_sub_iff_add_le', div_le_iff₀ (by positivity)]
  apply (mul_le_mul_iff_right₀ hd).mp
  linarith [mul_le_mul_of_nonneg_left upper (sq_nonneg B)]

theorem monotoneBracket (c d z : ℝ) (hc : 1/2 ≤ c) (hd : c ≤ d) (hz : 1 ≤ z) :
    (1-c)^2+c*z ≤ (1-d)^2+d*z := by
  linarith [mul_nonneg (sub_nonneg.mpr hd) (show 0 ≤ c+d+z-2 by linarith)]

theorem strictImprovement (B η : ℝ) (hb : B≤1) (he : 0<η) :
    B < (B+η)/(1+3*η/4) := by
  apply (lt_div_iff₀ (by positivity)).mpr
  linarith [mul_le_mul_of_nonneg_right hb he.le]



#print axioms sineStep
#print axioms correlation
#print axioms attenuation
#print axioms twoDisks
#print axioms bound
#print axioms monotoneBracket
#print axioms strictImprovement
end ShortRelations
