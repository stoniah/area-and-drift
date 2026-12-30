import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

noncomputable section
namespace QuarticKernel
set_option maxHeartbeats 3200000

theorem plucker (x y u v p q r s : ℝ) :
    (p*v-q*u)*(x*s-y*r) =
      (x*v-y*u)*(p*s-q*r)-(p*y-q*x)*(r*v-s*u) := by
  ring

theorem harmonic (z A t s a b : ℝ) :
    3*A+2*(3*(-z^2/9)*(t^2+s^2-a^2-b^2)-(t^2+s^2-a^2-b^2))
    -3/2*((2*z*b/3)^2-((1-z/3)*s)^2-((1+z/3)*t)^2) =
    3*A-(1-z)^2*t^2/2-(1+z)^2*s^2/2+(2+2*z^2/3)*a^2+2*b^2 := by
  ring

theorem moment (z : ℝ) (hz : z ≤ 1) :
    (1+z)*(1-z)^2 ≤ 2*(1-z/3)^2 := by
  linarith [sq_nonneg z,mul_nonneg (sq_nonneg z) (sub_nonneg.mpr hz)]

theorem bessel {z r t s : ℝ} (hz : -1 < z) (hu : z < 1)
    (test : ∀ a b : ℝ,
      0 ≤ r-2*a*(1-z/3)*t+2*b*(1+z/3)*s+(1+z)*a^2/2+(1-z)*b^2/2) :
    (1-z)^2*t^2+(1+z)^2*s^2 ≤ r := by
  let a := 2*(1-z/3)*t/(1+z)
  let b := -2*(1+z/3)*s/(1-z)
  have pa : 0 < 1+z := by linarith
  have pb : 0 < 1-z := by linarith
  have ha : a*(1+z)=2*(1-z/3)*t := div_mul_cancel₀ _ pa.ne'
  have hb : b*(1-z)= -2*(1+z/3)*s := div_mul_cancel₀ _ pb.ne'
  have ra : (1-z)^2*t^2 ≤ (1+z)*a^2/2 := by
    apply le_of_mul_le_mul_left _ pa
    have d := congrArg (fun x : ℝ => x^2) ha
    linarith [mul_le_mul_of_nonneg_right (moment z hu.le) (sq_nonneg t)]
  have rb : (1+z)^2*s^2 ≤ (1-z)*b^2/2 := by
    apply le_of_mul_le_mul_left _ pb
    have d := congrArg (fun x : ℝ => x^2) hb
    linarith [mul_le_mul_of_nonneg_right (moment (-z) (by linarith)) (sq_nonneg s)]
  have aa := congrArg (fun x : ℝ => a*x) ha
  have bb := congrArg (fun x : ℝ => b*x) hb
  linarith [test a b]

theorem curvature (z A t s a b r : ℝ) (ha : r ≤ 4*A)
    (hb : (1-z)^2*t^2+(1+z)^2*s^2 ≤ r) :
    A+2*a^2+2*b^2 ≤
      3*A-(1-z)^2*t^2/2-(1+z)^2*s^2/2+(2+2*z^2/3)*a^2+2*b^2 := by
  linarith [sq_nonneg (z*a)]



#print axioms plucker
#print axioms harmonic
#print axioms moment
#print axioms bessel
#print axioms curvature
end QuarticKernel
