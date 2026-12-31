import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace PhaseInverse
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

theorem difference (a b c d : ℝ) :
    (1-(a+c)^2-(b+d)^2)-(1-a^2-b^2) = -2*(a*c+b*d)-(c^2+d^2) := by
  ring

theorem bias (s : Finset ι) (w u v x y : ι → ℝ)
    (eq : ∀ i ∈ s, w i ≠ 0 →
      (u i+x i)^2 + (v i+y i)^2 = (u i)^2 + (v i)^2) :
    ∑ i ∈ s, w i*(u i*x i+v i*y i) =
      -(∑ i ∈ s, w i*((x i)^2+(y i)^2))/2 := by
  rw [← Finset.sum_neg_distrib, Finset.sum_div]
  refine Finset.sum_congr rfl ?_
  intro i hi
  by_cases hw : w i = 0
  · simp [hw]
  have h := congrArg (fun r : ℝ => w i*r) (eq i hi hw)
  linarith

theorem first_stationary (a b x y : ℝ) (ha : 0 < a) (hy : y = 0)
    (hc : a*x+b*y=0) : x=0 := by
  rw [hy, mul_zero, add_zero] at hc
  exact (mul_eq_zero.mp hc).resolve_left ha.ne'

theorem positive_curvature (k w u h : ℝ) (hu : 0 < u) (hw : 0 < w)
    (hh : 0 < h) (he : w*h ≤ k*u) : 0 < k := by
  by_contra! h'
  exact (not_lt.mpr (he.trans (mul_nonpos_of_nonpos_of_nonneg h' hu.le)))
    (mul_pos hw hh)

theorem move_factor (x r s b : ℝ) :
    b*(1-s*x)-b*(1-r*x) = b*x*(r-s) := by ring

theorem primitive_sign (x a b u v : ℝ) :
    2*((-x*b)*u+(x*a)*v) = -x*(2*(b*u-a*v)) := by ring

theorem split (x d a b t : ℝ) :
    (a-2*d)*x + (b+d)*(x-t) + d*(x+t) = a*x+b*(x-t) := by ring

theorem room (p d : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1) (hd : 0 ≤ d)
    (h : 4*d ≤ p) : 2*d+d^2 ≤ p := by
  nlinarith



#print axioms difference
#print axioms bias
#print axioms first_stationary
#print axioms positive_curvature
#print axioms move_factor
#print axioms primitive_sign
#print axioms split
#print axioms room
end PhaseInverse
