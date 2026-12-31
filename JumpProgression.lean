import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

noncomputable section
namespace JumpProgression
open Real
set_option maxHeartbeats 2600000

theorem common_phase (U V d : ℝ) (hv : 0 ≤ V) (hd : d^2 ≤ 4)
    (test : 2-d^2/2*V ≤ U) : 2-2*V ≤ U := by nlinarith

theorem reflected (a b c s C S : ℝ) :
    (C-(1-a+a*c))^2 + (S-b*s)^2 -
    ((C-a*c+1-a)^2+(S-b*s)^2) = 4*(1-a)*(a*c-C) := by ring

theorem exclusion (a : ℝ) (lo : 1/2 < a) (hi : a < 1) :
    4*(1-a)^2+(1+a/2)^2 < (2-a/2)^2 := by
  nlinarith [mul_pos (show 0 < 4*a-1 by linarith) (sub_pos.mpr hi)]

theorem pair_numerator (j k t : ℝ) :
    2*(k*sin (j*t)*cos (k*t)-j*cos (j*t)*sin (k*t)) =
    (k-j)*sin ((j+k)*t)-(j+k)*sin ((k-j)*t) := by
  rw [add_mul j k,sub_mul k j t,sin_add,sin_sub]
  ring

theorem affine_derivative (A B y r : ℝ)
    (h : cos r < 1)
    (e : A*sin (y-r) + A*sin (y+r) = 2*B)
    (v : A*sin y = B) : B = 0 := by
  rw [sin_sub,sin_add] at e
  have p : B*(1-cos r) = 0 := by
    linarith [congrArg (fun z : ℝ => z*cos r) v]
  exact (mul_eq_zero.mp p).resolve_right (sub_pos.mpr h).ne'

theorem endpoint_balance (a b r : ℝ) (hr : 0 < r)
    (he : (a+b)/2*(1-r)^2+(a-b)/2*(1+r)^2 =
       (a+b)/2*(1-r)+(a-b)/2*(1+r)) : b = a*r := by
  apply mul_left_cancel₀ hr.ne'
  linarith



#print axioms common_phase
#print axioms reflected
#print axioms exclusion
#print axioms pair_numerator
#print axioms affine_derivative
#print axioms endpoint_balance
end JumpProgression
