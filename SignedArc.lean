import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace SignedArc
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

theorem even_disk (m C S : ℝ) (hm : 0 ≤ m) (hm' : m ≤ 1/4) (h : C^2+S^2 ≤ 1) :
    (m*(4*m)*(1-C))^2 + (m*(2-4*m)*S)^2 ≤ 2*(m*(4*m)*(1-C)) := by
  have hc : 0 ≤ 1-C := by nlinarith [sq_nonneg S]
  have h1 : (1-C)^2 ≤ 2*(1-C) := by nlinarith [sq_nonneg S]
  have h2 : S^2 ≤ 2*(1-C) := by nlinarith [sq_nonneg (1-C)]
  have h3 : (4*m)^2+(2-4*m)^2 ≤ 4 := by nlinarith
  linarith [mul_le_mul_of_nonneg_left h1 (sq_nonneg (m*(4*m))),
    mul_le_mul_of_nonneg_left h2 (sq_nonneg (m*(2-4*m))),
    mul_le_mul_of_nonneg_right h3 (show 0 ≤ 2*m^2*(1-C) by positivity)]

theorem odd_disk (c s : ℝ) (hc : 16/100 ≤ c) (hu : c ≤ 28/100)
    (hs : -23/100 ≤ s) (hv : s ≤ 23/100) : c^2+s^2 ≤ 2*c := by
  nlinarith

theorem first_disk (a H c s : ℝ) (he : (1-2*a)^2+H^2 = 1)
    (hc : 2*a ≤ c) (h : c ≤ 1) (hs : 0 ≤ s) (hu : s ≤ H) :
    c^2+s^2 ≤ 2*c := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hc) (show 0 ≤ 2-c-2*a by linarith)]

theorem shift (a d C : ℝ) (hd : 0 ≤ d) (hu : d ≤ 1/100) (hc : 1/2 ≤ C) :
    2*a ≤ 2*(a-d) + 2*d*((2-8*d)*C+8*d) := by
  nlinarith [mul_nonneg (show 0 ≤ 2*d*(2-8*d) by nlinarith)
    (sub_nonneg.mpr hc)]

theorem cubic (d p : ℝ) :
    2*d*(4*(2*d))*(p*(2*d))/2 = 16*p*d^3 := by ring

theorem penalty (x y b w : ℝ) (h : y ≤ x) (hb : 0 < b) (hw : 0 ≤ w)
    (he : x+b*w = y) : w = 0 := by
  by_contra hn
  linarith [mul_pos hb (lt_of_le_of_ne hw (Ne.symm hn))]

theorem spread (s c b l u : ℝ) :
    s - (c+l) + b*((c+u)-(c+l)) = (s-c)-(1+b)*l+b*u := by ring

theorem grid_error (b h : ℝ) : (1+b)*h^2/8+b*h^2/8 = (1+2*b)*h^2/8 := by ring

#print axioms even_disk
#print axioms odd_disk
#print axioms first_disk
#print axioms shift
#print axioms cubic
#print axioms penalty
#print axioms spread
#print axioms grid_error
end SignedArc
