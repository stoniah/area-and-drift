import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace WeightedFaces
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

/- Four rows.  Dots are the four free graph velocities, with s,t in {±1}. -/
def minor (s t d e u v : ℝ) := (1 + s*d)*(1 + t*e) - s*t*u*v

theorem internal (u v d e : ℝ) :
    (1+d)*(-u)-u*(1-d) = -2*u ∧
    v*(1-e) - (1+e)*(-v) = 2*v := by
  constructor <;> ring

theorem diagonal (s t r : ℝ) : minor s t 0 0 r r = 1 - s*t*r^2 := by
  unfold minor
  ring

theorem variation (s t d e u v r h : ℝ) :
    minor s t (h*d) (h*e) (r+h*u) (r+h*v) =
      1-s*t*r^2 + h*(s*d+t*e-s*t*r*(u+v)) + h^2*s*t*(d*e-u*v) := by
  unfold minor
  ring

theorem stationarity (A B C d e u v r : ℝ) (root : (A-B)*r = C) :
    A*((d+e-r*(u+v))+(-d-e-r*(u+v))) +
    B*((d-e+r*(u+v))+(-d+e+r*(u+v))) +
    2*C*(u+v) = 0 := by
  rw [← root]
  ring

theorem below (A B C d e u v r : ℝ) (root : (A-B)*r = C) :
    A*((d+e+r*(u+v))+(-d-e+r*(u+v))) +
    B*((d-e-r*(u+v))+(-d+e-r*(u+v))) -
    2*C*(u+v) = 0 := by
  rw [← root]
  ring

theorem descent (A B C : ℝ) (h : 2*C < A-B) :
    -4*A+4*B+8*C < 0 := by linarith

theorem balance (a b c d e f : ℝ) :
    a - (a+b+c)/2 - (a+d+e)/2 + (a+b+c+d+e+f)/2 =
    (a+f)/2 := by ring

theorem exchange (x y z w : ℝ) (h : x+w = y+z) :
    x-y = z-w := by linarith

theorem cocycle (x y z : ℝ) : (x-y)+(y-z) = x-z := by ring

/- Two columns of responses sorted by opposite orientations. -/


theorem solve_pair (a b x y : ℝ) :
    ((x-b*y)+b*(y-a*x) = (1-a*b)*x) ∧
    (a*(x-b*y)+(y-a*x) = (1-a*b)*y) := by
  constructor <;> ring

theorem separation (a b : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1/2)
    (hb : b ≤ 1/2) : 3/4 ≤ 1-a*b := by nlinarith

theorem plane_block (x y z w : ℝ) (h : x+w = 1) (g : y*z = x*w) :
    x*x+y*z=x ∧ x*y+y*w=y ∧ z*x+w*z=z ∧ z*y+w*w=w := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> nlinarith [congrArg (· * x) h,
    congrArg (· * y) h, congrArg (· * z) h, congrArg (· * w) h]

theorem mass (T a d : ℝ) (h : T/2 ≤ a) (hd : d ≤ 2)
    (ht : 0 < T) : T*d ≤ 4*a := by nlinarith

theorem budget (T m n : ℝ) (hn : 0 < n) (ht : 0 < T)
    (h : n*m*4 < T) : (4*m/T) < 1/n := by
  rw [div_lt_div_iff₀ ht hn]
  linarith

theorem inside (x d m : ℝ) (h : m < x) (h' : m < 1-x)
    (hd : 0 ≤ d) (hd' : d ≤ m) : 0 < x-d ∧ x-d < 1-m := by
  constructor <;> linarith

theorem switching (x y z w : ℝ) :
    ((x+1)+(y-1)=x+y) ∧ ((z-1)+(w+1)=z+w) ∧
    ((x+1)+(z-1)=x+z) ∧ ((y-1)+(w+1)=y+w) := by
  constructor
  · ring
  exact ⟨by ring, by ring, by ring⟩

theorem support (a b t d : ℝ) (ha : t/2 ≤ a) (hb : 0 ≤ b) (hb' : b ≤ 1/2)
    (ht : 2 ≤ t) (hd : -1 ≤ d) : t/4 ≤ a+b*d := by
  nlinarith

#print axioms internal
#print axioms diagonal
#print axioms variation
#print axioms stationarity
#print axioms below
#print axioms descent
#print axioms balance
#print axioms exchange
#print axioms cocycle
#print axioms solve_pair
#print axioms separation
#print axioms plane_block
#print axioms mass
#print axioms budget
#print axioms inside
#print axioms switching
#print axioms support
end WeightedFaces
