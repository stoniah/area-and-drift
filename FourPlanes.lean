import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace FourPlanes
set_option maxHeartbeats 3200000
open Real

/-- Expansion of the simple graph support.
The four inputs A,B,C,D are partial derivatives divided by the area. -/
def det2 (a b c d : ℝ) : ℝ := a*d-b*c

def support (A B C D s h w z : ℝ) : ℝ :=
  let a := (A+B)/2
  let b := (C-D)/2
  let c := (C+D)/2
  let d := (A-B)/2
  det2 (1+a*(s+h)+b*(w-z)) (a*(w+z)+b*(s-h))
       (c*(s+h)+d*(w-z)) (1+c*(w+z)+d*(s-h))

theorem supportExpansion (A B C D s h w z : ℝ) :
    support A B C D s h w z =
      1+A*s+B*h+C*w+D*z+(A^2-B^2-C^2+D^2)/4*(s^2-h^2-w^2+z^2) := by
  unfold support det2
  ring

/-- The diagonal graph with entries x,y and diagonal logarithmic gradient p,q.
The inputs i,j,k,l are the coordinates of an arbitrary ambient vector. -/
def act (x y p q i j k l : ℝ) : ℝ × ℝ × ℝ × ℝ :=
  let a := (1-p*x)*i+p*k
  let b := (1-q*y)*j+q*l
  (a,b,x*a,y*b)

theorem exactAverage (x y p q i j k l : ℝ) (zero : x*p+y*q=0) :
    act x y p q i j k l + act (-x) (-y) (-p) (-q) i j k l +
    act y x q p i j k l + act (-y) (-x) (-q) (-p) i j k l =
    (4*i,4*j,0,0) := by
  simp only [act, Prod.mk_add_mk, Prod.mk.injEq]
  exact ⟨by linarith [congrArg (fun a : ℝ => i*a) zero],
    by linarith [congrArg (fun a : ℝ => j*a) zero],
    by linarith [congrArg (fun a : ℝ => k*a) zero],
    by linarith [congrArg (fun a : ℝ => l*a) zero]⟩

theorem swapTrace (t u T U : ℝ) :
    (t+u)*((T+U)/2)+(t-u)*((T-U)/2) = t*T+u*U := by ring

def radial (t a δ v : ℝ) := 2*δ*t^2+(a-t^4)*v^2+v^4

theorem radialIdentity (t a δ v : ℝ) :
    t*(2*t*(δ-t^2*v^2))+((a+t^4)*v+v^3)*v = radial t a δ v := by
  unfold radial
  ring

theorem negativeTest (t : ℝ) (ht : 0 < t) (small : 4*t^2 < 1) :
    radial t (t^6) (t^10) (t^3) < 0 := by
  unfold radial
  linarith [mul_pos (sub_pos.mpr small) (show 0 < t^10 by positivity)]

theorem rootExists (t : ℝ) (ht : 0 < t) (small : 4*t^2 < 1) :
    ∃ v, 0 < v ∧ v < t^3 ∧ radial t (t^6) (t^10) v = 0 := by
  have neg := negativeTest t ht small
  have pos : 0 < radial t (t^6) (t^10) 0 := by
    unfold radial
    simp
    positivity
  have hc : Continuous (fun v => radial t (t^6) (t^10) v) := by
    unfold radial
    fun_prop
  obtain ⟨v,hv,he⟩ := intermediate_value_Icc' (show (0:ℝ) ≤ t^3 by positivity)
    hc.continuousOn (show (0:ℝ) ∈ Set.Icc (radial t (t^6) (t^10) (t^3))
      (radial t (t^6) (t^10) 0) from ⟨neg.le,pos.le⟩)
  exact ⟨v,lt_of_le_of_ne hv.1 (by intro e; subst v; exact pos.ne he.symm),
    lt_of_le_of_ne hv.2 (by intro e; subst v; exact neg.ne he),he⟩

theorem transverseSquare (h t v s : ℝ) :
    h^2/2 - 16*t^6*v^2*s^2 ≤ (h-4*t^3*v*s)^2 := by
  linarith [sq_nonneg (h-8*t^3*v*s)]

theorem mixedControl (t s y w : ℝ) :
    -(y^2*s^2)/2-32*t^2*w^2 ≤ 8*t*s*y*w := by
  linarith [sq_nonneg (y*s+8*t*w)]

theorem longitudinal (δ Y V D e : ℝ) (hd : 0 ≤ δ) (hy : 0 ≤ Y) (hv : 0 ≤ V)
    (bound : D ≤ δ/4+3*Y/4-V/4) (cost : e ≤ 1/8) :
    δ+Y/2+V/8 ≤ 2*δ+2*Y-e*V-Y/2-D := by
  linarith [mul_le_mul_of_nonneg_right cost hv]

theorem patch (a b d l R : ℝ) (ha : 0 < a) (hr : 0 < R)
    (hl : 0 ≤ l) (hu : l ≤ 1) (hb : b ≥ (1-l)*a + l*1000000*R)
    (hd : d ≤ 32*l*R) : 0 < b-d := by
  rcases hl.eq_or_lt with h | h
  · subst l
    linarith
  · linarith [mul_nonneg (sub_nonneg.mpr hu) ha.le, mul_pos h hr]

theorem threeBalance (l m z w d : ℝ)
    (hz : z+d*l=0) (hw : w=d*m) :
    m*(1-z)+l*(1-w)=m+l ∧ m*l+l*(-m)=0 ∧ m*z+l*w=0 := by
  rw [hw, show z = -d*l by linarith]
  exact ⟨by ring, by ring, by ring⟩

theorem threeNegative (t g l z : ℝ) (ht : 0 < t) (small : 12*t^2 < 1)
    (low : 0 < g) (high : g < 2) (hl : l < 2*t)
    (hz : 2*g*z=4*t^12-t^10) : z+t^10*t*l<0 := by
  have b := mul_lt_mul_of_pos_left hl (show 0 < t^10*t by positivity)
  have c := mul_lt_mul_of_pos_right high (show 0 < t^12 by positivity)
  have d := mul_lt_mul_of_pos_right small (show 0 < t^10 by positivity)
  by_contra! h
  linarith [mul_lt_mul_of_pos_left b low, mul_nonneg low.le h]

theorem threeRootBound (t g l a δ v : ℝ)
    (ht : 0<t) (hg : 1≤g) (hl : t/2 < l) (ha : 0<a) (hd : 0<δ)
    (hz : 2*δ*t^2+(a-t^4)*v^2+v^4+2*g*δ*t*l=0) : 3*δ<t^2*v^2 := by
  have lpos : 0 < l := by linarith
  have e : t/2 < g*l := by nlinarith
  apply (mul_lt_mul_iff_left₀ (show 0<t^2 by positivity)).mp
  linarith [mul_lt_mul_of_pos_left e (show 0 < δ*t by positivity),
    mul_nonneg ha.le (sq_nonneg v), show 0 ≤ v^4 by positivity]

theorem thirdGraphDerivative (t b b₀ z₀ h d : ℝ) (hz : z₀= -t*b₀) :
    (b₀*h-t*d)-b*((1-z₀)*h+t*(b₀*h-t*d)) =
      (b₀-b-2*t*b₀*b)*h-t*(1-t*b)*d := by
  rw [hz]
  ring

theorem transversal (t b c d : ℝ) (ht : 0<t) (hb : b<0)
    (gap : -t/4 < c) (small : c < t/4) (hd : 1/4 ≤ |d|) :
    c-t*(1-t*b)*d ≠ 0 := by
  have h : t < t*(1-t*b) := by linarith [mul_neg_of_pos_of_neg (sq_pos_of_pos ht) hb]
  intro e
  rcases le_abs.mp hd with h1|h2
  · nlinarith
  · nlinarith



#print axioms supportExpansion
#print axioms exactAverage
#print axioms swapTrace
#print axioms radialIdentity
#print axioms negativeTest
#print axioms rootExists
#print axioms transverseSquare
#print axioms mixedControl
#print axioms longitudinal
#print axioms patch
#print axioms threeBalance
#print axioms threeNegative
#print axioms threeRootBound
#print axioms thirdGraphDerivative
#print axioms transversal
end FourPlanes
