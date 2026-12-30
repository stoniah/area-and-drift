import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Coordinate check of a codimension two example. The interpretation of the
coefficient of the first variation in terms of the atomic condition is by hand. -/
noncomputable section
namespace AtomicExample
set_option maxHeartbeats 5500000

structure V where
  a : ℝ
  b : ℝ
  c : ℝ
  d : ℝ

structure Form where
  x : ℝ
  y : ℝ
  z : ℝ
  X : ℝ
  Y : ℝ
  Z : ℝ

def dot (u v : V) := u.a*v.a + u.b*v.b + u.c*v.c + u.d*v.d

structure Rows where
  a : V
  b : V
  c : V
  d : V

def act (L : Rows) (u : V) : V :=
  ⟨dot L.a u, dot L.b u, dot L.c u, dot L.d u⟩

def wedge (u v : V) : Form :=
  ⟨u.a*v.b-u.b*v.a, u.a*v.c-u.c*v.a, u.a*v.d-u.d*v.a,
   u.c*v.d-u.d*v.c, u.d*v.b-u.b*v.d, u.b*v.c-u.c*v.b⟩

def G (t s : Form) :=
  (t.x+t.X)*(s.x+s.X) + (t.y+t.Y)*(s.y+s.Y) +
  (t.z-t.Z/2)*(s.z-s.Z/2) + (t.X*s.X+t.Y*s.Y+t.Z*s.Z/4)/8

theorem definite (t : Form) (h : G t t ≤ 0) : t = ⟨0,0,0,0,0,0⟩ := by
  rcases t with ⟨x,y,z,X,Y,Z⟩
  simp only [G] at h
  have ha := sq_nonneg (x+X)
  have hb := sq_nonneg (y+Y)
  have hc := sq_nonneg (z-Z/2)
  have hd := sq_nonneg X
  have he := sq_nonneg Y
  have hf := sq_nonneg Z
  have hx : X=0 := by nlinarith
  have hy : Y=0 := by nlinarith
  have hz : Z=0 := by nlinarith
  subst X Y Z
  have h1 : x=0 := by nlinarith
  have h2 : y=0 := by nlinarith
  have h3 : z=0 := by nlinarith
  rw [h1,h2,h3]

def u (b c : ℝ) : V := ⟨1,0,-4*c/3,-2*b/3⟩
def v (b c : ℝ) : V := ⟨0,3,3*b,3*c⟩
def t (b c : ℝ) := wedge (u b c) (v b c)

theorem coords (b c : ℝ) (hb : b^2=1) (hc : c^2=1) :
    t b c = ⟨3,3*b,3*c,-2,-2*b,4*c⟩ := by
  simp [t,wedge,u,v]
  nlinarith

theorem energy (b c : ℝ) (hb : b^2=1) (hc : c^2=1) : G (t b c) (t b c) = 9/2 := by
  rw [coords b c hb hc]
  simp only [G]
  nlinarith

def first (L : Rows) (b c : ℝ) :=
  (G (t b c) (wedge (act L (u b c)) (v b c)) +
   G (t b c) (wedge (u b c) (act L (v b c)))) / G (t b c) (t b c)

theorem rank_one_mean (L : Rows) :
    (first L 1 1 + first L 1 (-1) + first L (-1) 1 + first L (-1) (-1))/4 =
      2*L.a.a := by
  simp only [first, t, u, v, G, wedge, act, dot]
  ring



#print axioms definite
#print axioms coords
#print axioms energy
#print axioms rank_one_mean
end AtomicExample
