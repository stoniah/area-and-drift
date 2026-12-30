import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace PowerWindow
open Finset
variable {ι : Type*} [Fintype ι]
set_option maxHeartbeats 3200000

theorem completion (g h a b : ι → ℝ) (c : ℝ)
    (hu : ∑ i, (g i*a i + h i*b i) = 1) (hs : ∑ i, a i*b i = 0) :
    (∑ i, (g i-c*b i)*(h i-c*a i)) = (∑ i, g i*h i) - c := by
  calc
    _ = ∑ i, (g i*h i - c*(g i*a i+h i*b i) + c^2*(a i*b i)) := by
      exact sum_congr rfl fun i _ => by ring
    _ = _ := by
      rw [sum_add_distrib,sum_sub_distrib,← mul_sum,← mul_sum,hu,hs]
      ring

theorem block (u v c a b : ℝ) (hu : 0 < u) (hc : c^2 < u*v) :
    0 ≤ u*a^2 + v*b^2 - 2*c*a*b ∧
    (u*a^2 + v*b^2 - 2*c*a*b = 0 → a = 0 ∧ b = 0) := by
  have E : u*(u*a^2 + v*b^2 - 2*c*a*b) = (u*a-c*b)^2+(u*v-c^2)*b^2 := by ring
  constructor
  · apply nonneg_of_mul_nonneg_right _ hu
    rw [E]
    exact add_nonneg (sq_nonneg _) (mul_nonneg (by linarith) (sq_nonneg _))
  intro e
  have hb : b = 0 := by
    by_contra hb
    have := mul_pos (sub_pos.mpr hc) (sq_pos_of_ne_zero hb)
    rw [e] at E
    linarith [sq_nonneg (u*a-c*b)]
  subst b
  simp at e
  exact ⟨e.resolve_left hu.ne',rfl⟩

def form (u v : ι → ℝ) (c : ℝ) (a b : ι → ℝ) : ℝ :=
  ∑ i, (u i*(a i)^2+v i*(b i)^2-2*c*a i*b i)

def pair (u v : ι → ℝ) (c : ℝ) (a b x y : ι → ℝ) : ℝ :=
  ∑ i, ((u i*a i-c*b i)*x i + (v i*b i-c*a i)*y i)

theorem strict_support (u v : ι → ℝ) (c : ℝ) (a b x y : ι → ℝ)
    (hu : ∀ i, 0 < u i) (hc : ∀ i, c^2 < u i*v i)
    (ht : form u v c a b = 1) (hs : form u v c x y ≤ 1)
    (hne : ∀ t : ℝ, ∃ i, x i ≠ t*a i ∨ y i ≠ t*b i) :
    |pair u v c a b x y| < 1 := by
  let t := pair u v c a b x y
  let e (i : ι) := u i*(x i-t*a i)^2+v i*(y i-t*b i)^2-2*c*(x i-t*a i)*(y i-t*b i)
  have he (i : ι) := block _ _ _ (x i-t*a i) (y i-t*b i) (hu i) (hc i)
  obtain ⟨j,hj⟩ := hne t
  have hp : 0 < e j := by
    refine lt_of_le_of_ne (he j).1 ?_
    intro h
    obtain ⟨w,z⟩ := (he j).2 h.symm
    exact hj.elim (fun h => h (sub_eq_zero.mp w)) (fun h => h (sub_eq_zero.mp z))
  have pos : 0 < ∑ i, e i := hp.trans_le (single_le_sum (f:=e) (fun i _ => (he i).1) (mem_univ j))
  have eq : ∑ i, e i = form u v c x y + t^2*form u v c a b - 2*t*pair u v c a b x y := by
    unfold form pair
    simp only [mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
    refine sum_congr rfl fun i _ => ?_
    unfold e
    ring
  change _ = _ + _ - 2*t*t at eq
  rw [ht] at eq
  change |t| < 1
  rw [abs_lt]
  constructor <;> nlinarith [sq_nonneg (t+1),sq_nonneg (t-1)]

theorem derivative_positive (a b X Y : ℝ) (ha : 0 < a) (hb : b < 1) (hY : 1 ≤ Y)
    (hX : Y < X) : 0 < a*(X^2-Y^2)-2*a*b*(X-Y) := by
  have e := mul_pos (mul_pos ha (sub_pos.mpr hX)) (show 0 < X+Y-2*b by linarith)
  linarith

theorem lower_transition (p h : ℝ) (hh : 0 < h) :
    2*(p-1)*(1+h) < h^2-1 ↔ 2*p-1 < h := by
  rw [show h^2-1=(h-1)*(1+h) by ring, mul_lt_mul_iff_left₀ (show 0 < 1+h by linarith)]
  constructor <;> intro H <;> linarith

def factor6 (a b c d e f A B C D E F : ℚ) : ℚ :=
  let Z := a^6+b^6+c^6+d^6+e^6+f^6
  let L := ((a*b)^5+(c*d)^5+(e*f)^5)/Z
  (a^5*A+b^5*B+c^5*C+d^5*D+e^5*E+f^5*F-
    L*(b*A+a*B+d*C+c*D+f*E+e*F))/Z

theorem two_letters :
    (5*5+12*12+13*(-13):ℚ)=0 ∧
    ((11/2)*(50/11)+12*12+13*(-13):ℚ)=0 ∧
    1+1/25000 <
    factor6 5 5 12 12 13 (-13) (11/2) (50/11) 12 12 13 (-13) *
    factor6 (11/2) (50/11) 12 12 13 (-13) 5 5 12 12 13 (-13) := by
  norm_num [factor6]

#print axioms completion
#print axioms block
#print axioms strict_support
#print axioms derivative_positive
#print axioms lower_transition
#print axioms two_letters
end PowerWindow
