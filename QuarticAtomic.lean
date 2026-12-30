import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace QuarticAtomic
open Finset
variable {ι : Type*} [Fintype ι]
set_option maxHeartbeats 4200000

theorem shadow_pair (a b c d : ℝ) :
    (a*c+b*d)^4-(a*d-b*c)^4 =
    (a^4-b^4)*(c^4-d^4)+(2*a*b*(a^2+b^2))*(2*c*d*(c^2+d^2)) := by ring

theorem shadows (a b : ι → ℝ) :
    (∑ i, ∑ j, ((a i*a j+b i*b j)^4-(a i*b j-b i*a j)^4)) =
    (∑ i, (a i^4-b i^4))^2 + (∑ i, 2*a i*b i*(a i^2+b i^2))^2 := by
  simp only [shadow_pair, sq, sum_mul, mul_sum, ← sum_add_distrib]
  refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
  ring

def gram (a b : ι → ℝ) (i j : ι) := a i*a j+b i*b j

def Q (g : ι → ι → ℝ) (x y : ι → ℝ) :=
  ∑ i, ∑ j, g i j ^ 3 * x i * y j

theorem cube_psd (a b x : ι → ℝ) : 0 ≤ Q (gram a b) x x := by
  have E : Q (gram a b) x x =
      (∑ i, a i^3*x i)^2 + 3*(∑ i, a i^2*b i*x i)^2 +
      3*(∑ i, a i*b i^2*x i)^2 + (∑ i, b i^3*x i)^2 := by
    unfold Q gram
    simp only [sq, sum_mul, mul_sum, ← sum_add_distrib]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    ring
  rw [E]
  positivity

theorem symmQ (a b x y : ι → ℝ) : Q (gram a b) x y = Q (gram a b) y x := by
  unfold Q gram
  rw [sum_comm]
  refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
  ring

theorem col_bound (a b y : ι → ℝ) (g : ι → ι → ℝ) (hg : g=gram a b)
    (h1 : Q g a a=1/2) (h2 : Q g b b=1/2) (h3 : Q g a b=0) :
    2*((Q g a y)^2+(Q g b y)^2) ≤ Q g y y := by
  let c := 2*Q g a y
  let d := 2*Q g b y
  let z := fun i => y i-c*a i-d*b i
  have e : Q g z z = Q g y y - c*Q g a y - c*Q g y a - d*Q g b y - d*Q g y b +
      c^2*Q g a a + d^2*Q g b b + c*d*Q g a b + c*d*Q g b a := by
    unfold Q
    simp only [mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
    refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
    unfold z
    ring
  have hs (x u : ι → ℝ) : Q g x u = Q g u x := hg.symm ▸ symmQ a b x u
  rw [hs y a, hs y b, hs b a, h1, h2, h3] at e
  have h : 0 ≤ Q g z z := by rw [hg]; apply cube_psd
  unfold c d at e
  linarith

theorem entry_gap (x y : ℝ) :
    3/4*(x*|x|-y*|y|)^2 ≤ (x^3-y^3)*(x-y) := by
  rcases le_total 0 x with hx|hx <;> rcases le_total 0 y with hy|hy
  · rw [abs_of_nonneg hx, abs_of_nonneg hy]
    linarith only [sq_nonneg ((x-y)^2)]
  · rw [abs_of_nonneg hx, abs_of_nonpos hy]
    linarith only [sq_nonneg (x^2-y^2),sq_nonneg (x*y),mul_nonneg (neg_nonneg.mpr (mul_nonpos_of_nonneg_of_nonpos hx hy))
      (sq_nonneg (x+y))]
  · rw [abs_of_nonpos hx, abs_of_nonneg hy]
    linarith only [sq_nonneg (x^2-y^2),sq_nonneg (x*y),mul_nonneg (neg_nonneg.mpr (mul_nonpos_of_nonpos_of_nonneg hx hy))
      (sq_nonneg (x+y))]
  · rw [abs_of_nonpos hx, abs_of_nonpos hy]
    linarith only [sq_nonneg ((x-y)^2)]

/-- Diagonal part of the trace-gap decomposition, expressed in four columns. -/
theorem gram_gap (a b c d : ι → ℝ) (g h : ι → ι → ℝ) (hg : g=gram a b)
    (hh : h=gram c d) :
    (∑ i, ∑ j, 3/4*(g i j*|g i j|-h i j*|h i j|)^2) ≤
      Q g a a + Q g b b + Q h c c + Q h d d -
      (Q g c c + Q g d d + Q h a a + Q h b b) := by
  unfold Q
  simp only [← sum_add_distrib, ← sum_sub_distrib]
  refine sum_le_sum fun i _ => sum_le_sum fun j _ => (entry_gap _ _).trans ?_
  rw [hg,hh]
  unfold gram
  exact le_of_eq (by ring)

/-- Quantitative scalar atomic inequality in Lewis coordinates.
The four products on the right, with their factor four, are tr(U V). -/
theorem atomic (a b c d : ι → ℝ) (g h : ι → ι → ℝ) (hg : g=gram a b)
    (hh : h=gram c d)
    (ha : Q g a a=1/2) (hb : Q g b b=1/2) (hab : Q g a b=0)
    (hc : Q h c c=1/2) (hd : Q h d d=1/2) (hcd : Q h c d=0) :
    (∑ i, ∑ j, 3/4*(g i j*|g i j|-h i j*|h i j|)^2) ≤
      2 - 4*(Q g a c * Q h c a + Q g a d * Q h d a +
        Q g b c * Q h c b + Q g b d * Q h d b) := by
  linarith only [gram_gap a b c d g h hg hh,ha,hb,hc,hd,
    col_bound a b c g hg ha hb hab, col_bound a b d g hg ha hb hab,
    col_bound c d a h hh hc hd hcd, col_bound c d b h hh hc hd hcd,
    sq_nonneg (Q g a c - Q h c a), sq_nonneg (Q g b c - Q h c b),
    sq_nonneg (Q g a d - Q h d a), sq_nonneg (Q g b d - Q h d b)]



#print axioms shadows
#print axioms cube_psd
#print axioms symmQ
#print axioms col_bound
#print axioms entry_gap
#print axioms gram_gap
#print axioms atomic
end QuarticAtomic
