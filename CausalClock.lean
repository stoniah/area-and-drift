import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace CausalClock
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

/-- Numerator of the Möbius image in real coordinates. -/
theorem lens (a g x y : ℝ) (h : a^2+g^2=1) :
    -g*(2*a*(g-y))-a*(a^2-x^2-(g-y)^2) = -a*(1-x^2-y^2) := by
  have hh := congrArg (fun z => a*z) h
  linarith

theorem corner (a g x y e : ℝ) (_ha : 0 < a) (hg : 0 ≤ g)
    (hy : y ≤ g) (ht : a^2+g^2=1) (hd : a*x+g*y ≤ 1)
    (he : 1-(a*x+g*y) ≤ e) :
    -(g*(g-y)) ≤ a*(a-x) ∧ a*(a-x) ≤ e := by
  constructor <;> nlinarith [mul_nonneg hg (sub_nonneg.mpr hy)]

/-- Half-plane Schwarz-Pick, after the pseudohyperbolic inequality. -/
theorem schwarz (x y u v t : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1)
    (hy : 0 ≤ y) (hv : 0 ≤ v)
    (h : (x-u)^2+(y-v)^2 ≤ t^2*((x-u)^2+(y+v)^2)) :
    (1-t)*((x-u)^2+(y-v)^2) ≤ 4*y*v := by
  have h0 := mul_le_mul_of_nonneg_right (show t^2 ≤ t by nlinarith)
    (show 0 ≤ (x-u)^2+(y+v)^2 by positivity)
  nlinarith [mul_nonneg (show 0 ≤ 1-t by linarith) (mul_nonneg hy hv)]

theorem distort (x y u v A B t : ℝ) (hA : A^2=x^2+y^2) (hB : B^2=u^2+v^2)
    (ha : 0 ≤ A) (hb : 0 ≤ B) (ht : 0 ≤ t) (_ht' : t < 1)
    (h : (x-u)^2+(y-v)^2 ≤ t^2*((x-u)^2+(y+v)^2)) :
    (1-t)*A ≤ (1+t)*B := by
  have h1 : (A-B)^2 ≤ (x-u)^2+(y-v)^2 := by
    have hc : x*u+y*v ≤ A*B := by
      have hh : (x*u+y*v)^2 ≤ (A*B)^2 := by
        rw [mul_pow, hA,hB]
        nlinarith [sq_nonneg (x*v-y*u)]
      nlinarith [mul_nonneg ha hb]
    nlinarith
  have h2 : (x-u)^2+(y+v)^2 ≤ (A+B)^2 := by
    have hc : y*v-x*u ≤ A*B := by
      have hh : (y*v-x*u)^2 ≤ (A*B)^2 := by
        rw [mul_pow,hA,hB]
        nlinarith [sq_nonneg (x*v+y*u)]
      nlinarith [mul_nonneg ha hb]
    nlinarith
  have hf : (A-B)^2 ≤ (t*(A+B))^2 := by
    rw [mul_pow]
    exact h1.trans (h.trans (mul_le_mul_of_nonneg_left h2 (sq_nonneg _)))
  nlinarith [mul_nonneg ht (add_nonneg ha hb)]

theorem dominance (s g u v c : ℝ) (hs : 0 ≤ s)
    (hg : g ≤ -0.13) (hu : |u| ≤ 4) (hv : |v| ≤ 10)
    (hc : |c| ≤ 0.00006*s) (b : ℝ) (hb : |b| ≤ 0.0315*s) :
    s*g + b*u + c*v ≤ 0 := by
  have h1 : b*u ≤ 0.0315*s*4 := by
    apply (le_abs_self _).trans
    rw [abs_mul]
    exact mul_le_mul hb hu (abs_nonneg _) (by positivity)
  have h2 : c*v ≤ 0.00006*s*10 := by
    apply (le_abs_self _).trans
    rw [abs_mul]
    exact mul_le_mul hc hv (abs_nonneg _) (by positivity)
  linarith [mul_le_mul_of_nonneg_left hg hs]

theorem endpoint_transfer (u v w c d : ℝ) (hu : 0 < u)
    (hv : c*u ≤ v) (hw : v-w ≤ d*u) (hd : 2*d ≤ c) :
    c*u/2 ≤ w := by nlinarith

theorem clock_average (x y z : ℝ) (hx : 0 ≤ x) (hy : y ≤ 1)
    (_hz : 0 ≤ z) (_hc : 0 ≤ y) (hd : x ≤ z) :
    1-(1-x)*y ≤ 1-y+z := by nlinarith

/-- Nilpotent layer phase compression, for arbitrary finite label sets.
    The second factor stands for the inverse phase on the left. -/
theorem layers (s : Finset ι) (levels : ι → ℕ) (u v : ℂ) (hu : v*u=1)
    (a : ι → ι → ℂ) (ha : ∀ i ∈ s, ∀ j ∈ s, levels j ≤ levels i → a i j=0) :
    (∑ i ∈ s, ∑ j ∈ s, v^(levels i) * u^(levels j) * a i j) =
    ∑ i ∈ s, ∑ j ∈ s, u^(levels j-levels i) * a i j := by
  refine sum_congr rfl ?_
  intro i hi
  refine sum_congr rfl ?_
  intro j hj
  rcases le_total (levels j) (levels i) with h|h
  · rw [ha i hi j hj h, mul_zero, mul_zero]
  · have huv : v^(levels i)*u^(levels i)=1 := by rw [← mul_pow, hu, one_pow]
    have he : u^(levels j)=u^(levels i) * u^(levels j-levels i) := by
      rw [← pow_add, Nat.add_sub_of_le h]
    rw [he, ← mul_assoc, huv, one_mul]

#print axioms lens
#print axioms corner
#print axioms schwarz
#print axioms distort
#print axioms dominance
#print axioms endpoint_transfer
#print axioms clock_average
#print axioms layers
end CausalClock
