import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace SignTrace
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

def clip (x : ℝ) := min 1 (max 0 x)

theorem clip_bound (x : ℝ) : min 1 x ≤ clip x ∧ 0 ≤ clip x := by
  unfold clip
  exact ⟨min_le_min le_rfl (le_max_right _ _),
    le_min zero_le_one (le_max_left _ _)⟩

theorem clip_sum (x y z : ℝ) (h : x+y+z ≤ 1) :
    x+y+z ≤ clip x + clip y + clip z := by
  obtain ⟨hx,px⟩ := clip_bound x
  obtain ⟨hy,py⟩ := clip_bound y
  obtain ⟨hz,pz⟩ := clip_bound z
  rcases le_total 1 x with h₁|h₁
  · rw [min_eq_left h₁] at hx; linarith
  rw [min_eq_right h₁] at hx
  rcases le_total 1 y with h₂|h₂
  · rw [min_eq_left h₂] at hy; linarith
  rw [min_eq_right h₂] at hy
  rcases le_total 1 z with h₃|h₃
  · rw [min_eq_left h₃] at hz; linarith
  rw [min_eq_right h₃] at hz
  linarith

theorem ordinary_bound (p A B r : ℝ) (ha : 0 ≤ A) (hr : 0 ≤ r) (ht : r ≤ 1)
    (hp : r = 0 → p < A) (hn : 0 < r → p < -(A+B)*r) :
    p < A - (2*A+B)*r := by
  rcases eq_or_lt_of_le hr with h|h
  · obtain h' := hp h.symm
    rw [← h]; linarith
  linarith [hn h, mul_nonneg ha (sub_nonneg.mpr ht)]

theorem add_three (p q r A B x y z : ℝ)
    (ht : x+y+z=1)
    (h₁ : p < B-(2*A+B)*x) (h₂ : q < A-(2*A+B)*y)
    (h₃ : r < A-(2*A+B)*z) : p+q+r<0 := by
  linarith [congrArg (fun t : ℝ => (2*A+B)*t) ht]

theorem supporting_line (s τ y U V L : ℝ) (hτ : 0 < τ) (hy : 0 < y)
    (he : U=τ*V) (hp : L-2*s*(U+τ*V)+2*s^2*τ*y<0) :
    y*L < 2*U*V := by
  rw [he] at hp ⊢
  linarith [mul_neg_of_pos_of_neg hy hp,
    mul_nonneg hτ.le (sq_nonneg (V-s*y))]

def score (s τ l u v y : ℝ) := l-2*s*(u+τ*v)+2*s^2*τ*(clip y)

theorem from_pair_bounds (s τ A B x₁ x₂ x₃ y₁ y₂ y₃ u₁ u₂ u₃ v₁ v₂ v₃ l₁ l₂ l₃ : ℝ)
    (hx : x₁+x₂+x₃=1) (hy : 0<y₁+y₂+y₃) (hc : y₁+y₂+y₃≤1)
    (hτ : 0<τ) (he : u₁+u₂+u₃=τ*(v₁+v₂+v₃))
    (h₁ : score s τ l₁ u₁ v₁ y₁ < B-(2*A+B)*x₁)
    (h₂ : score s τ l₂ u₂ v₂ y₂ < A-(2*A+B)*x₂)
    (h₃ : score s τ l₃ u₃ v₃ y₃ < A-(2*A+B)*x₃) :
    (y₁+y₂+y₃)*(l₁+l₂+l₃) < 2*(u₁+u₂+u₃)*(v₁+v₂+v₃) := by
  apply supporting_line s τ _ _ _ _ hτ hy he
  have h := add_three _ _ _ _ _ _ _ _ hx h₁ h₂ h₃
  unfold score at h
  have hp := mul_le_mul_of_nonneg_left (clip_sum _ _ _ hc)
    (show 0 ≤ 2*s^2*τ by positivity)
  linarith

theorem central_range (U V : ℝ) (hu : V ≤ U) (hv : U ≤ 2*V) :
    8*(2*U+2*V)^2 ≤ 9*(16*U*V) := by
  linarith [mul_nonneg (sub_nonneg.mpr hv)
    (show 0 ≤ 2*U-V by linarith)]

theorem affine_in_parameter (s τ a b t l u v y : ℝ)
    (h : τ=(1-t)*a+t*b) :
    score s τ l u v y = (1-t)*score s a l u v y + t*score s b l u v y := by
  rw [h]; unfold score; ring

theorem upper_tail (τ l u v y : ℝ) (ht : 25≤τ) (h : clip y ≤ 6*v) :
    score (1/6) τ l u v y ≤ score (1/6) 25 l u v y := by
  unfold score
  linarith [mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr h)]

theorem small_power (a c d t : ℝ) :
    5*t*( -c+2*d*t) + 2*(a-c*t+d*t^2) = 2*a-7*c*t+12*d*t^2 := by
  ring

theorem cross_cost (u v τ x y z w : ℝ)
    (h : 2*(u+τ*v)=x*z^2+y*w^2) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    z*w*Real.sqrt (x*y) ≤ u+τ*v := by
  rw [Real.sqrt_mul hx]
  linarith [sq_nonneg (z*Real.sqrt x-w*Real.sqrt y),
    congrArg (fun t : ℝ => z^2*t) (Real.sq_sqrt hx),
    congrArg (fun t : ℝ => w^2*t) (Real.sq_sqrt hy)]

#print axioms clip_bound
#print axioms clip_sum
#print axioms ordinary_bound
#print axioms add_three
#print axioms supporting_line
#print axioms from_pair_bounds
#print axioms central_range
#print axioms affine_in_parameter
#print axioms upper_tail
#print axioms small_power
#print axioms cross_cost
end SignTrace
