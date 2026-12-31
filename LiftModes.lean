import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace LiftModes
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

theorem local_square (p m y : ℝ) (hp : 0 ≤ p) (hm : 0 ≤ m)
    (hy : 0 ≤ y) (t : ∀ r : ℝ, 0 ≤ r → r ≤ 1 → r*y ≤ p + m*r^2/2) :
    y^2 ≤ 4*p*(p+m) := by
  by_cases h : y ≤ m
  · rcases eq_or_lt_of_le hm with e|e
    · have h0 : y = 0 := by linarith
      rw [h0]
      nlinarith
    have r := t (y/m) (div_nonneg hy hm) ((div_le_iff₀ e).mpr (by linarith))
    rw [div_mul_eq_mul_div, div_pow, ← mul_div_assoc, sq m,
        mul_div_mul_left _ _ e.ne'] at r
    have u := mul_le_mul_of_nonneg_right r hm
    rw [div_mul_cancel₀ _ e.ne', add_mul, div_mul_eq_mul_div, div_mul_cancel₀ _ e.ne'] at u
    nlinarith
  · have g := t 1 zero_le_one le_rfl
    have f : y ≤ 2*p := by linarith
    nlinarith [mul_nonneg hp hm]

theorem lift_loss (p a b d : ℝ)
    (hab : p ≥ a^2+b^2) (hd : |d| ≤ 2 * |a| * |b| + b^2) :
    |d| ≤ 2*p := by
  nlinarith [sq_nonneg (|a| - |b|), sq_abs a, sq_abs b]

theorem probability (t f h r e : ℝ)
    (hf : 0 ≤ f) (he : |e*h| ≤ min t (r-t)*f) :
    0 ≤ t*f-e*h ∧ t*f-e*h ≤ r*f := by
  have a := (abs_le.mp he).1
  have b := (abs_le.mp he).2
  constructor
  · linarith [mul_le_mul_of_nonneg_right (min_le_left t (r-t)) hf]
  · linarith [mul_le_mul_of_nonneg_right (min_le_right t (r-t)) hf]

theorem resolvent (x y z a b : ℝ)
    (h : (x-y)*a=1) (k : (x-z)*b=1) :
    (z-y)*a*b = b-a := by
  linarith only [congrArg (fun w : ℝ => w*b) h,congrArg (fun w : ℝ => w*a) k]

theorem orthogonal (s : Finset ι) (m x a b : ι → ℝ) (y z : ℝ)
    (hyz : y ≠ z)
    (h : ∀ i ∈ s, (x i-y)*a i=1) (k : ∀ i ∈ s, (x i-z)*b i=1)
    (ha : ∑ i ∈ s, m i*a i=0) (hb : ∑ i ∈ s, m i*b i=0) :
    ∑ i ∈ s, m i*a i*b i=0 := by
  have H : (z-y)*(∑ i ∈ s, m i*a i*b i) =
      (∑ i ∈ s, m i*b i)-(∑ i ∈ s, m i*a i) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i hi
    have u := resolvent (x i) y z (a i) (b i) (h i hi) (k i hi)
    have v := congrArg (fun t : ℝ => m i*t) u
    change m i*((z-y)*a i*b i)=m i*(b i-a i) at v
    linarith only [v]
  rw [ha,hb,sub_self] at H
  exact (mul_eq_zero.mp H).resolve_left (sub_ne_zero.mpr (Ne.symm hyz))

theorem spectral_entry (a x y u : ℝ)
    (h : (x-y)*a=1) (k : x*u=1) : y*(u*a)+u=a := by
  linarith only [congrArg (fun w : ℝ => w*u) h,congrArg (fun w : ℝ => w*a) k]

theorem rank_one (s : Finset ι) (m x a u : ι → ℝ) (y : ℝ)
    (h : ∀ i ∈ s, (x i-y)*a i=1)
    (k : ∀ i ∈ s, x i*u i=1)
    (ha : ∑ i ∈ s, m i*a i=0) :
    y*(∑ i ∈ s, m i*u i*a i)= -(∑ i ∈ s, m i*u i) := by
  have E : y*(∑ i ∈ s, m i*u i*a i)+(∑ i ∈ s, m i*u i) = ∑ i ∈ s, m i*a i := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i hi
    have H := spectral_entry (a i) (x i) y (u i) (h i hi) (k i hi)
    linarith only [congrArg (fun w : ℝ => m i*w) H]
  linarith

#print axioms local_square
#print axioms lift_loss
#print axioms probability
#print axioms resolvent
#print axioms orthogonal
#print axioms spectral_entry
#print axioms rank_one
end LiftModes
