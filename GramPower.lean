import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace GramPower
open Finset
set_option maxHeartbeats 2300000
variable {ι : Type*}

theorem power_tangent (a x : ℝ) (ha : 1 ≤ a) (hx : 0 ≤ x) :
    1+a*(x-1) ≤ x^a := by
  rcases eq_or_lt_of_le hx with h|h
  · rw [← h,Real.zero_rpow (by linarith : a ≠ 0)]
    linarith
  have E := Real.log_le_sub_one_of_pos (inv_pos.mpr h)
  rw [Real.log_inv] at E
  have u := mul_le_mul_of_nonneg_left E hx
  rw [mul_sub,mul_inv_cancel₀ h.ne'] at u
  have v := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (Real.log x * (a-1))) hx
  rw [← Real.rpow_def_of_pos h] at v
  have t : x * x^(a-1) = x^a := by
    conv_lhs => lhs; rw [← Real.rpow_one x]
    rw [← Real.rpow_add h]
    ring_nf
  rw [t] at v
  nlinarith only [v,mul_le_mul_of_nonneg_left u (show 0 ≤ a-1 by linarith)]

theorem pair_bound (b γ u v r : ℝ) (j : ℕ)
    (hb : 1 ≤ b) (hg : 1 ≤ γ) (he : γ*b = j)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hr : 0 ≤ r) :
    b*((1-γ)*(u^2+v^2)/2 + γ*u*v*r) ≤
      b-1+(u*v)^b*r^j := by
  have uv := mul_nonneg hu hv
  have q : (1-γ)*(u^2+v^2)/2 + γ*u*v*r ≤ u*v*(1+γ*(r-1)) := by
    nlinarith only [mul_nonneg (show 0 ≤ γ-1 by linarith) (sq_nonneg (u-v))]
  have e := q.trans (mul_le_mul_of_nonneg_left (power_tangent γ r hg hr) uv)
  have a := power_tangent b (u*v*r^γ) hb (mul_nonneg uv (Real.rpow_nonneg hr γ))
  rw [Real.mul_rpow uv (Real.rpow_nonneg hr γ), ← Real.rpow_mul hr, he,
      Real.rpow_natCast] at a
  linarith only [a,mul_le_mul_of_nonneg_left e (show 0 ≤ b by linarith)]

theorem opposed (γ u v r : ℝ)
    (hg : 1 ≤ γ) (hu : 0 ≤ u) (hv : 0 ≤ v) (hr : r ≤ 0) :
    (1-γ)*(u^2+v^2)/2 + γ*u*v*r ≤ 0 := by
  have ha := mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr hg) (add_nonneg (sq_nonneg u) (sq_nonneg v))
  have hb := mul_nonpos_of_nonneg_of_nonpos (mul_nonneg (mul_nonneg (show 0 ≤ γ by linarith) hu) hv) hr
  linarith

theorem pair_gap (b x y m n : ℝ) (hb : b ≤ 2)
    (h : b*m ≤ (b-1)*x^2 + x*y)
    (k : b*n ≤ (b-1)*y^2 + x*y) (bp : 0 < b) :
    (x-y)^2/2 ≤ x^2+y^2-m-n := by
  apply le_of_mul_le_mul_left _ bp
  nlinarith only [h,k,mul_nonneg (sub_nonneg.mpr hb) (sq_nonneg (x-y))]

theorem opposed_gap (x y m n : ℝ) (hm : m ≤ 0) (hn : n ≤ 0) :
    (x-y)^2/2 ≤ x^2+y^2-m-n := by
  nlinarith [sq_nonneg (x+y)]

theorem diag_nonneg (s : Finset ι) (w z t : ι → ℝ) (b : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ht : ∀ i ∈ s, 1-z i ≤ t i)
    (h : ∑ i ∈ s, w i*z i = (∑ i ∈ s, w i)/2) :
    0 ≤ ∑ i ∈ s, w i*(t i+(b-1)*z i-b/2) := by
  have e : (∑ i ∈ s, w i*(t i+(b-1)*z i-b/2)) =
      (∑ i ∈ s, w i*(t i-(1-z i))) + (b-2)*(∑ i ∈ s, w i*z i) +
        (1-b/2)*(∑ i ∈ s, w i) := by
    rw [Finset.mul_sum _ _ (b-2), Finset.mul_sum _ _ (1-b/2),
        ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [e,h]
  have F : 0 ≤ ∑ i ∈ s, w i*(t i-(1-z i)) :=
    Finset.sum_nonneg fun i hi => mul_nonneg (hw i hi) (sub_nonneg.mpr (ht i hi))
  linarith

theorem tensor_psd (s : Finset ι) (a b : ι → ℝ) (n : ℕ) (u : ι → ℝ) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, (a i*a j+b i*b j)^n*u i*u j := by
  induction n generalizing u with
  | zero =>
    simp only [pow_zero, one_mul, ← Finset.mul_sum, ← Finset.sum_mul]
    exact mul_self_nonneg _
  | succ n ih =>
    have H := add_nonneg (ih (fun i => a i*u i)) (ih (fun i => b i*u i))
    rw [← Finset.sum_add_distrib] at H
    apply H.trans_eq
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [pow_succ]
    ring

theorem column (Q : ℝ → ℝ → ℝ) (c d x : ℝ)
    (hn : ∀ u v, 0 ≤ Q u v)
    (he : ∀ u v, Q u v = x-2*u*c-2*v*d+(u^2+v^2)/2) :
    2*(c^2+d^2) ≤ x := by
  have h := hn (2*c) (2*d)
  rw [he] at h
  linarith

theorem atomic (a b c d e f g h u v gap : ℝ)
    (hx : a^2+b^2+c^2+d^2 ≤ 2*u) (hy : e^2+f^2+g^2+h^2 ≤ 2*v)
    (hg : gap ≤ 2-u-v) :
    gap ≤ 2-(a*e+b*g+c*f+d*h) := by
  linarith only [hx,hy,hg,sq_nonneg (a-e),sq_nonneg (b-g),sq_nonneg (c-f),
    sq_nonneg (d-h)]

theorem absorption (a b d e f g h : ℝ) :
    a+d+e+h-((a+e)^2+(b+f)^2+(b+g)^2+(d+h)^2)/4 ≤
    2-((1-a)*(1-e)+b*g+b*f+(1-d)*(1-h)) := by
  linarith only [sq_nonneg (a-e),sq_nonneg (b-f),sq_nonneg (b-g),sq_nonneg (d-h)]

#print axioms power_tangent
#print axioms pair_bound
#print axioms opposed
#print axioms pair_gap
#print axioms opposed_gap
#print axioms diag_nonneg
#print axioms tensor_psd
#print axioms column
#print axioms atomic
#print axioms absorption
end GramPower
