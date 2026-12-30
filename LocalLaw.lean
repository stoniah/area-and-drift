import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

noncomputable section
namespace LocalLaw
open Finset
open scoped ComplexConjugate
set_option maxHeartbeats 3200000
variable {ι : Type*} [Fintype ι]

theorem square (x y : ℂ) :
    ‖y-x‖^2 = ‖y‖^2 + ‖x‖^2 - 2*(conj x*y).re := by
  simp only [Complex.sq_norm, Complex.normSq_apply, Complex.sub_re, Complex.sub_im,
    Complex.mul_re, Complex.conj_re, Complex.conj_im]
  ring

theorem residual (x y : ι → ℂ) (z : ℂ) (hz : ‖z‖ = 1)
    (hx : ∑ i, ‖x i‖^2 = 1) (hy : ∑ i, ‖y i‖^2 ≤ 1) :
    (∑ i, ‖y i-z*x i‖^2) ≤ 2*(1-(conj z * ∑ i, conj (x i)*y i).re) := by
  simp only [square, norm_mul, hz, one_mul, sum_sub_distrib, sum_add_distrib, hx,
    map_mul, mul_assoc, ← mul_sum, ← Complex.re_sum]
  linarith

theorem row (r : ι → ℂ) (x y : ι → ℂ) (z : ℂ)
    (hrow : ∀ i, x i ≠ 0 → y i-z*x i = x i*r i)
    (hz : ‖z‖ = 1) (hx : ∑ i, ‖x i‖^2 = 1) (hy : ∑ i, ‖y i‖^2 ≤ 1) :
    (∑ i, ‖x i‖^2*‖r i‖^2) ≤ 2*(1-(conj z * ∑ i, conj (x i)*y i).re) := by
  refine le_trans ?_ (residual x y z hz hx hy)
  refine sum_le_sum ?_
  intro i _
  by_cases h : x i = 0
  · simp [h]
  · rw [hrow i h, norm_mul, mul_pow]

/-- For nonzero input coordinates, the Fourier row error is the
contraction residual divided by the input coordinate. -/
theorem step (w : ι → ℂ) (v : ι → ℂ) {u z : ℂ} (hu : u ≠ 0) :
    (u - ∑ j, w j*v j) - z*u =
      u*((1-z) - ∑ j, w j*(v j/u)) := by
  rw [mul_sub, mul_sum]
  have h : (∑ j, u * (w j * (v j / u))) = ∑ j, w j*v j := by
    refine sum_congr rfl ?_
    intro j _
    field_simp
  rw [h]
  ring

/-- Summation over any finite set of active frequencies. -/
theorem weighted {κ : Type*} [Fintype κ]
    (x y r : κ → ι → ℂ) (z : κ → ℂ) (a : κ → ℝ)
    (ha : ∀ k, 0 ≤ a k)
    (hrow : ∀ k i, x k i ≠ 0 → y k i-z k*x k i = x k i*r k i)
    (hz : ∀ k, ‖z k‖ = 1) (hx : ∀ k, ∑ i, ‖x k i‖^2 = 1)
    (hy : ∀ k, ∑ i, ‖y k i‖^2 ≤ 1) :
    (∑ i, ∑ k, a k * (‖x k i‖^2*‖r k i‖^2)) ≤
    2 * ∑ k, a k * (1-(conj (z k) * ∑ i, conj (x k i)*y k i).re) := by
  rw [sum_comm, mul_sum]
  refine sum_le_sum ?_
  intro k _
  rw [← mul_sum, mul_left_comm (2:ℝ) (a k)]
  exact mul_le_mul_of_nonneg_left
    (row (r k) (x k) (y k) (z k) (hrow k) (hz k) (hx k) (hy k)) (ha k)

theorem leak {l e : ℝ} (hl : 0 ≤ l) (h : l ≤ 2+e) :
    l^2 ≤ 4*l + e^2 := by
  nlinarith [mul_le_mul_of_nonneg_right h hl, sq_nonneg (e-l)]

/-- A zero-amplitude row can still have nonzero output. Nonnegativity
bounds its value by the sum of incoming and outgoing mass. -/
theorem zero_row {u v a b h : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hu : |u| ≤ a) (hv : |v| ≤ b) (he : a+b = -2*h) :
    u^2+v^2 ≤ 4*h^2 := by
  have hh : u^2 ≤ a^2 := by nlinarith [sq_abs u, abs_nonneg u]
  have hi : v^2 ≤ b^2 := by nlinarith [sq_abs v, abs_nonneg v]
  nlinarith [congrArg (fun x : ℝ => x^2) he, mul_nonneg ha hb]

/-- A one-step discrepancy passes to the invariant law when a fixed
power contracts. The metric sequence represents the iterates. -/
theorem invariant_bound (d : ℕ → ℝ) (r : ℕ) {α ε : ℝ}
    (hd : ∀ i, d i ≤ d (i+1) + ε)
    (hc : d r ≤ (1-α)*d 0) : α*d 0 ≤ r*ε := by
  have h : ∀ i : ℕ, d 0 ≤ d i+i*ε := by
    intro i
    induction i with
    | zero => simp
    | succ i ih =>
      rw [Nat.cast_succ]
      linarith [hd i]
  linarith [h r]

#print axioms square
#print axioms residual
#print axioms row
#print axioms step
#print axioms weighted
#print axioms leak
#print axioms zero_row
#print axioms invariant_bound
end LocalLaw
