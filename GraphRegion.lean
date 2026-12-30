import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

noncomputable section
namespace GraphRegion
open Finset
set_option maxHeartbeats 3400000
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- Test the nonnegative PSD form with each coordinate of a vector
coloring. Zero entries impose no constraint on the coloring. -/
theorem coloring (g : ι → ι → ℝ) (v : ι → κ → ℝ) (t : ℝ)
    (hp : ∀ x : ι → ℝ, 0 ≤ ∑ i, ∑ j, (x i*x j)*g i j)
    (hg : ∀ i j, 0 ≤ g i j)
    (hd : ∀ i, ∑ k, v i k*v i k = t-1)
    (he : ∀ i j, i ≠ j → g i j ≠ 0 → ∑ k, v i k*v j k ≤ -1) :
    (∑ i, ∑ j, g i j) ≤ t * ∑ i, g i i := by
  classical
  have ha : 0 ≤ ∑ i, ∑ j, (∑ k, v i k*v j k)*g i j := by
    simp only [sum_mul]
    rw [show (∑ i, ∑ j, ∑ k, v i k*v j k*g i j) =
       ∑ k, ∑ i, ∑ j, v i k*v j k*g i j from by
         conv => lhs; arg 2; ext i; rw [sum_comm]
         rw [sum_comm]]
    exact sum_nonneg (fun k _ => hp (fun i => v i k))
  have hb (i j : ι) : (∑ k, v i k*v j k)*g i j ≤
      (if j=i then t*g i i else 0)-g i j := by
    by_cases h : j=i
    · subst j
      rw [hd,ite_eq_left rfl]
      exact le_of_eq (by ring)
    rw [ite_eq_right h]
    by_cases hz : g i j=0
    · simp [hz]
    linarith only [mul_le_mul_of_nonneg_right (he i j (Ne.symm h) hz) (hg i j)]
  have hc := ha.trans (sum_le_sum (s:=univ) (fun i _ =>
    sum_le_sum (s:=univ) (fun j _ => hb i j)))
  simp only [sum_sub_distrib, sum_ite_eq', mem_univ, ite_true, ← mul_sum] at hc
  linarith

theorem mass {t m d : ℝ} (ht : 1 ≤ t) (hm : m ≤ d)
    (hc : 1-d+m ≤ t*(1-d)) : m ≤ 1 - 1/t := by
  have ht' : 0 < t := by linarith
  rw [le_sub_comm, div_le_iff₀ ht']
  nlinarith [mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr hm)]

theorem positive_mode {d m r : ℝ} {z : ℂ}
    (hd : |d| ≤ 1) (hr : 0 ≤ r) (hr' : r ≤ 1)
    (hz : ‖(d:ℂ)-m*z‖ ≤ 1) :
    ‖(d:ℂ)-m*r*z‖ ≤ 1 := by
  rw [show (d:ℂ)-m*r*z = (1-r:ℂ)*d+r*((d:ℂ)-m*z) by ring]
  refine le_trans (norm_add_le _ _) ?_
  rw [norm_mul, norm_mul, ← Complex.ofReal_one, ← Complex.ofReal_sub,
    Complex.norm_real, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs,
    Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg hr, abs_of_nonneg (sub_nonneg.mpr hr')]
  nlinarith

theorem negative_mode {d m r t : ℝ} {z : ℂ}
    (ht : 1 < t) (hd : 0 ≤ d) (hm : 0 ≤ m)
    (hc : m ≤ (t-1)*(1-d)) (hr : r ≤ 0) (hr' : -r ≤ 1/(t-1)) (hz : ‖z‖ ≤ 1) :
    ‖(d:ℂ)-m*r*z‖ ≤ 1 := by
  have ht' : 0 < t-1 := by linarith
  have ha := (div_le_iff₀ ht').mpr (show m ≤ (1-d)*(t-1) by linarith)
  have he : m*(-r) ≤ 1-d := by
    refine le_trans (mul_le_mul_of_nonneg_left hr' hm) ?_
    rwa [← mul_div_assoc, mul_one]
  refine le_trans (norm_sub_le _ _) ?_
  simp only [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hd,
    abs_of_nonneg hm, abs_of_nonpos hr]
  nlinarith [mul_le_mul_of_nonneg_left hz (mul_nonneg hm (neg_nonneg.mpr hr))]

/-- Variance about the weighted mean times the mass.
    There is no need to divide by a possibly vanishing total. -/
theorem envelope (w x : ι → ℝ) (M : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hm : ∑ i, w i ≤ M)
    (h2 : 2 * ∑ i, w i * (x i)^2 ≤ 1) :
    2 * (∑ i, w i * x i)^2 ≤ M := by
  let m := ∑ i, w i
  let y := ∑ i, w i * x i
  have hn : 0 ≤ m := sum_nonneg (fun i _ => hw i)
  rcases hn.eq_or_lt with h | h
  · have hh : ∀ i, w i = 0 := by
      intro i
      exact le_antisymm ((single_le_sum (f:=w) (fun j _ => hw j)
        (mem_univ i)).trans h.ge) (hw i)
    simp [hh] at *
    exact hm
  have hv : 0 ≤ ∑ i, w i * (m*x i-y)^2 :=
    sum_nonneg (fun i _ => mul_nonneg (hw i) (sq_nonneg _))
  have hi : (∑ i, w i * (m*x i-y)^2) =
      m^2 * (∑ i, w i * (x i)^2) - 2*m*y*y + y^2*m := by
    conv =>
      lhs; arg 2; ext i
      rw [show w i * (m*x i-y)^2 =
        m^2*(w i*(x i)^2) - (2*m*y)*(w i*x i) + y^2*w i by ring]
    rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, ← mul_sum]
  rw [hi] at hv
  refine le_trans ?_ hm
  change 2*y^2 ≤ m
  apply le_of_mul_le_mul_left _ h
  nlinarith only [hv, mul_le_mul_of_nonneg_left h2 (sq_nonneg m)]

/-- Averaging two opposite fluxes cancels the term of degree one. -/
theorem flux (z : ℂ) (hz : ‖z‖ = 1) :
    ‖(3*z^4+1) - 4*z^3‖ ≤ 6 * ‖z-1‖^2 := by
  rw [show (3*z^4+1)-4*z^3 = (z-1)^2*(3*z^2+2*z+1) by ring, norm_mul, norm_pow,
    mul_comm (6:ℝ)]
  apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
  have h := (norm_add_le (3*z^2+2*z) (1:ℂ)).trans
    (add_le_add_left (norm_add_le (3*z^2) (2*z)) _)
  simp [norm_pow, hz] at h
  exact h.trans (by norm_num)

/-- Two different sizes of extremal triangles. One split vertex is
    insufficient. For two split vertices the final scalar Schur
    complement has a positive polynomial certificate. -/
theorem triangle {c : ℝ} (hc : c ≤ 1) :
    let l := 3/2-c
    0 ≤ l - c^2/(2*l+c) - (1-c^2)*l/(2*(l^2-(1-c^2)/4)) := by
  dsimp only
  have ht : 0 ≤ 1-c := by linarith
  have hh : 0 < 5*c^2-12*c+8 := by nlinarith [sq_nonneg (c-1)]
  have hr : 0 < 3-c := by linarith
  rw [show 3/2-c-c^2/(2*(3/2-c)+c) - (1-c^2)*(3/2-c)/(2*((3/2-c)^2-(1-c^2)/4)) =
    (1-c)*(1+2*(1-c)+47*(1-c)^2+4*(1-c)^3)/(2*(3-c)*(5*c^2-12*c+8)) by
      rw [show 2*(3/2-c)+c = 3-c by ring,
          show 2*((3/2-c)^2-(1-c^2)/4) = (5*c^2-12*c+8)/2 by ring, div_div_eq_mul_div]
      generalize h1 : 3-c = A at hr ⊢
      generalize h2 : 5*c^2-12*c+8 = B at hh ⊢
      field_simp
      rw [← h1, ← h2]
      ring]
  positivity

theorem single_split {u : ℝ} (hl : 0 < u) (hu : u ≤ 1/8) :
    4*(1/2+u)^2 - 1 < 2*(1/2+u) - (3*(1-u)+(4*(1-u)^3-3*(1-u)))/4 := by
  have hv : 0 < u*(1-7*u) := mul_pos hl (by linarith)
  nlinarith [mul_nonneg (sq_nonneg u) (show 0 ≤ u from hl.le)]



#print axioms coloring
#print axioms mass
#print axioms positive_mode
#print axioms negative_mode
#print axioms envelope
#print axioms flux
#print axioms triangle
#print axioms single_split
end GraphRegion
