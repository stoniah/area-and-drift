import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace Orthant
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

/-- Passing from the exact cost product to a square loss. -/
theorem square_split (x y : ℝ) :
    x*y + (x^2+y^2)/2 = 2*x*y + (x-y)^2/2 := by ring

/-- Enlargement of y to q is safe when y is below q. -/
theorem enlarge (y q d S : ℝ) (hy : 0 < y) (hq : y ≤ q)
    (hd : 0 ≤ d) (hs : 0 ≤ S) :
    d + S/q ≤ (q*d+S)/y := by
  have hp := lt_of_lt_of_le hy hq
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hq) (show 0 ≤ q*d+S by positivity)]

theorem clipped_slope (y q d a c L : ℝ) (hy : 0 < y) (hq : q ≤ y)
    (ha : 0 ≤ a) (hl : 1 + c*y ≤ L) :
    a + ((d-a)*q)/y + a*c*(y-q) ≤ (d*q + a*(y-q)*L)/y := by
  have h := mul_le_mul_of_nonneg_left hl
    (mul_nonneg ha (sub_nonneg.mpr hq))
  field_simp
  linarith

theorem absorb (z h K y T : ℝ) (hz : z ≤ K) (hh : h ≤ 1)
    (hk : 0 ≤ K) (hy : 0 < y) (ht : 0 ≤ T) :
    2*(z+h)*(T/(2*(1+K)*y)) ≤ T/y := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right (show z+h ≤ 1+K by linarith) ht]

theorem band_tangent (u y c root : ℝ) (hy : 0 < y) (hr : root^2 ≤ u*c)
    (hc : 0 < c) : 2*root ≤ u/y+c*y := by
  field_simp
  apply le_of_mul_le_mul_left _ hc
  nlinarith [sq_nonneg (root-c*y)]

theorem arithmetic_gain (q y c m a : ℝ) (hy : 0 < y)
    (ha : 0 ≤ a) (hc : 0 ≤ c) :
    a*c*q+a*(m-c)*(y-q) ≤ a*c*q^2/y + a*m*(y-q) := by
  have he := mul_nonneg (mul_nonneg ha hc) (sq_nonneg (y-q))
  field_simp
  linarith

theorem square_gain (y δ q : ℝ) (hy : 0 < y) (hδ : 0 ≤ δ)
    (hu : δ ≤ 0.071) (hq : q ≤ 0.141) :
    4/3*δ ≤ 0.97*δ/y + 2*0.97*0.14*max 0 (y-q) := by
  rcases le_total y 0.7 with h | h
  · have hh : 4/3*δ ≤ 0.97*δ/y := by
      rw [le_div_iff₀ hy]
      nlinarith
    linarith [le_max_left (0:ℝ) (y-q)]
  · have hn : 0 ≤ 0.97*δ/y := by positivity
    linarith [le_max_right (0:ℝ) (y-q)]

theorem inner_margin (a b R : ℝ) (hb : 1/6 ≤ b) (hb' : b ≤ 0.168)
    (ha : b ≤ a) (hu : a ≤ 0.4) (hr : 0 < R) (hr' : R ≤ 1) :
    a*(1+1.02*a)*R < 2*(a-b)+1.30*b*R := by
  have h : a*(1+1.02*a) ≤ 1.18*b + 2*(a-b) := by
    nlinarith [mul_nonneg (sub_nonneg.mpr ha)
      (show 0 ≤ 1-1.02*(a+b) by linarith)]
  nlinarith [mul_le_mul_of_nonneg_right h hr.le,
    mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hr'),
    mul_pos (show 0 < b by linarith) hr]

/-- The last comparison in the region of small relative changes.
    E is the excess from the y-dependent slope and the square. -/
theorem inner_comparison (a b k R h q δ E T z : ℝ)
    (hb : 1/6 ≤ b) (hb' : b ≤ 0.168) (hk : k = 1+2*b)
    (ha : b ≤ a) (hu : a ≤ 0.4) (hr : 0 < R) (hr' : R ≤ 1)
    (he : R = q+δ) (hq : 0 ≤ q) (hδ : 0 ≤ δ)
    (hh : 0.97 ≤ h) (hh' : h^2 ≥ 1-a*R) (hh'' : 1-h ≤ 0.51*a*R)
    (hz : 0 ≤ z)
    (hs : 4/3*a*δ ≤ E)
    (henv : T ≤ k - 2*k*b*q/4 + 2*z*(b+b*q/4)) :
    T < h^2+b^2*q+2*(h+z)*(a+b*q/4)+E := by
  have hm := inner_margin a b R hb hb' ha hu hr hr'
  have hc : 1.30*b ≤ b^2 + (h+k)*b/2 := by
    nlinarith [mul_nonneg (show 0 ≤ b by linarith) (show 0 ≤ h-0.97 by linarith)]
  have hd : 1.30*b*R ≤ (b^2+(h+k)*b/2)*q+E := by
    rw [he]
    nlinarith [mul_le_mul_of_nonneg_right hc hq, mul_le_mul_of_nonneg_right ha hδ]
  have hw := mul_le_mul_of_nonneg_left hh'' (show 0 ≤ a by linarith)
  nlinarith [mul_le_mul_of_nonneg_left ha hz]

#print axioms square_split
#print axioms enlarge
#print axioms clipped_slope
#print axioms absorb
#print axioms band_tangent
#print axioms arithmetic_gain
#print axioms square_gain
#print axioms inner_margin
#print axioms inner_comparison
end Orthant
