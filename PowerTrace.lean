import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

noncomputable section
namespace PowerTrace
open Finset
set_option maxHeartbeats 2400000

theorem six_terms (s : ℝ) :
    (1+4*s)*5/22 - s^2 - (1-s)^2 < 1/3 := by
  nlinarith [sq_nonneg (s-8/11)]

theorem reduction (A B D Q L : ℝ) (ab : 0 ≤ A+B)
    (len : L = 2-A-B) (pos : 0 < L)
    (gap : 1-A*B+D*Q ≤ 0) (coarse : -(D*Q) < 1/3) :
    L < 2/5 ∧ 9*L/10 < -(D*Q) := by
  have g : L*(1-L/4) ≤ -(D*Q) := by
    rw [len]
    nlinarith [sq_nonneg (A-B)]
  have l : L < 2/5 := by
    by_contra! h
    nlinarith [mul_nonneg (show 0 ≤ L-2/5 by linarith) (show 0 ≤ 2-L by linarith)]
  exact ⟨l, by nlinarith [mul_pos pos (sub_pos.mpr l)]⟩

theorem rational_margins :
    (5:ℝ)^3 < (13/8:ℝ)^10 ∧ (21/16:ℝ)^3 < (57/50:ℝ)^7 ∧
    (5/8:ℝ)*(57/50) < (9/5)*(7/5-1) := by norm_num

theorem lower_power (D Q L c p : ℝ) (h : 7/5 ≤ p) (hc : 0 < c)
    (d : 2*(p-1)*c*|D| ≤ L) (q : |Q| < (5/8)*(57/50)*c)
    (bad : 9*L/10 < -(D*Q)) (pos : 0 < L) : False := by
  have h1 := mul_nonneg (show 0 ≤ p-7/5 by linarith) (mul_nonneg hc.le (abs_nonneg D))
  have h2 := mul_le_mul_of_nonneg_left q.le (abs_nonneg D)
  have h3 := neg_le_abs (D*Q)
  rw [abs_mul] at h3
  linarith

theorem sign_change (r : ℝ) : 3/4 ≤ 1-r+r^2 := by
  nlinarith [sq_nonneg (r-1/2)]

theorem small_pair (a b c d s w : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hs : 0 < s) (hs' : s ≤ 3) (hc : s*a ≤ c) (hd : 3*b/4 ≤ d)
    (hw : 9*w^2 ≤ s^2*a*b) : 9*w^2 ≤ 4*c*d := by
  have e := mul_le_mul hc hd (by positivity) (show 0 ≤ c by nlinarith)
  linarith [mul_nonneg (sub_nonneg.mpr hs') (mul_nonneg hs.le (mul_nonneg ha hb))]

theorem upper_power (L f r x y : ℝ) (hl : 0 < L)
    (hf : f ≤ 1) (hr : r^2=f)
    (first : x ≤ (2/3)*f*L) (second : y ≤ (3/2)*r*(1-f)*L) :
    x+y < 9*L/10 := by
  have q : 2*r ≤ 1+f := by nlinarith [sq_nonneg (r-1)]
  have a : (2/3)*f+(3/2)*r*(1-f) < 9/10 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr q) (sub_nonneg.mpr hf), sq_nonneg (f-4/9)]
  linarith [mul_lt_mul_of_pos_right a hl]

theorem upper_from_blocks {ι : Type*} (I J : Finset ι) (V W R : ι → ℝ)
    (D Q Z L f r : ℝ) (hl : 0 < L) (hl' : L < 2/5)
    (hf : f ≤ 1) (hr : r^2=f) (hr' : 0 ≤ r)
    (hD : 0 < D) (hs : D = ∑ i ∈ I, V i + ∑ i ∈ J, V i)
    (hQ : Q = Z + ∑ i ∈ I, R i ^ 2 * V i + ∑ i ∈ J, R i ^ 2 * V i)
    (len1 : ∑ i ∈ I, W i = f*L) (len2 : ∑ i ∈ J, W i = (1-f)*L)
    (hI : ∀ i ∈ I, 0 ≤ V i ∧ 0 ≤ R i ∧ -Z ≤ 4/3*R i ∧ 2*R i*V i ≤ W i)
    (hJ : ∀ i ∈ J, V i ≤ 0 ∧ 0 ≤ R i ∧ R i ≤ 9/4 ∧ 2*R i*(-V i) ≤ W i)
    (size : J.Nonempty → D^2 ≤ 4*f*L) :
    -(D*Q) < 9*L/10 := by
  have x : -D*Z ≤ 2/3*f*L := by
    by_cases hz : 0 ≤ Z
    · have hfp : 0 ≤ f := by nlinarith
      exact le_trans (show -D*Z ≤ 0 by nlinarith) (by positivity)
    have sj : ∑ i ∈ J, V i ≤ 0 := sum_nonpos fun i hi => (hJ i hi).1
    have si : ∑ i ∈ I, -Z*V i ≤ ∑ i ∈ I, 2/3*W i := by
      apply sum_le_sum
      intro i hi
      obtain ⟨a, _, b, c⟩ := hI i hi
      linarith [mul_le_mul_of_nonneg_right b a]
    rw [← mul_sum, ← mul_sum, len1] at si
    linarith [mul_le_mul_of_nonneg_left (show D ≤ ∑ i ∈ I, V i by linarith)
      (by linarith : 0 ≤ -Z)]
  have y : -D*(∑ i ∈ J, R i ^ 2 * V i) ≤ (3/2)*r*(1-f)*L := by
    have hj : ∑ i ∈ J, -(R i^2*V i) ≤ ∑ i ∈ J, 9/8*W i := by
      apply sum_le_sum
      intro i hi
      obtain ⟨a,b,c,d⟩ := hJ i hi
      linarith [mul_le_mul_of_nonneg_right c (mul_nonneg b (neg_nonneg.mpr a))]
    rw [sum_neg_distrib, ← mul_sum, len2] at hj
    have pos := mul_nonneg (sub_nonneg.mpr hf) hl.le
    by_cases ne : J.Nonempty
    · have h : D ≤ 4/3*r := by
        have hf0 : 0 ≤ f := by nlinarith
        nlinarith [size ne, mul_le_mul_of_nonneg_left hl'.le hf0]
      linarith [mul_le_mul_of_nonneg_left hj hD.le, mul_le_mul_of_nonneg_right h pos]
    · rw [not_nonempty_iff_eq_empty.mp ne, sum_empty]
      linarith [mul_nonneg hr' pos]
  have k : 0 ≤ ∑ i ∈ I, R i ^ 2 * V i :=
    sum_nonneg fun i hi => mul_nonneg (sq_nonneg _) (hI i hi).1
  rw [hQ]
  linarith [upper_power L f r _ _ hl hf hr x y, mul_nonneg hD.le k]

#print axioms six_terms
#print axioms reduction
#print axioms rational_margins
#print axioms lower_power
#print axioms sign_change
#print axioms small_pair
#print axioms upper_power
#print axioms upper_from_blocks
end PowerTrace
