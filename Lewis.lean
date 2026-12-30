import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

noncomputable section
namespace Lewis
open Finset
set_option maxHeartbeats 4800000
variable {ι : Type*} [Fintype ι]

open Real

lemma sn {x : ℝ} (h : 0 ≤ x) : 0 ≤ sinh x := by
  rw [sinh_eq]
  exact div_nonneg (sub_nonneg.mpr (exp_le_exp.mpr (by linarith))) (by norm_num)

lemma cm {x y : ℝ} (hx : 0 ≤ x) (h : x ≤ y) : cosh x ≤ cosh y := by
  let a := (y+x)/2
  let b := (y-x)/2
  have ha : 0 ≤ a := by dsimp [a]; linarith
  have hb : 0 ≤ b := by dsimp [b]; linarith
  have h1 : a-b=x := by dsimp [a,b]; ring
  have h2 : a+b=y := by dsimp [a,b]; ring
  rw [← h1, ← h2, cosh_add, cosh_sub]
  linarith [mul_nonneg (sn ha) (sn hb)]

lemma ds (x : ℝ) : HasDerivAt sinh (cosh x) x := by
  have h := ((hasDerivAt_exp x).sub (hasDerivAt_id' x).neg.exp).div_const 2
  rw [cosh_eq]
  simp only [Pi.neg_apply, mul_neg, mul_one, sub_neg_eq_add] at h
  exact h.congr_of_eventuallyEq (Filter.Eventually.of_forall sinh_eq)

theorem sinh_scale {a x : ℝ} (ha : 0 ≤ a) (ha' : a ≤ 1) (hx : 0 ≤ x) :
    sinh (a*x) ≤ a*sinh x := by
  let f := fun t : ℝ => a*sinh t - sinh (a*t)
  let g := fun t : ℝ => a*cosh t - cosh (a*t)*a
  have dh (t : ℝ) : HasDerivAt f (g t) t := by
    have d : HasDerivAt (fun y : ℝ => a*y) a t := by
      simpa using (hasDerivAt_id' t).const_mul a
    exact ((ds t).const_mul a).sub ((ds (a*t)).comp t d)
  have hm : MonotoneOn f (Set.Ici 0) := by
    refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
      (fun t _ => (dh t).continuousAt.continuousWithinAt)
      (fun t _ => (dh t).hasDerivWithinAt) ?_
    intro t ht
    have ht' : 0 ≤ t := interior_subset ht
    have c := cm (mul_nonneg ha ht') (mul_le_of_le_one_left ht' ha')
    dsimp [g]
    nlinarith
  have h := hm (show (0:ℝ) ∈ Set.Ici 0 from le_refl (0:ℝ)) (show x ∈ Set.Ici 0 from hx) hx
  simpa [f] using h

lemma double (x : ℝ) : cosh (2*x)-1 = 2*sinh x^2 := by
  rw [cosh_two_mul]
  linarith [cosh_sq_sub_sinh_sq x]

theorem cosh_scale {a : ℝ} (ha : |a| ≤ 1) (x : ℝ) :
    cosh (a*x)-1 ≤ a^2*(cosh x-1) := by
  rw [← cosh_abs (a*x), abs_mul, ← cosh_abs x, ← sq_abs a]
  have h := sinh_scale (abs_nonneg a) ha (div_nonneg (abs_nonneg x) (by norm_num : (0:ℝ) ≤ 2))
  have h' := pow_le_pow_left₀ (sn (mul_nonneg (abs_nonneg a)
    (div_nonneg (abs_nonneg x) (by norm_num : (0:ℝ) ≤ 2)))) h 2
  have h1 := double (|a| * (|x|/2))
  have h2 := double (|x|/2)
  rw [show 2*(|a| * (|x|/2)) = |a| * |x| by ring] at h1
  rw [show 2*(|x|/2) = |x| by ring] at h2
  rw [h1,h2]
  linarith only [h']

/-- Control both signs of the trace correction. -/
theorem trace_bound (h t : ι → ℝ) {k a : ℝ} (ha : |a| ≤ 1)
    (hend : ∑ i, |h i| * cosh (t i) ≤ k) :
    |(∑ i, h i * cosh (a*t i)) - ∑ i, h i| ≤ a^2*(k-∑ i, h i) := by
  rw [← sum_sub_distrib]
  refine le_trans (abs_sum_le_sum_abs _ _) ?_
  have hi (i : ι) :
      |h i * cosh (a*t i) - h i| ≤ a^2 * (|h i| * cosh (t i) - h i) := by
    have hg : 1 ≤ cosh (a*t i) := by
      simpa only [cosh_abs,cosh_zero] using cm (le_refl 0) (abs_nonneg (a*t i))
    rw [← mul_sub_one, abs_mul, abs_of_nonneg (sub_nonneg.mpr hg)]
    have he := mul_le_mul_of_nonneg_left (cosh_scale ha (t i)) (abs_nonneg (h i))
    linarith only [he, mul_le_mul_of_nonneg_left (le_abs_self (h i)) (sq_nonneg a)]
  refine le_trans (sum_le_sum (s:=univ) (fun i _ => hi i)) ?_
  rw [← mul_sum, sum_sub_distrib]
  exact mul_le_mul_of_nonneg_left (sub_le_sub hend le_rfl) (sq_nonneg a)

/-- Endpoint estimate from the two tight-frame sum rules. The two
weight vectors are the squared row lengths. -/
theorem tight_frame (r s : ι → ℝ) (e f : ι → ι → ℝ) {k : ℝ}
    (hr : ∀ i, 0 ≤ r i) (hs : ∀ j, 0 ≤ s j)
    (hr' : ∑ i, r i = k) (hs' : ∑ j, s j = k)
    (he : ∀ j, ∑ i, r i*(e i j)^2 = 1)
    (hf : ∀ i, ∑ j, s j*(f i j)^2 = 1) :
    (∑ i, ∑ j, r i*s j*|e i j| * |f i j|) ≤ k := by
  have E : (∑ i, ∑ j, s j * (r i*(e i j)^2)) = k := by
    rw [sum_comm]
    simp only [← mul_sum, he, mul_one, hs']
  have F : (∑ i, ∑ j, r i * (s j*(f i j)^2)) = k := by
    simp only [← mul_sum, hf, mul_one, hr']
  have HH : (∑ i, ∑ j, 2 * (r i*s j*|e i j| * |f i j|)) ≤
      ∑ i, ∑ j, (s j * (r i*(e i j)^2) + r i * (s j*(f i j)^2)) := by
    refine sum_le_sum fun i _ => sum_le_sum fun j _ => ?_
    have h := mul_nonneg (mul_nonneg (hr i) (hs j))
      (sq_nonneg (|e i j| - |f i j|))
    rw [sub_sq, sq_abs, sq_abs] at h
    linarith only [h]
  simp only [sum_add_distrib, E, F] at HH
  simp only [← mul_sum] at HH
  linarith only [HH]

/-- The gap estimate assuming the trace representation and the paired
endpoint estimate. The endpoint inequality allows zero rows. -/
theorem compare (r s : ι → ℝ) (e f : ι → ι → ℝ) (h t : ι × ι → ℝ)
    {k a : ℝ} (ha : |a| ≤ 1) (hr : ∀ i, 0 ≤ r i) (hs : ∀ j, 0 ≤ s j)
    (hr' : ∑ i, r i = k) (hs' : ∑ j, s j = k)
    (he : ∀ j, ∑ i, r i*(e i j)^2 = 1)
    (hf : ∀ i, ∑ j, s j*(f i j)^2 = 1)
    (hh : (∑ z, |h z| * cosh (t z)) ≤ ∑ i, ∑ j, r i*s j*|e i j| * |f i j|) :
    (1-a^2)*(k-∑ z, h z) ≤ k-∑ z, h z * cosh (a*t z) ∧
    k-∑ z, h z * cosh (a*t z) ≤ (1+a^2)*(k-∑ z, h z) := by
  have E := tight_frame r s e f hr hs hr' hs' he hf
  have h1 := abs_le.mp (trace_bound h t ha (hh.trans E))
  constructor <;> linarith only [h1.1,h1.2]

#print axioms sn
#print axioms cm
#print axioms ds
#print axioms sinh_scale
#print axioms double
#print axioms cosh_scale
#print axioms trace_bound
#print axioms tight_frame
#print axioms compare
end Lewis
