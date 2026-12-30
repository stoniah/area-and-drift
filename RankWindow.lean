import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace RankWindow
open Real Set
set_option maxHeartbeats 2600000

theorem sd (x : ℝ) : HasDerivAt Real.sinh (Real.cosh x) x := by
  have h := (((Real.hasDerivAt_exp x).sub
    ((Real.hasDerivAt_exp (-x)).comp x (hasDerivAt_id' x).neg)).div_const (2:ℝ))
  rw [show Real.sinh = (fun t : ℝ => (Real.exp t-Real.exp (-t))/2) from funext Real.sinh_eq]
  simp only [cosh_eq, Function.comp_def, mul_neg, mul_one, sub_neg_eq_add] at h ⊢
  exact h

theorem sn (x : ℝ) (hx : 0 ≤ x) : 0 ≤ Real.sinh x := by
  rw [sinh_eq]
  exact div_nonneg (sub_nonneg.mpr (exp_le_exp.mpr (by linarith))) (by norm_num)

theorem cm (x y : ℝ) (hx : 0 ≤ x) (h : x ≤ y) : Real.cosh x ≤ Real.cosh y := by
  have h1 := cosh_add ((y+x)/2) ((y-x)/2)
  have h2 := cosh_sub ((y+x)/2) ((y-x)/2)
  rw [show (y+x)/2+(y-x)/2=y by ring] at h1
  rw [show (y+x)/2-(y-x)/2=x by ring] at h2
  linarith [mul_nonneg (sn ((y+x)/2) (by linarith)) (sn ((y-x)/2) (by linarith))]

theorem sinh_bound (t x : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1) (hx : 0 ≤ x) :
    Real.sinh (t*x) ≤ t*Real.sinh x := by
  let f (z : ℝ) := t * Real.sinh z - Real.sinh (t*z)
  let g (z : ℝ) := t * Real.cosh z - Real.cosh (t*z)*t
  have hg (z : ℝ) : HasDerivAt f (g z) z := by
    have H := ((sd z).const_mul t).sub ((sd (t*z)).comp z ((hasDerivAt_id' z).const_mul t))
    simp only [mul_one] at H
    exact H
  have hd : MonotoneOn f (Ici 0) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
      (fun z _ => (hg z).continuousAt.continuousWithinAt)
      (fun z _ => (hg z).hasDerivWithinAt)
    intro z hz
    have h : 0 ≤ z := interior_subset hz
    unfold g
    nlinarith [mul_le_mul_of_nonneg_left (cm (t*z) z (by positivity) (by nlinarith)) ht]
  have h := hd (show (0:ℝ) ∈ Ici 0 by simp) (show x ∈ Ici 0 from hx) hx
  simpa [f, sub_nonneg] using h

theorem cosh_bound (t x : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    Real.cosh (t*x) - 1 ≤ t^2*(Real.cosh x-1) := by
  have sq := pow_le_pow_left₀ (sn (t*(|x|/2)) (by positivity))
    (sinh_bound t (|x|/2) ht ht' (by positivity)) 2
  have eq (z : ℝ) : Real.cosh (2*z)-1=2*Real.sinh z^2 := by
    rw [Real.cosh_two_mul,Real.cosh_sq]
    ring
  rw [← Real.cosh_abs (t*x), ← Real.cosh_abs x, abs_mul, abs_of_nonneg ht]
  have h := eq (t*(|x|/2))
  have g := eq (|x|/2)
  rw [show 2*(t*(|x|/2))=t*|x| by ring] at h
  rw [show 2*(|x|/2)=|x| by ring] at g
  rw [h,g]
  nlinarith

open Finset

/-- Finite symmetrized pairing bound. Coefficients may have either sign. -/
theorem sum_bound {ι : Type*} [Fintype ι] (u x : ι → ℝ) (t b B : ℝ)
    (ht : 0 ≤ t) (ht' : t ≤ 1) (h0 : ∑ i, u i ≤ b)
    (h1 : ∑ i, |u i| * Real.cosh (x i) ≤ B) :
    ∑ i, u i * Real.cosh (t*x i) ≤ (1-t^2)*b+t^2*B := by
  have one (y : ℝ) : 1 ≤ Real.cosh y := by
    rw [← Real.cosh_abs]
    simpa using cm 0 |y| le_rfl (abs_nonneg y)
  have each (i : ι) : u i * Real.cosh (t*x i) ≤
      (1-t^2)*u i + t^2*(|u i| * Real.cosh (x i)) := by
    have le := mul_le_mul_of_nonneg_left (cosh_bound t (x i) ht ht') (abs_nonneg (u i))
    nlinarith [mul_le_mul_of_nonneg_right (le_abs_self (u i))
      (sub_nonneg.mpr (one (t*x i))), mul_le_mul_of_nonneg_left
        (le_abs_self (u i)) (sq_nonneg t)]
  refine le_trans (sum_le_sum (s:=univ) (fun i _ => each i)) ?_
  rw [sum_add_distrib, ← mul_sum, ← mul_sum]
  exact add_le_add (mul_le_mul_of_nonneg_left h0 (by nlinarith))
    (mul_le_mul_of_nonneg_left h1 (sq_nonneg t))

theorem cases :
    4/9*(3*Real.sqrt 2-2) < 1 ∧
    1/4*(4*Real.sqrt 3-3) < 1 ∧
    (9/11)^2*(2*Real.sqrt 3-2) < 1 ∧
    (5/9)^2*(3*Real.sqrt 4-3) < 1 := by
  have a := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  have b := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  have c := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 4)
  have a' : Real.sqrt 2 < 17/12 := by nlinarith
  have b' : Real.sqrt 3 < 26/15 := by nlinarith
  have c' : Real.sqrt 4 ≤ 2 := by nlinarith [Real.sqrt_nonneg 4]
  refine ⟨?_,?_,?_,?_⟩ <;> linarith



#print axioms sd
#print axioms sn
#print axioms cm
#print axioms sinh_bound
#print axioms cosh_bound
#print axioms sum_bound
#print axioms cases
end RankWindow
