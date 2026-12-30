import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace GlobalParabola
open Real Set
set_option maxHeartbeats 3200000

theorem positive_from_deriv {f g : ℝ → ℝ} (initial : 0 ≤ f 0)
    (diff : ∀ x, HasDerivAt f (g x) x)
    (h : ∀ x, 0 ≤ x → 0 ≤ g x) (t : ℝ) (ht : 0 ≤ t) : 0 ≤ f t := by
  have mono : MonotoneOn f (Ici (0:ℝ)) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
      (fun x _ => (diff x).continuousAt.continuousWithinAt)
      (fun x _ => (diff x).hasDerivWithinAt)
      (fun x hx => h x (interior_subset hx))
  exact initial.trans (mono (show (0:ℝ) ≤ 0 by rfl) ht ht)

theorem sin1 (t : ℝ) (ht : 0 ≤ t) : 0 ≤ t - sin t :=
  positive_from_deriv (f := fun x => x-sin x) (g := fun x => 1-cos x)
    (by simp) (fun x => (hasDerivAt_id' x).sub (hasDerivAt_sin x))
    (fun x _ => sub_nonneg.mpr (cos_le_one x)) t ht

theorem cos2 (t : ℝ) (ht : 0 ≤ t) : 0 ≤ cos t - 1 + t^2/2 := by
  refine positive_from_deriv (f := fun x => cos x - 1 + x^2/2)
    (g := fun x => x-sin x) (by norm_num) ?_ sin1 t ht
  intro x
  convert ((hasDerivAt_cos x).sub_const 1).add (((hasDerivAt_id' x).pow 2).div_const 2) using 1
  simp
  ring

theorem sin3 (t : ℝ) (ht : 0 ≤ t) : 0 ≤ sin t - t + t^3/6 := by
  refine positive_from_deriv (f := fun x => sin x - x + x^3/6)
    (g := fun x => cos x - 1 + x^2/2) (by norm_num) ?_ cos2 t ht
  intro x
  convert ((hasDerivAt_sin x).sub (hasDerivAt_id' x)).add
    (((hasDerivAt_id' x).pow 3).div_const 6) using 1
  simp
  ring

theorem cos4 (t : ℝ) (ht : 0 ≤ t) : 0 ≤ 1 - cos t - t^2/2 + t^4/24 := by
  refine positive_from_deriv (f := fun x => 1-cos x-x^2/2+x^4/24)
    (g := fun x => sin x - x + x^3/6) (by norm_num) ?_ sin3 t ht
  intro x
  have d := hasDerivAt_id' x
  convert (((hasDerivAt_cos x).const_sub 1).sub ((d.pow 2).div_const 2)).add
    ((d.pow 4).div_const 24) using 1
  simp
  ring

theorem sin5 (t : ℝ) (ht : 0 ≤ t) : 0 ≤ t - sin t - t^3/6 + t^5/120 := by
  refine positive_from_deriv (f := fun x => x-sin x-x^3/6+x^5/120)
    (g := fun x => 1-cos x-x^2/2+x^4/24) (by norm_num) ?_ cos4 t ht
  intro x
  have d := hasDerivAt_id' x
  convert (((hasDerivAt_id' x).sub (hasDerivAt_sin x)).sub
    ((d.pow 3).div_const 6)).add ((d.pow 5).div_const 120) using 1
  simp
  ring

theorem negative_poly (v : ℝ) (hv : 0 ≤ v) (hv' : v ≤ 1/4) :
    v^3/3+v^4/12+v^2/9 ≤ 1/80 := by
  have a : 0 ≤ (1/4-v)*(v^3/12+17*v^2/48+115*v/576+115/2304) :=
    mul_nonneg (by linarith) (by positivity)
  linarith

theorem positive_poly (t u : ℝ) (ht : t ≤ 5/3) (hu : 0 ≤ u)
    (hu' : u ≤ 9/4) (hx : u ≤ 2 ∨ t ≤ 1) :
    u^2/9-1/80 ≤ u^3/3-u^4/12-t*u^5/60 := by
  have c : 0 ≤ (5/3-t)*u^5 := mul_nonneg (by linarith) (by positivity)
  rcases le_total u 1 with q|q
  · have a : 0 ≤ u^3*(1-u)*(u+4) := mul_nonneg
      (mul_nonneg (by positivity) (by linarith)) (by positivity)
    have b : 0 ≤ (u-1/3)^2*(2*u+1/3) := by positivity
    linarith
  rcases hx with h|h
  · have a : 0 ≤ u^2*(2-u)*(u^2+5*u-2) :=
      mul_nonneg (mul_nonneg (sq_nonneg _) (by linarith)) (by nlinarith)
    linarith
  have a : 0 ≤ u^2*(9/4-u)*(u^2+29*u/4-59/16) :=
    mul_nonneg (mul_nonneg (sq_nonneg _) (by linarith)) (by nlinarith)
  have b : 0 ≤ (1-t)*u^5 := mul_nonneg (by linarith) (by positivity)
  linarith [sq_nonneg u]

theorem angle_loss (h u : ℝ) (hh : 0 ≤ h) (ht : h^2 ≤ 5/3)
    (hu : -(1/4) ≤ u) (hu' : u ≤ 9/4) (hx : u ≤ 2 ∨ h^2 ≤ 1) :
    h^4*(u^2/9-1/80) ≤
      h^2*(2*u-u^2)-(2*h*sin (h*u)-2*(1-cos (h*u))) := by
  rcases le_total 0 u with ha|ha
  · have a := mul_nonneg hh (sin5 (h*u) (mul_nonneg hh ha))
    have b := cos4 (h*u) (mul_nonneg hh ha)
    have c := mul_le_mul_of_nonneg_left (positive_poly _ _ ht ha hu' hx) (pow_nonneg hh 4)
    linarith
  have ht' : 0 ≤ -(h*u) := neg_nonneg.mpr (mul_nonpos_of_nonneg_of_nonpos hh ha)
  have a := mul_nonneg hh (sin3 (-(h*u)) ht')
  have b := cos4 (-(h*u)) ht'
  rw [sin_neg] at a
  rw [cos_neg] at b
  have c := mul_le_mul_of_nonneg_left (negative_poly (-u) (by linarith) (by linarith))
    (pow_nonneg hh 4)
  linarith

theorem deficit {C S T a : ℝ} (lo : 1/2 ≤ C) (hi : C ≤ 2/3)
    (ha : 0 < a) (ha' : a ≤ 5/3)
    (estimate : S ≤ C-a*((1/9-C/8)*T-1/80))
    (slope : S-2*a/1000 ≤ T) : S+a/1000 < C := by
  by_contra! h
  have ht : 99/200 ≤ T := by linarith
  have hh : 1/800 ≤ (1/9-C/8)*T-1/80 := by
    linarith [mul_nonneg (sub_nonneg.mpr hi) (show 0 ≤ T by linarith)]
  linarith [mul_le_mul_of_nonneg_left hh ha.le]

theorem delete_disk (x y b p q : ℝ)
    (hb : 0 ≤ b) (hrest : x^2+y^2 ≤ 2*x)
    (hbad : (p-b)^2+q^2 ≤ b^2) (hall : (x+p)^2+(y+q)^2 ≤ 1) :
    x^2+y^2 ≤ (1+b/2)^2 := by
  by_contra! h
  let r := √(x^2+y^2)
  have he : r^2 = x^2+y^2 := Real.sq_sqrt (by positivity)
  have hr : 0 ≤ r := Real.sqrt_nonneg _
  have hp : 1+b/2 < r := by nlinarith
  have hx : r/2 ≤ x := by nlinarith
  have disk : (x*(x+p)+y*(y+q))^2 ≤ r^2 := by
    linarith [sq_nonneg (x*(y+q)-y*(x+p)),mul_le_mul_of_nonneg_left hall
      (show 0 ≤ x^2+y^2 by positivity)]
  have he' : (x*(p-b)+y*q)^2 ≤ (r*b)^2 := by
    linarith [sq_nonneg (x*q-y*(p-b)),mul_le_mul_of_nonneg_left hbad
      (show 0 ≤ x^2+y^2 by positivity),congrArg (fun u : ℝ => u*b^2) he]
  have h1 : x*(x+p)+y*(y+q) ≤ r := by nlinarith
  have h2 : -(r*b) ≤ x*(p-b)+y*q := by nlinarith [mul_nonneg hr hb]
  linarith [mul_le_mul_of_nonneg_left hx hb, mul_lt_mul_of_pos_left hp (show 0 < r by linarith)]

theorem cost_at_two (h : ℝ) (hh : 0 ≤ h) (h1 : 1 ≤ h^2)
    (h2 : h^2 ≤ 5/3) : 2*h*sin (h*2)-2*(1-cos (h*2)) < -(h^2/2) := by
  have a := mul_nonneg hh (sin5 (h*2) (by linarith))
  have b := cos4 (h*2) (by linarith)
  have d : 0 ≤ h^2*(h^2-1)*(5/3-h^2) :=
    mul_nonneg (mul_nonneg (sq_nonneg _) (by linarith)) (by linarith)
  linarith [show 0 ≤ h^2*(5/3-h^2) from mul_nonneg (sq_nonneg _) (by linarith)]

#print axioms negative_poly
#print axioms positive_poly
#print axioms angle_loss
#print axioms deficit
#print axioms delete_disk
#print axioms cost_at_two
end GlobalParabola
