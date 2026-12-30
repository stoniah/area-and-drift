import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace Parabola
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

theorem normalized_loss (u : ℝ) (hu : 0 ≤ u) (hu' : u ≤ 2) :
    u^2/6 - 2/81 ≤ u^3/3-u^5/60-u^4/12 := by
  rcases le_total u 1 with q|q
  · have a : 0 ≤ (u-2/3)^2*(u+1/3) := by positivity
    have b : 0 ≤ u^3*(1-u) := mul_nonneg (by positivity) (by linarith)
    have d : 0 ≤ u^3*(1-u^2) := mul_nonneg (by positivity) (by nlinarith)
    linarith [show 0 ≤ u^3 by positivity]
  · have b : 0 ≤ u^2*(2-u)*(u^2+7*u-6) :=
      mul_nonneg (mul_nonneg (sq_nonneg u) (by linarith)) (by nlinarith)
    linarith [sq_nonneg u]

theorem near_contact (h u : ℝ) (hh : 0 ≤ h) (hh' : h ≤ 1) (hu : 0 ≤ u)
    (hu' : u ≤ 2) :
    h^2*(h*u)^2/6-2*h^4/81 ≤
    h^2*(2*u-u^2)-(2*h*sin (h*u)-2*(1-cos (h*u))) := by
  have ht := mul_nonneg hh hu
  have a := mul_nonneg hh (sin5 (h*u) ht)
  have b := cos4 (h*u) ht
  have d := mul_le_mul_of_nonneg_left (normalized_loss u hu hu') (pow_nonneg hh 4)
  have e : 0 ≤ h^4*u^5*(1-h^2) := mul_nonneg (by positivity) (by nlinarith)
  linarith

theorem interpolate (C h x T D : ℝ)
    (hi : C ≤ 2/3) (m : 2*x ≤ T)
    (upper : D ≤ C*h^2*(1+T/8))
    (lower : h^2*T/6-2*h^4/81 ≤ D-(2*C*h^2-2*x)) :
    (1-(1/6-C/8)*h^2)*(2*x-C*h^2) ≥ ((1/6-C/8)*C-2/81)*h^4 := by
  have hc : 0 ≤ 1/6-C/8 := by linarith
  have a := mul_le_mul_of_nonneg_left m (mul_nonneg hc (sq_nonneg h))
  linarith

theorem strict_loss (C h x : ℝ) (lo : 3/5 ≤ C) (hi : C ≤ 2/3)
    (hh : 0 < h) (hh' : h ≤ 1)
    (b : (1-(1/6-C/8)*h^2)*(2*x-C*h^2) ≥ ((1/6-C/8)*C-2/81)*h^4) :
    C*h^2 < 2*x := by
  have a : 0 < (1/6-C/8)*C-2/81 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hi) (sub_nonneg.mpr lo)]
  have g : 0 < 1-(1/6-C/8)*h^2 := by
    nlinarith [mul_nonneg (show 0 ≤ C by linarith) (sq_nonneg h)]
  by_contra! hbad
  linarith [mul_nonpos_of_nonneg_of_nonpos g.le (sub_nonpos.mpr hbad),
    mul_pos a (pow_pos hh 4)]

theorem quadratic_gap (m q s : ℝ) (hq : 0 < q) (hs : s*q=m) (C : ℝ)
    (bound : 2*s*m-s^2*q ≤ C) : m^2 ≤ C*q := by
  rw [← hs] at bound ⊢
  linarith [mul_le_mul_of_nonneg_right bound hq.le]

theorem missing_disk (s t d eps z v : ℝ) (hs : 0 ≤ s)
    (hd : 0 ≤ d) (he : eps*v ≤ d/4) (ht : s/2 ≤ |t|)
    (hz : z ≤ 1 - d*t^2) : z + s^2*eps*v ≤ 1 := by
  have a : s^2/4 ≤ t^2 := by nlinarith [sq_abs t]
  linarith [mul_le_mul_of_nonneg_left a hd, mul_le_mul_of_nonneg_left he (sq_nonneg s)]

theorem fourth_gain (C b m n a e : ℝ) :
    (n-b*C) - 2*(m-b*C) = -(2*m-n-b*C) ∧
    ((a + e*(n-b*C)) - 2*e*(m-b*C) = a-e*(2*m-n-b*C)) := by
  constructor <;> ring

#print axioms positive_from_deriv
#print axioms sin1
#print axioms cos2
#print axioms sin3
#print axioms cos4
#print axioms sin5
#print axioms normalized_loss
#print axioms near_contact
#print axioms interpolate
#print axioms strict_loss
#print axioms quadratic_gap
#print axioms missing_disk
#print axioms fourth_gain
end Parabola
