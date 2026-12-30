import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

noncomputable section
namespace EvenJump
open Real Set
set_option maxHeartbeats 2600000

theorem between {f g : ℝ → ℝ} (h : ∀ x, HasDerivAt f (g x) x)
    {a b : ℝ} (lt : a < b) :
    ∃ c ∈ Ioo a b, (f a ≤ f b → 0 ≤ g c) ∧ (f b ≤ f a → g c ≤ 0) := by
  obtain ⟨c, hc, he⟩ := exists_hasDerivAt_eq_slope f g lt
    (fun x _ => (h x).continuousAt.continuousWithinAt) (fun x _ => h x)
  refine ⟨c, hc, ?_, ?_⟩
  · intro l
    rw [he]
    exact div_nonneg (sub_nonneg.mpr l) (sub_nonneg.mpr lt.le)
  · intro l
    rw [he]
    exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr l) (sub_nonneg.mpr lt.le)

theorem double_contact {F G H J : ℝ → ℝ}
    (d1 : ∀ x, HasDerivAt F (G x) x)
    (d2 : ∀ x, HasDerivAt G (H x) x)
    (d3 : ∀ x, HasDerivAt H (J x) x)
    (h0 : F 0 = 0) (h1 : F 1 = 0) (g0 : G 0 = 0) (g1 : G 1 = 0)
    (crossing : ∀ a b, 0 < a → a < b → b < 2 → 0 ≤ J a → 0 < J b)
    (y : ℝ) (hy : 0 < y) (hy' : y ≤ 2) (ne : y ≠ 1) : 0 < F y := by
  by_contra! h
  have trio : ∃ a b c, 0 < a ∧ a < b ∧ b < c ∧ c < 2 ∧ H a ≤ 0 ∧ 0 ≤ H b ∧ H c ≤ 0 := by
    rcases lt_or_gt_of_ne ne with lo|hi
    · obtain ⟨v, ⟨vp, vy⟩, _, nv⟩ := between d1 hy
      obtain ⟨w, ⟨yw, we⟩, pw, _⟩ := between d1 lo
      obtain ⟨a, ⟨ap, av⟩, _, na⟩ := between d2 vp
      obtain ⟨b, ⟨vb, bw⟩, pb, _⟩ := between d2 (vy.trans yw)
      obtain ⟨c, ⟨wc, ce⟩, _, nc⟩ := between d2 we
      have nv' := nv (by linarith)
      have pw' := pw (by linarith)
      exact ⟨a,b,c,ap,av.trans vb,bw.trans wc,by linarith,na (by linarith),
        pb (by linarith),nc (by linarith)⟩
    · obtain ⟨v, ⟨vp, ve⟩, pv, nv⟩ := between d1 zero_lt_one
      obtain ⟨w, ⟨ew, wy⟩, _, nw⟩ := between d1 hi
      obtain ⟨a, ⟨ap, av⟩, _, na⟩ := between d2 vp
      obtain ⟨b, ⟨vb, be⟩, pb, _⟩ := between d2 ve
      obtain ⟨c, ⟨ec, cw⟩, _, nc⟩ := between d2 ew
      have nv' := nv (by linarith)
      have nw' := nw (by linarith)
      exact ⟨a,b,c,ap,av.trans vb,be.trans ec,by linarith,na (by linarith),
        pb (by linarith),nc (by linarith)⟩
  obtain ⟨a,b,c,ap,ab,bc,ce,na,pb,nc⟩ := trio
  obtain ⟨u, ⟨au,ub⟩, pu, _⟩ := between d3 ab
  obtain ⟨v, ⟨bv,vc⟩, _, nv⟩ := between d3 bc
  exact (crossing u v (ap.trans au) (ub.trans bv) (vc.trans ce)
    (pu (na.trans pb))).not_ge (nv (nc.trans pb))

theorem increase {f g : ℝ → ℝ} {a b : ℝ} (lt : a < b)
    (diff : ∀ x ∈ Icc a b, HasDerivAt f (g x) x)
    (pos : ∀ x ∈ Ioo a b, 0 < g x) : f a < f b := by
  obtain ⟨x, hx, ex⟩ := exists_hasDerivAt_eq_slope f g lt
    (fun t ht => (diff t ht).continuousAt.continuousWithinAt)
    (fun t ht => diff t (Ioo_subset_Icc_self ht))
  have p := pos x hx
  rw [ex] at p
  by_contra! h
  exact p.not_ge (div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr h) (sub_nonneg.mpr lt.le))

theorem sin_scale (R x : ℝ) :
    HasDerivAt (fun t => sin (R*t)) (R*cos (R*x)) x := by
  convert ((hasDerivAt_id' x).const_mul R).sin using 1
  simp [mul_comm]

theorem cos_scale (R x : ℝ) :
    HasDerivAt (fun t => cos (R*t)) (-R*sin (R*x)) x := by
  convert ((hasDerivAt_id' x).const_mul R).cos using 1
  simp
  ring

theorem wronskian (R : ℝ) (hr : 0 < R) (hu : R < π/2)
    (y : ℝ) (hy : 0 < y) (hy' : y < 1) :
    0 < R*cos (R*y)*sin (π*y) - sin (R*y)*(π*cos (π*y)) := by
  let f := fun t => R*cos (R*t)*sin (π*t) - sin (R*t)*(π*cos (π*t))
  suffices h : f 0 < f y by simpa [f] using h
  apply increase (g := fun t => (π^2-R^2)*sin (R*t)*sin (π*t)) hy
  · intro t _
    convert (((cos_scale R t).const_mul R).fun_mul (sin_scale π t)).sub
      ((sin_scale R t).fun_mul ((cos_scale π t).const_mul π)) using 1
    ring
  · rintro t ⟨ht, ht'⟩
    have a := mul_lt_mul_of_pos_left (ht'.trans hy') hr
    have b := mul_lt_mul_of_pos_left (ht'.trans hy') pi_pos
    exact mul_pos (mul_pos (by nlinarith [pi_pos])
      (sin_pos_of_pos_of_lt_pi (by positivity) (by linarith)))
      (sin_pos_of_pos_of_lt_pi (by positivity) (by linarith))

theorem sin_ratio (R : ℝ) (hr : 0 < R) (hu : R < π/2)
    (x y : ℝ) (hx : 0 < x) (hxy : x < y) (hy : y < 1) :
    sin (R*x) / sin (π*x) < sin (R*y) / sin (π*y) := by
  have pos : ∀ t ∈ Icc x y, 0 < sin (π*t) := by
    rintro t ⟨ht,ht'⟩
    exact sin_pos_of_pos_of_lt_pi (mul_pos pi_pos (by linarith))
      (by nlinarith [mul_lt_mul_of_pos_left (ht'.trans_lt hy) pi_pos])
  apply increase (f := fun t => sin (R*t) / sin (π*t))
    (g := fun t => (R*cos (R*t)*sin (π*t) - sin (R*t)*(π*cos (π*t))) /
        sin (π*t)^2) hxy
  · exact fun t ht => (sin_scale R t).fun_div (sin_scale π t) (pos t ht).ne'
  · intro t ht
    exact div_pos (wronskian R hr hu t (hx.trans ht.1) (ht.2.trans hy))
      (pow_pos (pos t (Ioo_subset_Icc_self ht)) 2)

theorem crossing (R b : ℝ) (hr : 0 < R) (hu : R < π/2) (hb : 0 < b)
    (x y : ℝ) (hx : 0 < x) (hxy : x < y) (hy : y < 2)
    (hg : 0 ≤ 2*R^3*sin (R*x)-b*π^3*sin (π*x)) :
    0 < 2*R^3*sin (R*y)-b*π^3*sin (π*y) := by
  have py := hx.trans hxy
  have pr : 0 < sin (R*y) := sin_pos_of_pos_of_lt_pi (by positivity)
    (by nlinarith [mul_lt_mul_of_pos_left hy hr])
  by_cases low : y < 1
  · have sx : 0 < sin (π*x) := sin_pos_of_pos_of_lt_pi (by positivity)
      (by nlinarith [mul_lt_mul_of_pos_left (hxy.trans low) pi_pos])
    have sy : 0 < sin (π*y) := sin_pos_of_pos_of_lt_pi (by positivity)
      (by nlinarith [mul_lt_mul_of_pos_left low pi_pos])
    have h := (div_lt_div_iff₀ sx sy).mp (sin_ratio R hr hu x y hx hxy low)
    apply pos_of_mul_pos_left _ sx.le
    linarith [mul_lt_mul_of_pos_left h (show 0 < 2*R^3 by positivity),
      mul_nonneg hg sy.le]
  have np : sin (π*y) ≤ 0 := by
    have v := sin_nonneg_of_nonneg_of_le_pi
      (show 0 ≤ π*y-π by nlinarith [pi_pos]) (by nlinarith [pi_pos])
    rw [sin_sub_pi] at v
    linarith
  exact sub_pos.mpr (lt_of_le_of_lt (mul_nonpos_of_nonneg_of_nonpos (by positivity) np)
    (by positivity))

theorem sinc_sign (x : ℝ) (hx : 0 < x) (hu : x ≤ π) :
    0 < sin x - x*cos x := by
  suffices h : sin 0 - 0*cos 0 < sin x - x*cos x by simpa using h
  apply increase (f := fun t => sin t - t*cos t) (g := fun t => t*sin t) hx
  · intro t _
    convert (hasDerivAt_sin t).sub ((hasDerivAt_id' t).fun_mul (hasDerivAt_cos t)) using 1
    ring
  · exact fun t ht => mul_pos ht.1 (sin_pos_of_pos_of_lt_pi ht.1 (ht.2.trans_le hu))

theorem secondary (x : ℝ) (hx : 0 < x) (hu : x ≤ π) :
    0 < 1-cos x-x*sin x/2 := by
  have a : 1-cos 0-0*sin 0/2 < 1-cos x-x*sin x/2 := by
    apply increase (f := fun t => 1-cos t-t*sin t/2)
      (g := fun t => (sin t-t*cos t)/2) hx
    · intro t _
      convert ((hasDerivAt_cos t).const_sub 1).sub
        (((hasDerivAt_id' t).fun_mul (hasDerivAt_sin t)).div_const 2) using 1
      ring
    · exact fun t ht => half_pos (sinc_sign t ht.1 (ht.2.le.trans hu))
  simpa using a

theorem sinc_decay (R t : ℝ) (hr : 0 < R) (ht : R < t) (hu : t ≤ π) :
    R*sin t < t*sin R := by
  have a : -(sin R/R) < -(sin t/t) := by
    apply increase (f := fun x => -(sin x/x))
      (g := fun x => -((cos x*x-sin x*1)/x^2)) ht
    · exact fun x h => ((hasDerivAt_sin x).fun_div (hasDerivAt_id' x) (hr.trans_le h.1).ne').neg
    · intro x h
      have px := hr.trans h.1
      exact neg_pos.mpr (div_neg_of_neg_of_pos
        (by linarith [sinc_sign x px (h.2.le.trans hu)]) (by positivity))
  linarith [(div_lt_div_iff₀ (hr.trans ht) hr).mp (neg_lt_neg_iff.mp a)]

theorem outer (R y : ℝ) (hr : 0 < R) (hu : R < π/2) (hy : 2 ≤ y) :
    0 < R*sin R*y^2-2*(1-cos (R*y)) := by
  have hs := sin_pos_of_pos_of_lt_pi hr (by linarith)
  have sr : sin R < R := by
    have a : 0-sin 0 < R-sin R := by
      apply increase (f := fun x => x-sin x) (g := fun x => 1-cos x) hr
      · exact fun x _ => (hasDerivAt_id' x).sub (hasDerivAt_sin x)
      · intro x h
        have b := cos_lt_cos_of_nonneg_of_le_pi le_rfl (show x ≤ π by linarith [h.2]) h.1
        simpa using sub_pos.mpr b
    simpa using a
  let t := R*y/2
  have lo : R ≤ t := by unfold t; nlinarith
  have st : |sin t| ≤ (y/2)*sin R := by
    by_cases sm : t ≤ π/2
    · rw [abs_of_nonneg (sin_nonneg_of_nonneg_of_le_pi (hr.le.trans lo) (by linarith))]
      apply le_of_mul_le_mul_left _ hr
      have : R*sin t ≤ t*sin R := by
        rcases lo.eq_or_lt with e|e
        · rw [e]
        · exact (sinc_decay R t hr e (by linarith)).le
      unfold t at *
      linarith
    have a := sinc_decay R (π/2) hr hu (by linarith)
    rw [sin_pi_div_two] at a
    apply (abs_sin_le_one t).trans
    apply le_of_mul_le_mul_left _ hr
    have b := mul_le_mul_of_nonneg_right (le_of_not_ge sm) hs.le
    unfold t at b
    linarith

  have sq := pow_le_pow_left₀ (abs_nonneg _) st 2
  rw [sq_abs] at sq
  rw [show R*y = 2*t by unfold t; ring, cos_two_mul']
  linarith [sin_sq_add_cos_sq t, mul_pos (mul_pos (sub_pos.mpr sr) hs)
    (show 0 < y^2 from pow_pos (by linarith : 0 < y) 2)]

def gap (R y : ℝ) : ℝ :=
  R*sin R*y^2-2*(1-cos (R*y))+(1-cos R-R*sin R/2)*(1-cos (π*y))

theorem dual_exact (R : ℝ) (hr : 0 < R) (hu : R < π/2)
    (y : ℝ) (hy : 0 ≤ y) :
    0 ≤ gap R y ∧ (gap R y = 0 ↔ y=0 ∨ y=1) := by
  let b := 1-cos R-R*sin R/2
  have hb : 0 < b := secondary R hr (by linarith)
  let G := fun t => 2*R*sin R*t-2*R*sin (R*t)+b*π*sin (π*t)
  let H := fun t => 2*R*sin R-2*R^2*cos (R*t)+b*π^2*cos (π*t)
  let J := fun t => 2*R^3*sin (R*t)-b*π^3*sin (π*t)
  have f0 : gap R 0 = 0 := by simp [gap]
  have f1 : gap R 1 = 0 := by simp [gap]; ring
  rcases hy.eq_or_lt with h|h
  · subst y
    simp [f0]
  by_cases ne : y=1
  · subst y
    simp [f1]
  suffices he : 0 < gap R y from
    ⟨he.le, iff_of_false he.ne' (not_or.mpr ⟨h.ne', ne⟩)⟩
  rcases le_total 2 y with more|less
  · exact add_pos_of_pos_of_nonneg (outer R y hr hu more)
      (mul_nonneg hb.le (sub_nonneg.mpr (cos_le_one _)))
  have d1 : ∀ t, HasDerivAt (gap R) (G t) t := by
    intro t
    unfold gap G b
    convert ((((hasDerivAt_id' t).pow 2).const_mul (R*sin R)).sub
      (((cos_scale R t).const_sub 1).const_mul 2)).add
        (((cos_scale π t).const_sub 1).const_mul (1-cos R-R*sin R/2)) using 1
    simp
    ring
  have d2 : ∀ t, HasDerivAt G (H t) t := by
    intro t
    unfold G H
    convert (((hasDerivAt_id' t).const_mul (2*R*sin R)).sub
      ((sin_scale R t).const_mul (2*R))).add ((sin_scale π t).const_mul (b*π)) using 1
    ring
  have d3 : ∀ t, HasDerivAt H (J t) t := by
    intro t
    unfold H J
    convert (((cos_scale R t).const_mul (2*R^2)).const_sub (2*R*sin R)).add
      ((cos_scale π t).const_mul (b*π^2)) using 1
    ring
  exact double_contact d1 d2 d3 f0 f1 (by simp [G]) (by simp [G])
    (crossing R b hr hu hb) y h less ne

#print axioms between
#print axioms double_contact
#print axioms increase
#print axioms sin_scale
#print axioms cos_scale
#print axioms wronskian
#print axioms sin_ratio
#print axioms crossing
#print axioms sinc_sign
#print axioms secondary
#print axioms sinc_decay
#print axioms outer
#print axioms dual_exact
end EvenJump
