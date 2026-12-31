import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

noncomputable section
namespace ChebJump
open Real Set
set_option maxHeartbeats 2600000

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

theorem sinc_sign (x : ℝ) (hx : 0 < x) (hu : x ≤ π) :
    0 < sin x - x*cos x := by
  suffices h : sin 0 - 0*cos 0 < sin x - x*cos x by simpa using h
  apply increase (f := fun t => sin t - t*cos t) (g := fun t => t*sin t) hx
  · intro t _
    convert (hasDerivAt_sin t).sub ((hasDerivAt_id' t).fun_mul (hasDerivAt_cos t)) using 1
    ring
  · exact fun t ht => mul_pos ht.1 (sin_pos_of_pos_of_lt_pi ht.1 (ht.2.trans_le hu))

theorem dsinh (t : ℝ) : HasDerivAt sinh (cosh t) t := by
  convert ((hasDerivAt_exp t).fun_sub ((hasDerivAt_id' t).fun_neg.exp)).div_const 2 using 1
  · funext x
    exact sinh_eq x
  · rw [cosh_eq]
    ring

theorem dcosh (t : ℝ) : HasDerivAt cosh (sinh t) t := by
  convert ((hasDerivAt_exp t).fun_add ((hasDerivAt_id' t).fun_neg.exp)).div_const 2 using 1
  · funext x
    exact cosh_eq x
  · rw [sinh_eq]
    ring

theorem positiveSinh {t : ℝ} (ht : 0 < t) : 0 < sinh t := by
  rw [sinh_eq]
  exact div_pos (sub_pos.mpr (exp_lt_exp.mpr (by linarith))) (by norm_num)

/-- The factor on the cut. -/
theorem hyperbolic_start (x : ℝ) (hx : 0 < x) :
    0 < x*cosh x - sinh x := by
  suffices h : 0*cosh 0 - sinh 0 < x*cosh x - sinh x by simpa using h
  apply increase (f := fun t => t*cosh t - sinh t) (g := fun t => t*sinh t) hx
  · intro t _
    convert ((hasDerivAt_id' t).fun_mul (dcosh t)).sub (dsinh t) using 1
    ring
  · exact fun t ht => mul_pos ht.1 (positiveSinh ht.1)

theorem cut_sign (x : ℝ) (hx : 0 < x) :
    0 < x*(1+(2/3)*(sinh x)^2)-sinh x*cosh x := by
  let f := fun t : ℝ => t*(1+(2/3)*(sinh t)^2)-sinh t*cosh t
  suffices h : f 0 < f x by simpa [f] using h
  apply increase (g := fun t => 4/3*sinh t*(t*cosh t-sinh t)) hx
  · intro t _
    unfold f
    convert ((hasDerivAt_id' t).fun_mul ((((dsinh t).fun_pow 2).const_mul
      (2/3:ℝ)).const_add 1)).sub ((dsinh t).fun_mul (dcosh t)) using 1
    norm_num
    linarith [cosh_sq_sub_sinh_sq t]
  · intro t ht
    exact mul_pos (mul_pos (by norm_num) (positiveSinh ht.1)) (hyperbolic_start t ht.1)

theorem weight_sign (x : ℝ) (hx : 0 < x) (hu : x ≤ π) :
    0 < x*(1-(2/3)*(sin x)^2)-sin x*cos x := by
  let f := fun t : ℝ => t*(1-(2/3)*(sin t)^2)-sin t*cos t
  suffices h : f 0 < f x by simpa [f] using h
  apply increase (g := fun t => 4/3*sin t*(sin t-t*cos t)) hx
  · intro t _
    unfold f
    convert ((hasDerivAt_id' t).fun_mul ((((hasDerivAt_sin t).fun_pow 2).const_mul
      (2/3:ℝ)).const_sub 1)).sub ((hasDerivAt_sin t).fun_mul (hasDerivAt_cos t)) using 1
    norm_num
    linarith [sin_sq_add_cos_sq t]
  · intro t ht
    exact mul_pos (mul_pos (by norm_num) (sin_pos_of_pos_of_lt_pi ht.1 (ht.2.trans_le hu)))
      (sinc_sign t ht.1 (ht.2.le.trans hu))

/-- The first cosine row and the alias variance rule out the endpoint.
L abbreviates 2s² A, m = cot θ, V and B the zeroth and second moments.
The equality case of Cauchy gives a single alias, excluded by strictness. -/
theorem firstRow (L m V H B c : ℝ) (hl : 0 < L) (hv : 0 < V)
    (hc : H = L*m) (ha : V = L*(1+m^2-c)) (hb : B ≤ L)
    (variance : H^2 ≤ V*B)
    (halias : H^2 = V*B → m*H ≠ V) : c < 1 := by
  by_contra! h
  have up : V*B ≤ V*L := mul_le_mul_of_nonneg_left hb hv.le
  have h2 : V ≤ L*m^2 := by nlinarith
  have h3 : V*L ≤ H^2 := by rw [hc]; nlinarith [mul_le_mul_of_nonneg_right h2 hl.le]
  have he := le_antisymm variance (up.trans h3)
  apply halias he
  apply mul_left_cancel₀ hl.ne'
  rw [hc] at h3 variance ⊢
  nlinarith

theorem lockScale (L m V H g b K : ℝ)
    (hc : H = L*m) (hgap : m*H < V)
    (ang : K*V*g = -b*H) (val : K*H*g = -b*L) (hl : 0 < L) : b = 0 := by
  have h : b*(L*V-H^2) = 0 := by
    linear_combination V * val - H * ang
  have hp : H^2 < L*V := by
    rw [hc] at hgap ⊢
    nlinarith [mul_lt_mul_of_pos_left hgap hl]
  exact (mul_eq_zero.mp h).resolve_right (sub_pos.mpr hp).ne'

/-- The tail reflection comparison once the weighted sine bound holds. -/
theorem reflectTail (N v R S A : ℝ) (hv : 0 < v) (hr : 0 ≤ R)
    (estimate : R+4*N*v-2*v*A ≤ S) (bound : A < 2*N) : 0 < S := by
  nlinarith [mul_lt_mul_of_pos_left bound hv]

theorem disk (D E A B : ℝ) (unit : D^2+B^2=1)
    (deriv : E^2=A^2*B^2) (ha : A^2 ≤ 1) : D^2+E^2 ≤ 1 := by
  nlinarith [mul_le_mul_of_nonneg_right ha (sq_nonneg B)]



#print axioms increase
#print axioms sinc_sign
#print axioms hyperbolic_start
#print axioms cut_sign
#print axioms weight_sign
#print axioms dsinh
#print axioms dcosh
#print axioms positiveSinh
#print axioms firstRow
#print axioms lockScale
#print axioms reflectTail
#print axioms disk
end ChebJump
