import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! Algebraic components of the grid and satellite arguments. -/
noncomputable section
namespace JumpLadder
open Real Finset
set_option maxHeartbeats 2600000

/-- Paired terms in the difference between signed first moment and the upper bound. -/
theorem pairedShift (x k : ℝ) (hk : 0 < k) (hx : k < x) :
    x * (1 / (k+x)^4 - 1 / (k-x)^4) < 0 := by
  have hp : 0 < x := by linarith
  have hl : 0 < (k-x)^2 := sq_pos_of_ne_zero (by linarith)
  have he : (k-x)^2 < (k+x)^2 := by nlinarith
  have hz : (k-x)^4 < (k+x)^4 := by nlinarith [mul_self_lt_mul_self hl.le he]
  exact mul_neg_of_pos_of_neg hp (sub_neg.mpr (one_div_lt_one_div_of_lt (by nlinarith [sq_pos_of_pos hl]) hz))

/-- The two positive coefficients after folding the Fourier series. -/
theorem twoAliases (k q S B : ℝ) (hq : 0 < q)
    (lo : (k-q)*S < B) (hi : B < k*S) :
    ∃ a b : ℝ, 0 < a ∧ 0 < b ∧ a+b=S ∧ k*a+(k-q)*b=B := by
  refine ⟨(B-(k-q)*S)/q,(k*S-B)/q,div_pos (by linarith) hq,div_pos (by linarith) hq, ?_, ?_⟩
  · rw [← add_div, div_eq_iff hq.ne']
    ring
  · rw [← mul_div_assoc, ← mul_div_assoc, ← add_div, div_eq_iff hq.ne']
    ring

/-- Kernel second differences generate the cosine moments. -/
theorem cosineMoments (a b : ℝ) :
    (1-cos (a+b))-2*(1-cos a)+(1-cos (a-b)) = 2*(1-cos b)*cos a := by
  rw [cos_add, cos_sub]
  ring

/-- The quartic dual is strict beyond the unit interval before the next period. -/
theorem strictFold (u : ℝ) (hl : 1 < u) (hh : u ≤ 2) :
    ((u-1)*(3-u))^2 < (u^2-1)^2 := by
  have h : 0 < (u-1)*(3-u) := mul_pos (by linarith) (by linarith)
  have e : (u-1)*(3-u) < u^2-1 := by nlinarith [sq_pos_of_pos (sub_pos.mpr hl)]
  exact pow_lt_pow_left₀ e h.le (by norm_num)

/-- Index zero here is Taylor degree one. The final hypothesis is the strict
partial sum estimate from the Basel series. The conclusion is the coefficient
of H multiplied by pi^4. -/
theorem quarticSigns (A B : ℕ → ℝ)
    (a : A 0 = 1) (b : B 0 = 0)
    (hA : ∀ n : ℕ, ((n:ℝ)+2)*(n+3/2)*A (n+1) = ((n:ℝ)+1)^2 * A n)
    (hB : ∀ n : ℕ, ((n:ℝ)+2)*(n+3/2)*B (n+1) = ((n:ℝ)+1)^2 * B n + 3*A n)
    (basel : ∀ n : ℕ, 6*(∑ k ∈ range n, 1/((k:ℝ)+1)^2) < π^2)
    (n : ℕ) : 16*B n - 8*π^2*A n < 0 := by
  have aux : ∀ j : ℕ, 0 < A j ∧ B j = 3*A j*(∑ k ∈ range j, 1/((k:ℝ)+1)^2) := by
    intro j
    induction j with
    | zero => simp [a,b]
    | succ i ih =>
      have hp : 0 < ((i:ℝ)+2)*(i+3/2) := by positivity
      have ha := hA i
      have hb := hB i
      constructor
      · apply pos_of_mul_pos_right _ hp.le
        rw [ha]
        exact mul_pos (by positivity) ih.1
      · apply mul_left_cancel₀ hp.ne'
        rw [hb, ih.2, sum_range_succ]
        rw [show ((i:ℝ)+2)*(i+3/2)*(3*A (i+1)*((∑ k ∈ range i, 1/((k:ℝ)+1)^2)+1/((i:ℝ)+1)^2)) =
            3*(((i:ℝ)+2)*(i+3/2)*A (i+1))*((∑ k ∈ range i, 1/((k:ℝ)+1)^2)+1/((i:ℝ)+1)^2) by ring, ha]
        have hr : ((i:ℝ)+1)^2*(1/((i:ℝ)+1)^2) = 1 := mul_one_div_cancel (by positivity)
        linear_combination -3*A i * hr
  rw [(aux n).2]
  nlinarith [mul_lt_mul_of_pos_right (basel n) (aux n).1]

/-- At the outer node, a tight curvature budget collapses every variance.
Here weight, mean and second moment use the positive signed-cosine factor
absorbed in the weight. -/
theorem collapse (n : ℕ) (w m z : Fin n → ℝ)
    (hw : ∀ k, 0 < w k) (var : ∀ k, (m k)^2 ≤ z k)
    (cap : (∑ k, w k * z k) ≤ ∑ k, w k * (m k)^2) :
    ∀ k, z k = (m k)^2 := by
  intro k
  by_contra h
  have hlt : (m k)^2 < z k := lt_of_le_of_ne (var k) (Ne.symm h)
  exact (not_lt.mpr cap) (sum_lt_sum (fun j _ => mul_le_mul_of_nonneg_left (var j) (hw j).le)
    ⟨k, mem_univ k, mul_lt_mul_of_pos_left hlt (hw k)⟩)

/-- The average third derivative at the two outer contacts cannot be zero
with a nonzero scale mismatch, once the alias variances have vanished. -/
theorem scaleLock (n : ℕ) (w t g : Fin n → ℝ) (s : ℝ)
    (hw : ∀ k, 0 < w k) (ht : ∃ k, t k ≠ 0)
    (angle : ∀ k, s^2*g k = s*(s-1)*t k)
    (third : ∑ k, w k*(t k)^3*g k = 0) (hs : 0 < s) : s = 1 := by
  obtain ⟨j,hj⟩ := ht
  have hp : 0 < ∑ k, w k*(t k)^4 := by
    apply sum_pos'
    · intro k _
      exact mul_nonneg (hw k).le (by positivity)
    · exact ⟨j,mem_univ j, mul_pos (hw j) (by positivity)⟩
  have hz : s*(s-1)*(∑ k, w k*(t k)^4) = s^2*(∑ k, w k*(t k)^3*g k) := by
    rw [mul_sum,mul_sum]
    apply sum_congr rfl
    intro i _
    linear_combination -w i*(t i)^3 * angle i
  rw [third,mul_zero] at hz
  exact sub_eq_zero.mp ((mul_eq_zero.mp ((mul_eq_zero.mp hz).resolve_right hp.ne')).resolve_left hs.ne')

/-- Secants bound the drop in slope at a point of a concave function.
a is the larger supporting slope, b the smaller one, the point is zero. -/
theorem cornerUpper (f : ℝ → ℝ) (a b t : ℝ) (ht : 0 < t)
    (left : f (-t) ≤ f 0 + a * (-t)) (right : f t ≤ f 0 + b*t) :
    a-b ≤ (2*f 0 - f (-t) - f t)/t := by
  rw [le_div_iff₀ ht]
  linarith

/-- Two lifts of the same coarse grid with opposite aliases.
x is the scaled difference from the nonmultiple terms, y the difference
of the high-frequency tests in the intercept, and N the weighted sum of
the positive multiples. No limiting or quadrature hypothesis is asserted. -/
theorem oppositeLifts (a b t z h P x y L N U V : ℝ)
    (ht : 0 < t) (hz : 0 < z) (hh : 0 < h)
    (hmatch : (a-b)*t*z + h^4*x + 2*h^3*P*z*N = 0)
    (levels : U-V = -(a-b)*L-y) :
    (U-V)/h^3 = (h*x+2*P*z*N)*L/(t*z)-y/h^3 := by
  rw [levels]
  have e : (h*x+2*P*z*N)*L/(t*z) = -(a-b)*L/h^3 := by
    rw [div_eq_div_iff (mul_pos ht hz).ne' (pow_pos hh 3).ne']
    linear_combination L * hmatch
  rw [e, sub_div]

/-- Fixed-base jump profiles grow away from rational points at a maximum. -/
theorem separation (a z₂ z₃ q : ℝ) (ha : 0 < a) (hz : 0 < z₂) (hq : 0 < q)
    (maximal : -8*z₂*a^2 + 8*z₃*a/q^3 ≤ 0) : z₃/(z₂*q^3) ≤ a := by
  apply (div_le_iff₀ (by positivity)).mpr
  rw [← le_neg_iff_add_nonpos_left] at maximal
  have E := (div_le_iff₀ (pow_pos hq 3)).mp maximal
  apply le_of_mul_le_mul_left _ (show 0 < 8*a by positivity)
  linarith



#print axioms pairedShift
#print axioms twoAliases
#print axioms cosineMoments
#print axioms strictFold
#print axioms quarticSigns
#print axioms collapse
#print axioms scaleLock
#print axioms cornerUpper
#print axioms oppositeLifts
#print axioms separation
end JumpLadder
