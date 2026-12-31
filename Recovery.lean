import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace Recovery
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

theorem dispersion (s : Finset ι) (w d g : ι → ℝ)
    (c a bound : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (ht : ∑ i ∈ s, w i = 1)
    (h : ∀ i ∈ s, c*(a*d i + (d i)^2) ≤ g i)
    (hc : 0 ≤ c) (hb : ∑ i ∈ s, w i*g i ≤ bound) :
    c*(a*(∑ i ∈ s, w i*d i)+(∑ i ∈ s, w i*d i)^2) ≤ bound := by
  let m := ∑ i ∈ s, w i*d i
  have t : ∑ i ∈ s, w i*(c*((a+2*m)*d i-m^2)) ≤ ∑ i ∈ s, w i*g i := by
    apply Finset.sum_le_sum
    intro i hi
    apply mul_le_mul_of_nonneg_left _ (hw i hi)
    nlinarith [h i hi, mul_nonneg hc (sq_nonneg (d i-m))]
  have e : ∑ i ∈ s, w i*(c*((a+2*m)*d i-m^2)) =
      c*((a+2*m)*(∑ i ∈ s, w i*d i)-m^2*(∑ i ∈ s, w i)) := by
    rw [Finset.mul_sum _ _ (a+2*m), Finset.mul_sum _ _ (m^2),
      ← Finset.sum_sub_distrib, Finset.mul_sum _ _ c]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [e, ht] at t
  change c*(a*m+m^2) ≤ bound
  change c*((a+2*m)*m-m^2*1) ≤ _ at t
  linarith

theorem inverse (d a g t c : ℝ) (hd : 0 < d)
    (hl : c*d^2*(a+d^2) ≤ g) (hu : g ≤ d*t) :
    c*d*(a+d^2) ≤ t := by
  apply le_of_mul_le_mul_left _ hd
  linarith

theorem fold (e u : ℝ) (he : 0 < e) (hr : 1 < e)
    (hg : e*(1-u)+u/e=1) :
    (1+e)*u=e := by
  have h : (e-1)*((1+e)*u-e) = 0 := by
    have h1 := congrArg (fun x : ℝ => x*e) hg
    rw [add_mul,div_mul_cancel₀ _ he.ne'] at h1
    linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left (by linarith))

theorem same_kernel (e u : ℝ) (he : 0 < e)
    (h : (1+e)*u=e) : e*(1-u)=u ∧ u/e=1-u := by
  constructor
  · linarith
  rw [div_eq_iff he.ne']
  linarith

theorem kernel_slope (h b g : ℝ) (h0 : 1+h*b ≠ 0) (hg : 1+g ≠ 0)
    (e : 1/(1+h*b)=(1+g)/2) :
    h*b=(1-g)/(1+g) := by
  rw [div_eq_div_iff h0 (by norm_num)] at e
  rw [eq_div_iff hg]
  linarith

theorem high_power (k m y s t w z l : ℝ)
    (hm : m=2*(1+y+k*w)) (ht : t=2*w*s+z) :
    m*s-(l-k)*z = 2*(1+y)*s+k*t-l*z := by
  rw [hm,ht]
  ring



#print axioms dispersion
#print axioms inverse
#print axioms fold
#print axioms same_kernel
#print axioms kernel_slope
#print axioms high_power
end Recovery
