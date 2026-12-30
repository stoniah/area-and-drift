import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace EdgePhase
set_option maxHeartbeats 3600000

def cost (p b t : ℝ) : ℝ := (p*(1-p)*t^2-2*(1-p)*b*t-b^2)/2

def value (p u : ℝ) : ℝ := ((1-p)*u^2-(max (u-p/2) 0)^2)/2

def tangent (p u : ℝ) : ℝ := (1-p)*u-max (u-p/2) 0

theorem offset (p b t s : ℝ) :
    cost p b t - s*b = cost p (b+s*p) (t+s)+p*s^2/2 := by
  unfold cost
  ring

theorem normalized (p b t : ℝ) :
    2*p*cost p b t = (1-p)*(p*t-b)^2-b^2 := by
  unfold cost
  ring

theorem integer_offset (n : ℤ) : 0 ≤ (n:ℝ)*((n:ℝ)-1) := by
  rcases le_or_gt n 0 with h|h
  · have hn : (n:ℝ) ≤ 0 := by exact_mod_cast h
    exact mul_nonneg_of_nonpos_of_nonpos hn (by linarith)
  · have hn : (1:ℝ) ≤ n := by exact_mod_cast (show 1 ≤ n by omega)
    exact mul_nonneg (by linarith) (by linarith)

theorem realize {p u : ℝ} (hp : 0 < p) (hq : p < 1)
    (hu : 0 ≤ u) (n : ℤ) :
    value p u ≤ cost p (tangent p u) ((n:ℝ)-u) := by
  unfold value cost tangent
  have hn := integer_offset n
  rcases le_total u (p/2) with h|h
  · rw [max_eq_right (by linarith : u-p/2 ≤ 0)]
    have a : 0 ≤ p*(n:ℝ)^2-2*u*n := by
      rcases le_total (n:ℝ) 0 with i|i
      · nlinarith [mul_nonneg hp.le (sq_nonneg (n:ℝ)), mul_nonpos_of_nonneg_of_nonpos hu i]
      · linarith [mul_nonneg hp.le hn, mul_nonneg (show 0 ≤ p-2*u by linarith) i]
    linarith [mul_nonneg (show 0 ≤ 1-p by linarith) a]
  · rw [max_eq_left (by linarith : 0 ≤ u-p/2)]
    linarith [mul_nonneg (mul_nonneg hp.le (show 0 ≤ 1-p by linarith)) hn]

theorem optimal {p u : ℝ} (_hp : 0 < p) (hq : p < 1)
    (_hu : 0 ≤ u) (hv : u ≤ 1/2) (b : ℝ) :
    ∃ n : ℤ, cost p b ((n:ℝ)-u) ≤ value p u := by
  rcases le_total u (p/2) with h|h
  · refine ⟨0,?_⟩
    unfold cost value
    rw [max_eq_right (by linarith : u-p/2 ≤ 0), Int.cast_zero]
    linarith [sq_nonneg (b-(1-p)*u)]
  · have hx : 0 ≤ u-p/2 := by linarith
    rcases le_total b (p*(1/2-u)) with e|e
    · refine ⟨0,?_⟩
      unfold cost value
      rw [max_eq_left hx, Int.cast_zero]
      linarith [sq_nonneg (b-p*(1/2-u)),mul_nonneg (sub_nonneg.mpr e) hx]
    · refine ⟨1,?_⟩
      unfold cost value
      rw [max_eq_left hx,Int.cast_one]
      linarith [sq_nonneg (b-p*(1/2-u)),mul_nonneg (sub_nonneg.mpr e)
        (show 0 ≤ 1-p/2-u by linarith)]

theorem saddle {p u : ℝ} (hp : 0 < p) (hq : p < 1)
    (hu : 0 ≤ u) (hv : u ≤ 1/2) :
    IsGreatest {a : ℝ | ∃ b : ℝ, ∀ n : ℤ, a ≤ cost p b ((n:ℝ)-u)} (value p u) := by
  constructor
  · exact ⟨tangent p u, realize hp hq hu⟩
  · intro a ha
    obtain ⟨b,h⟩ := ha
    obtain ⟨n,k⟩ := optimal hp hq hu hv b
    exact (h n).trans k

theorem second_order (p b t A : ℝ) :
    2*A+2*b*t-p*t^2+(b-p*t)^2=2*(A-cost p b t) := by
  unfold cost
  ring

theorem high_frequency (c h v r : ℝ) (hc : 0 < c) :
    -c*r^2/2 + h*v*r ≤ h^2*v^2/(2*c) := by
  apply (le_div_iff₀ (by positivity : 0 < 2*c)).2
  linarith [sq_nonneg (c*r-h*v)]

#print axioms offset
#print axioms normalized
#print axioms integer_offset
#print axioms realize
#print axioms optimal
#print axioms saddle
#print axioms second_order
#print axioms high_frequency
end EdgePhase
