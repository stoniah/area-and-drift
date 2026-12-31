import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace Angular
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

theorem harmonic_tail (p : ℝ) (c : ℕ → ℝ)
    (lo : 2 ≤ p) (hi : p ≤ 4) (h : c 0 ≥ 0)
    (step : ∀ j : ℕ, (2*(j:ℝ)+p+2)*c (j+1)=(2*(j:ℝ)-p)*c j) :
    ∀ n : ℕ, 0 ≤ c (n+2) := by
  have neg : c 1 ≤ 0 := by
    have e := step 0
    norm_num at e
    by_contra! h1
    nlinarith
  intro n
  induction n with
  | zero =>
    have e := step 1
    norm_num at e
    by_contra! h2
    nlinarith
  | succ n ih =>
    have e := step (n+2)
    push_cast at e
    have h' : (0:ℝ) ≤ n := Nat.cast_nonneg _
    by_contra! h3
    have h4 : 0 ≤ (2*((n:ℝ)+2)-p)*c (n+2) :=
      mul_nonneg (by linarith) ih
    have h5 : 0 < 2*((n:ℝ)+2)+p+2 := by linarith
    exact (not_lt.mpr h4) (e ▸ mul_neg_of_pos_of_neg h5 h3)

theorem mixed_partial (s : Finset ι) (w u v : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ w i) :
    2 * ∑ i ∈ s, w i * u i * v i ≤
      (∑ i ∈ s, w i * u i ^ 2) + ∑ i ∈ s, w i * v i ^ 2 := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  nlinarith [mul_nonneg (h i hi) (sq_nonneg (u i-v i))]

theorem mixed_limit (x y z : ℕ → ℝ) (m : ℝ)
    (bound : ∀ n, 2 * z n ≤ x n + y n)
    (h : ∀ ε : ℝ, 0 < ε → ∃ n, x n ≤ 1 + ε ∧ y n ≤ 1 + ε ∧ m ≤ z n + ε) :
    m ≤ 1 := by
  by_contra! hm
  obtain ⟨n,hx,hy,hz⟩ := h ((m-1)/4) (by linarith)
  linarith [bound n]

theorem clarkson_step (gap d mid p : ℝ)
    (p0 : 0 < p) (a : mid+d ≤ 1) (b : 1 - p*gap/2 ≤ mid) :
    2*d/p ≤ gap := by
  rw [div_le_iff₀ p0]
  linarith

theorem projection_gap (x y d : ℝ) (h : x+y ≤ 2-2*d)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hd : 0 ≤ d) :
    d ≤ 1 - x*y := by
  have h' : x+y ≤ 2 := by linarith
  nlinarith [sq_nonneg (x-y), mul_nonneg (show 0 ≤ x+y by linarith)
      (show 0 ≤ 2-(x+y) by linarith)]

def angularNum (v : ℝ) : ℝ :=
  -108394502517
    + 349211945144 * v^1
    + 378721320399 * v^2
    + 145248532312 * v^3
    + 27628603137 * v^4
    + 2804213416 * v^5
    + 145314981 * v^6
    + 3021128 * v^7

theorem obstruction (v : ℝ) (hv : 0 ≤ v) (hu : v ≤ 241195/1000000) :
    angularNum v < 0 := by
  have ep : angularNum (241195/1000000) < 0 := by norm_num [angularNum]
  apply lt_of_le_of_lt _ ep
  unfold angularNum
  linarith only [pow_le_pow_left₀ hv hu 1,
    pow_le_pow_left₀ hv hu 2,
    pow_le_pow_left₀ hv hu 3,
    pow_le_pow_left₀ hv hu 4,
    pow_le_pow_left₀ hv hu 5,
    pow_le_pow_left₀ hv hu 6,
    pow_le_pow_left₀ hv hu 7]

theorem uniform_mode (p c r : ℝ) :
    ((p-1)+p*c) * (p+r^2*c) - p*(-r*c)^2 =
    p*(p-1)+(p^2+r^2*(p-1))*c := by ring

theorem uniform_cubic (p : ℝ) :
    (p-1)*(p+2)*(p+4) + (p^2+16*(p-1))*(p-2) =
    2*p^3+19*p^2-46*p+24 := by ring

theorem higher_mode (p r : ℝ) (hp : 1 ≤ p) :
    (r+1)^2 * (2*r-p) < r^2*(2*r+p+2) := by
  nlinarith [mul_nonneg (show 0 ≤ p-1 by linarith) (sq_nonneg r),
    mul_nonneg (show 0 ≤ p-1 by linarith) (sq_nonneg (r+1))]



#print axioms harmonic_tail
#print axioms mixed_partial
#print axioms mixed_limit
#print axioms clarkson_step
#print axioms projection_gap
#print axioms obstruction
#print axioms uniform_mode
#print axioms uniform_cubic
#print axioms higher_mode
end Angular
