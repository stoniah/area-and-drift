import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace Interlace
open Real Finset
set_option maxHeartbeats 320000
variable {ι : Type*}

/-- Divided differences for the signed Cauchy transform. Use the conjugate
of the second zero for w. -/
theorem kernel (s : Finset ι) (h a : ι → ℂ) (z w : ℂ)
    (hz : ∀ i ∈ s, z ≠ a i) (hw : ∀ i ∈ s, w ≠ a i) :
    (w-z) * ∑ i ∈ s, h i / ((z-a i)*(w-a i)) =
      (∑ i ∈ s, h i / (z-a i)) - ∑ i ∈ s, h i / (w-a i) := by
  rw [mul_sum, ← sum_sub_distrib]
  refine sum_congr rfl ?_
  intro i hi
  rw [div_sub_div _ _ (sub_ne_zero.mpr (hz i hi)) (sub_ne_zero.mpr (hw i hi)),
      ← mul_div_assoc]
  congr 1
  ring

def trf (s : Finset ι) (h a : ι → ℝ) (t : ℝ) (j : ℕ) :=
  ∑ i ∈ s, (h i * a i ^ j) * t / (t + a i)

theorem division (s : Finset ι) (h a : ι → ℝ) (t : ℝ) (j : ℕ)
    (hden : ∀ i ∈ s, t + a i ≠ 0) :
    trf s h a t (j+1) + t * trf s h a t j = t * ∑ i ∈ s, h i * a i ^ j := by
  unfold trf
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  refine sum_congr rfl ?_
  intro i hi
  rw [← mul_div_assoc, ← add_div, div_eq_iff (hden i hi), pow_succ]
  ring

theorem cancelled (s : Finset ι) (h a : ι → ℝ) (t : ℝ) (j : ℕ)
    (hden : ∀ i ∈ s, t + a i ≠ 0)
    (hm : ∀ l < j, (∑ i ∈ s, h i * a i ^ l) = 0) :
    trf s h a t j = (-t)^j * trf s h a t 0 := by
  induction j with
  | zero => simp
  | succ j ih =>
    have hv := division s h a t j hden
    rw [hm j (Nat.lt_succ_self _), ih (fun l hl => hm l (Nat.lt_succ_of_lt hl))] at hv
    rw [pow_succ]
    linarith

theorem negativeIndex (s : Finset ι) (h v : ι → ℝ)
    (hc : ∀ i ∈ s, h i < 0 → v i = 0)
    (hv : (∑ i ∈ s, h i * v i ^ 2) ≤ 0) :
    ∀ i ∈ s, 0 < h i → v i = 0 := by
  have hp : ∀ i ∈ s, 0 ≤ h i * v i ^ 2 := by
    intro i hi
    rcases lt_or_ge (h i) 0 with hn|hn
    · simp [hc i hi hn]
    · exact mul_nonneg hn (sq_nonneg _)
  intro i hi hh
  have he := (single_le_sum hp hi).trans hv
  by_contra ht
  exact (not_lt.mpr he) (mul_pos hh (sq_pos_of_ne_zero ht))

/-- Three phases. The coefficients are chosen to give equality on the
reference arc. This inequality is linear in all three cosines. -/
theorem threePhase (x y a b : ℝ) :
    0 ≤ sin a ^ 2 + sin b ^ 2 + sin (a+b) ^ 2
       - 2 * sin b * sin (a+b) * cos x - 2 * sin a * sin (a+b) * cos y
       + 2 * sin a * sin b * cos (x+y) := by
  rw [cos_add]
  have h := sq_nonneg (sin b * cos x + sin a * cos y - sin (a+b))
  have g := sq_nonneg (sin b * sin x - sin a * sin y)
  nlinarith only [h, g, congrArg (fun t => sin b ^ 2 * t) (sin_sq_add_cos_sq x),
    congrArg (fun t => sin a ^ 2 * t) (sin_sq_add_cos_sq y)]

theorem touch (a b : ℝ) :
    sin a ^ 2 + sin b ^ 2 + sin (a+b) ^ 2
       - 2 * sin b * sin (a+b) * cos a - 2 * sin a * sin (a+b) * cos b
       + 2 * sin a * sin b * cos (a+b) = 0 := by
  rw [cos_add, sin_add]
  nlinarith only [congrArg (fun t => sin b ^ 2 * t) (sin_sq_add_cos_sq a),
    congrArg (fun t => sin a ^ 2 * t) (sin_sq_add_cos_sq b)]

def meanCos (s : Finset ι) (w x : ι → ℝ) :=
  ∑ i ∈ s, w i * cos (x i)

theorem angleStep (s : Finset ι) (w x y : ι → ℝ) (a b : ℝ)
    (wn : ∀ i ∈ s, 0 ≤ w i) (wt : ∑ i ∈ s, w i = 1)
    (sa : 0 < sin a) (sb : 0 < sin b) (sc : 0 ≤ sin (a+b))
    (ha : cos a ≤ meanCos s w x) (hb : cos b ≤ meanCos s w y) :
    cos (a+b) ≤ meanCos s w (fun i => x i + y i) := by
  have bound : 0 ≤ sin a ^ 2 + sin b ^ 2 + sin (a+b) ^ 2
      - 2 * sin b * sin (a+b) * meanCos s w x - 2 * sin a * sin (a+b) * meanCos s w y
      + 2 * sin a * sin b * meanCos s w (fun i => x i + y i) := by
    let d := sin a ^ 2 + sin b ^ 2 + sin (a+b) ^ 2
    have e : d = ∑ i ∈ s, w i * d := by rw [← sum_mul, wt, one_mul]
    change 0 ≤ d - _ - _ + _
    rw [e]
    unfold meanCos
    rw [mul_sum, mul_sum, mul_sum, ← sum_sub_distrib, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_nonneg
    intro i hi
    dsimp [d]
    nlinarith only [mul_nonneg (wn i hi) (threePhase (x i) (y i) a b)]
  apply le_of_mul_le_mul_left _ (show 0 < 2 * sin a * sin b by positivity)
  linarith only [bound, touch a b,
    mul_le_mul_of_nonneg_left ha (show 0 ≤ 2 * sin b * sin (a+b) by positivity),
    mul_le_mul_of_nonneg_left hb (show 0 ≤ 2 * sin a * sin (a+b) by positivity)]

theorem propagation (s : Finset ι) (w x : ι → ℝ) (a : ℝ)
    (wn : ∀ i ∈ s, 0 ≤ w i) (wt : ∑ i ∈ s, w i = 1)
    (pa : 0 < a) (ha : cos a ≤ meanCos s w x)
    (m : ℕ) (hm : (m:ℝ) * a < π) :
    cos ((m:ℝ) * a) ≤ meanCos s w (fun i => (m:ℝ) * x i) := by
  induction m with
  | zero => simp [meanCos, wt]
  | succ m ih =>
    cases m with
    | zero => simpa using ha
    | succ k =>
      have hp : (0:ℝ) < (k.succ:ℝ) * a := by positivity
      rw [Nat.cast_succ, add_mul, one_mul] at hm
      have il := ih (by linarith)
      have sa := sin_pos_of_pos_of_lt_pi hp (by linarith)
      have sb := sin_pos_of_pos_of_lt_pi pa (by linarith)
      have sc := sin_pos_of_pos_of_lt_pi (add_pos hp pa) hm
      have H := angleStep s w (fun i => (k.succ:ℝ) * x i) x ((k.succ:ℝ)*a) a wn wt sa sb sc.le il ha
      simpa only [Nat.cast_succ, add_mul, one_mul] using H



#print axioms kernel
#print axioms division
#print axioms cancelled
#print axioms negativeIndex
#print axioms threePhase
#print axioms touch
#print axioms angleStep
#print axioms propagation
end Interlace
