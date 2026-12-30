import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

noncomputable section
namespace Chord
open Finset
set_option maxHeartbeats 3200000
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- Paired shifts by u and -u give a global minorant of the convolution. -/
theorem shift (x u : ℝ) :
    2 * Real.cos u * Real.sin x ≤ |Real.sin (x-u)|+|Real.sin (x+u)| := by
  refine le_trans ?_ (add_le_add (le_abs_self _) (le_abs_self _))
  rw [Real.sin_sub, Real.sin_add]
  exact le_of_eq (by ring)

theorem shift_strict (x u : ℝ) (hx : 0 ≤ x) (hu : x < u) (hp : u < Real.pi) :
    2 * Real.cos u * Real.sin x < |Real.sin (x-u)|+|Real.sin (x+u)| := by
  have hn : Real.sin (x-u) < 0 := Real.sin_neg_of_neg_of_neg_pi_lt
    (by linarith) (by linarith)
  rw [abs_of_neg hn]
  linarith [le_abs_self (Real.sin (x+u)), Real.sin_add x u, Real.sin_sub x u]

/-- Linear programming duality step for a finite set of frequencies. -/
theorem majorant (prob f h : ι → ℝ) (atom : ι → ℝ)
    (s c : κ → ℝ) (C D a mean : ℝ)
    (hp : ∀ i, 0 ≤ prob i) (hs : ∀ j, 0 ≤ s j) (hc : ∀ j, 0 ≤ c j)
    (hD : 0 < D)
    (hl : ∀ i, C * f i + D * atom i ≤ h i)
    (ha : a ≤ ∑ i, prob i * atom i)
    (hF : ∑ i, prob i * h i = mean - ∑ j, s j*c j) :
    C * (∑ i, prob i*f i) + D*a ≤ mean ∧
    (C * (∑ i, prob i*f i) + D*a = mean →
      (∑ i, prob i*atom i) = a ∧ ∀ j, s j*c j = 0) := by
  have h1 := sum_le_sum (s:=univ) (fun i _ =>
    mul_le_mul_of_nonneg_left (hl i) (hp i))
  simp only [mul_add, mul_left_comm (prob _) C, mul_left_comm (prob _) D,
    sum_add_distrib, ← mul_sum] at h1
  have h2 : 0 ≤ ∑ j, s j*c j := sum_nonneg (fun j _ => mul_nonneg (hs j) (hc j))
  have h3 := mul_le_mul_of_nonneg_left ha hD.le
  constructor
  · linarith
  intro he
  constructor
  · apply le_antisymm _ ha
    apply le_of_mul_le_mul_left _ hD
    linarith
  intro j
  have h4 : s j*c j ≤ ∑ k, s k*c k := single_le_sum (f:=fun k => s k*c k)
    (fun k _ => mul_nonneg (hs k) (hc k)) (mem_univ j)
  exact le_antisymm (by linarith) (mul_nonneg (hs j) (hc j))

theorem odd_disk {M y b : ℝ} (hb : |b| ≤ y) (h : M^2+y^2 ≤ 1) :
    M^2+b^2 ≤ 1 := by
  nlinarith [sq_abs b,abs_nonneg b]

theorem active_even {b : ℝ} (h : (1:ℝ)^2+b^2 ≤ 1) : b=0 := by
  nlinarith

theorem convolution (w u : κ → ℝ) (hw : ∀ i, 0 ≤ w i) (x : ℝ) :
    2 * (∑ i, w i*Real.cos (u i))*Real.sin x ≤
    ∑ i, w i*(|Real.sin (x-u i)|+|Real.sin (x+u i)|) := by
  rw [mul_sum, sum_mul]
  refine sum_le_sum (fun i _ => ?_)
  exact le_trans (le_of_eq (by ring))
    (mul_le_mul_of_nonneg_left (shift x (u i)) (hw i))

/-- Once a measure has the required support and prescribed atom,
    a supporting slope follows from the convolution coefficient. -/
theorem corner {Y a F C₁ C₂ p₁ p₂ : ℝ} (ha : 0 < a) (hf : 0 < F)
    (hc : 0 < C₂) (hlt : C₂ < C₁)
    (h₁ : C₁*(Y-a*p₁)=F) (h₂ : C₂*(Y-a*p₂)=F) :
    p₂ < p₁ := by
  have hp : 0 < Y-a*p₂ := pos_of_mul_pos_right (h₂.symm ▸ hf) hc.le
  have hm := mul_lt_mul_of_pos_right hlt hp
  have h : Y-a*p₁ < Y-a*p₂ :=
    lt_of_mul_lt_mul_left (by linarith) (hc.trans hlt).le
  exact lt_of_mul_lt_mul_left (show a*p₂ < a*p₁ by linarith) ha.le

theorem jump {Y a F C₁ C₂ p₁ p₂ : ℝ}
    (h₁ : C₁*(Y-a*p₁)=F) (h₂ : C₂*(Y-a*p₂)=F) :
    a*C₁*C₂*(p₁-p₂) = F*(C₁-C₂) := by
  calc
    _ = (C₂*(Y-a*p₂))*C₁ - (C₁*(Y-a*p₁))*C₂ := by ring
    _ = _ := by rw [h₁,h₂]; ring

#print axioms shift
#print axioms shift_strict
#print axioms majorant
#print axioms odd_disk
#print axioms active_even
#print axioms convolution
#print axioms corner
#print axioms jump
end Chord
