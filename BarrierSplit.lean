import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace BarrierSplit
open Finset
set_option maxHeartbeats 2600000

theorem dimensions (s : ℝ) (hs : s^2=55/9) :
    1+s^2 = (8/3:ℝ)^2 ∧ s^2 < 8 ∧ (1+(8/3:ℝ))/2 < 2 := by
  constructor
  · linarith
  constructor <;> linarith

theorem projectionForm (r u v : ℝ) (unit : r^2+u^2=1)
    (radius : v^2=r^2*u^2) : v^2 = r^2*(1-r^2) := by
  rw [radius, show u^2=1-r^2 by linarith]

theorem margin (p : ℝ) (hp : 3 < p) :
    (1-(1/((8/3)*p/8)))/2 > 0 := by
  have h : 1 < 8/3*p/8 := by linarith
  have u := (div_lt_iff₀ (show 0 < 8/3*p/8 by linarith)).mpr
    (show 1 < 1*(8/3*p/8) by linarith)
  linarith

theorem signedMeans (a b d : ℝ) (hs : a+b=0) (hd : a-b=d)
    (hp : 1<d) :
    (1/2)*(1/2)-1/(2*d)*a=0 ∧ (1/2)*(1/2)+1/(2*d)*b=0 := by
  have hd0 : 0 < d := by linarith
  rw [show (1/2:ℝ)*(1/2)=1/4 by norm_num]
  constructor
  · rw [div_mul_eq_mul_div (1:ℝ) (2*d) a, one_mul, sub_eq_zero, eq_div_iff (by positivity : 2*d ≠ 0)]
    linarith
  · rw [div_mul_eq_mul_div (1:ℝ) (2*d) b, one_mul, add_comm, ← eq_neg_iff_add_eq_zero,
        div_eq_iff (by positivity : 2*d ≠ 0)]
    linarith

theorem supportMargin (w z e : ℝ) (hw : e ≤ w) (hu : w ≤ 1-e) :
    e*|z| ≤ max z 0 - w*z := by
  by_cases h : 0 ≤ z
  · rw [abs_of_nonneg h, max_eq_left h]
    linarith [mul_le_mul_of_nonneg_right hu h]
  · have hh : z ≤ 0 := le_of_not_ge h
    rw [abs_of_nonpos hh, max_eq_right hh]
    linarith [mul_le_mul_of_nonpos_right hw hh]

theorem finiteSplit {ι : Type*} (s : Finset ι) (p w f : ι → ℝ)
    (one : ∑ i ∈ s, p i * w i * f i ≤ 0)
    (two : ∑ i ∈ s, p i * (1-w i) * f i ≤ 0) :
    ∑ i ∈ s, p i * f i ≤ 0 := by
  have hs := add_le_add one two
  rw [← sum_add_distrib, add_zero] at hs
  convert hs using 1
  apply sum_congr rfl
  intro i _
  ring

theorem symmetricBound (d s : ℝ) (hs : s^2 < 8) (sq : d^2 = 1+s^2) :
    (1+d)/2 < 2 := by nlinarith

theorem sixMean (p A : ℝ) (e : A*p = (p+3)/3) :
    (1-11/6*A+5/12*(1-A))*p = 2/3*p-9/4 := by
  linarith

theorem sixMix (p m : ℝ) (hp : 0 < p) (upper : p < 27/8)
    (value : m*p = 2/3*p-9/4) :
    0 < 8*p/27 ∧ 8*p/27 < 1 ∧ (8*p/27)*m+(1-8*p/27)*(2/3) = 0 := by
  exact ⟨by linarith, by linarith, by linarith⟩

theorem schurGap (a r m : ℝ) (ha : 0 < a) (hm : m ≤ r) :
    a*(11/6)+m < 2*a+r := by linarith

theorem strictMax {ι : Type*} (s : Finset ι) (w f : ι → ℝ) (M : ℝ)
    (pos : ∀ i ∈ s, 0 < w i) (total : ∑ i ∈ s, w i = 1)
    (bound : ∀ i ∈ s, f i ≤ M) (gap : ∃ i ∈ s, f i < M) :
    ∑ i ∈ s, w i * f i < M := by
  calc
    _ < ∑ i ∈ s, w i * M := by
      apply sum_lt_sum
      · intro i hi
        exact mul_le_mul_of_nonneg_left (bound i hi) (pos i hi).le
      · obtain ⟨i, hi, hlt⟩ := gap
        exact ⟨i, hi, mul_lt_mul_of_pos_left hlt (pos i hi)⟩
    _ = M := by rw [← sum_mul, total, one_mul]

theorem manyGroups {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p f : ι → ℝ) (w : ι → κ → ℝ)
    (total : ∀ i ∈ s, ∑ j ∈ t, w i j = 1)
    (bins : ∀ j ∈ t, ∑ i ∈ s, p i * w i j * f i ≤ 0) :
    ∑ i ∈ s, p i * f i ≤ 0 := by
  have h := Finset.sum_nonpos bins
  rw [sum_comm] at h
  convert h using 1
  apply sum_congr rfl
  intro i hi
  rw [← sum_mul, ← mul_sum, total i hi, mul_one]

#print axioms dimensions
#print axioms projectionForm
#print axioms margin
#print axioms signedMeans
#print axioms supportMargin
#print axioms finiteSplit
#print axioms symmetricBound
#print axioms sixMean
#print axioms sixMix
#print axioms schurGap
#print axioms strictMax
#print axioms manyGroups
end BarrierSplit
