import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace SmallPower
set_option maxHeartbeats 1300000

theorem one_row (w Z m : ℝ) (hw : 0 < w) (hZ : 1 + w ≤ Z)
    (hm : Z - 1 ≤ Z * m) : w / (1 + w) ≤ m := by
  apply (div_le_iff₀ (by linarith : 0 < 1 + w)).2
  apply le_of_mul_le_mul_left _ (by linarith : 0 < Z)
  nlinarith [mul_le_mul_of_nonneg_right hm (by linarith : 0 ≤ 1 + w)]

theorem trace_bound (d c w m : ℝ) (hd : 2 ≤ d) (hc : 1 < c)
    (hw : 0 < w) (hm : w / (1+w) ≤ m)
    (h : (d+1)*(1+w) < c*w) :
    d+1 < (d-1)/c + (c-1/c)*m := by
  have hc' : 0 < c := by linarith
  have hc1 : 0 < c-1/c := sub_pos.mpr <| (div_lt_iff₀ hc').2 (by nlinarith)
  have he : d+1 < c * (w/(1+w)) := by
    rw [← mul_div_assoc]
    exact (lt_div_iff₀ (by linarith)).2 h
  have hsmall : w/(1+w) < 1 := (div_lt_iff₀ (by linarith)).2 (by linarith)
  have hp : (1/c) * (w/(1+w)) ≤ (d-1)/c := by
    rw [one_div, inv_mul_eq_div]
    exact div_le_div_of_nonneg_right (by linarith) hc'.le
  linarith [mul_le_mul_of_nonneg_left hm hc1.le]

theorem large_d (d w : ℝ) (hd : 4 ≤ d) (hw : 2 ≤ w) :
    (d+1)*(1+w) < (2*d)*w := by nlinarith

theorem finite_checks :
    13^50 * 200^51 < 500^50 * 3^50 * 4^24 ∧
    13^9 * 80^10 < 100^9 * 7^9 * 8^4 ∧
    22^5 * 192^6 < 100^5 * 31^5 * 32^2 ∧
    (4+1 : ℝ)*(1+13/500) < 200*(13/500) ∧
    (8+1 : ℝ)*(1+13/100) < 80*(13/100) ∧
    (32+1 : ℝ)*(1+22/100) < 192*(22/100) := by
  norm_num

theorem estimate (x C D B : ℝ)
    (hx : x ≤ 1/100) (hc : 99/100*(9/4) ≤ C)
    (hd : 99/100*(9/4) ≤ D) (hb : 99/100*(9/10) ≤ B)
    (hB : B ≤ x + (9/10)/(99/100)^2) :
    2 < C ∧ 4/5 ≤ B ∧ B < 1 ∧ 2/(4/5)-4/5 < D := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem finite_triple :
    100 * 18 * 9^50 < 4^50 * (8:ℕ)^24 := by decide +kernel

/-- Apply the interval theorem on the small and large slope intervals separately. -/
theorem crossing {x b : ℝ} (C B D : ℝ → ℝ)
    (h : b ≤ x) (h' : x ≤ 1)
    (hc : ContinuousOn C (Set.Icc b x)) (hd : ContinuousOn D (Set.Icc x 1))
    (h₁ : C b < 1) (h₂ : 2 < C x) (h₃ : 2 < D x) (h₄ : D 1 = 1)
    (hB : ∀ t ∈ Set.Icc b x, 4/5 ≤ B t ∧ B t < 1) :
    ∃ c ∈ Set.Icc b x, ∃ a ∈ Set.Icc x 1, C c = 2 ∧
      2 - (B c)^2 - B c * D a = 0 := by
  obtain ⟨c, hc', ec⟩ := intermediate_value_Icc h hc
    (show (2:ℝ) ∈ Set.Icc (C b) (C x) from ⟨by linarith,h₂.le⟩)
  obtain ⟨lo, hi⟩ := hB c hc'
  have pos : 0 < B c := by linarith
  have hr : 2/B c ≤ 2/(4/5) :=
    div_le_div_of_nonneg_left (by norm_num) (by norm_num) lo
  have hl : 1 ≤ 2/B c-B c := by
    rw [le_sub_iff_add_le, le_div_iff₀ pos]
    nlinarith
  obtain ⟨a,ha,ea⟩ := intermediate_value_Icc' h' hd
    (show 2/B c-B c ∈ Set.Icc (D 1) (D x) from ⟨by linarith, by linarith⟩)
  refine ⟨c,hc',a,ha,ec,?_⟩
  rw [ea]
  field_simp
  ring

theorem gain_bounds {s R z N Z : ℝ} (hs : 0 < s) (hR : 0 < R)
    (hz' : z ≤ 1/100) (hZ : 1 ≤ Z) (hZ' : Z*(1-z) ≤ 1)
    (hN : R*s ≤ N) (hN' : N ≤ R*s/(99/100)^2) (h : N ≤ Z) :
    99/100*R ≤ s*(1-N/Z)+(N/Z)/s ∧
      s*(1-N/Z)+(N/Z)/s ≤ s+R/(99/100)^2 := by
  have pos : 0 < Z := by linarith
  have posN : 0 < N := by nlinarith
  have val : N/Z ≤ 1 := (div_le_iff₀ pos).2 (by linarith)
  have Zb : 99/100*Z ≤ 1 := by nlinarith
  have Nlo : 99/100*R*s ≤ N/Z := by
    apply (le_div_iff₀ pos).2
    nlinarith [mul_le_mul_of_nonneg_left Zb (show 0 ≤ R*s by positivity)]
  have Nhi : N/Z ≤ R*s/(99/100)^2 :=
    le_trans (div_le_self posN.le hZ) hN'
  constructor
  · have := (le_div_iff₀ hs).2 Nlo
    nlinarith
  · have hsmall : (N/Z)/s ≤ R/(99/100)^2 := by
      apply (div_le_iff₀ hs).2
      rw [div_mul_eq_mul_div]
      exact Nhi
    have hpos : 0 ≤ N/Z := by positivity
    nlinarith



#print axioms one_row
#print axioms trace_bound
#print axioms large_d
#print axioms finite_checks
#print axioms estimate
#print axioms finite_triple
#print axioms crossing
#print axioms gain_bounds
end SmallPower
