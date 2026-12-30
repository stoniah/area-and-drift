import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

noncomputable section
namespace PowerTriple
set_option maxHeartbeats 3200000

def gain (x u : ℝ) : ℝ := x*(1-u)+u/x

/-- The nonpivot scalar pair has rank one when its determinant is zero. -/
theorem determinant {a L v : ℝ} (ha : 0 < a) :
    (2-v)*(1+v) - (L+v/a)*(L+a*(1-v)) = 2-L^2-L*gain a v := by
  unfold gain
  field_simp
  ring

/-- Uniform inequalities used to find the special and ordinary roots,
    conditional on the occupancy estimates. -/
theorem thresholds {a b c u v : ℝ} (ha : 1 < a) (hc : 1 < c)
    (hu : 0 ≤ u) (hb : 1/2 ≤ b) (hb' : b < 1)
    (hu' : u ≤ 1/1000) (hv' : v ≤ 1/1000)
    (hp : 2 < gain c (1/1000)) (hq : 2/b-b < gain a (1/1000)) :
    b ≤ gain b u ∧ gain b u < 1 ∧ 2 < gain c u ∧ 2/b-b < gain a v := by
  have monotone_one (x z : ℝ) (hx : 1 < x) (hz : z ≤ 1/1000) :
      gain x (1/1000) ≤ gain x z := by
    have h : 0 < x := by linarith
    unfold gain
    field_simp
    nlinarith [mul_nonneg (show 0 ≤ x^2-1 by nlinarith) (sub_nonneg.mpr hz)]
  have h : 0 < b := by linarith
  refine ⟨?_, ?_, hp.trans_le (monotone_one _ _ hc hu'), hq.trans_le (monotone_one _ _ ha hv')⟩
  · unfold gain
    field_simp
    nlinarith [mul_nonneg (show 0 ≤ 1-b^2 by nlinarith) hu]
  · unfold gain
    field_simp
    nlinarith [mul_pos (sub_pos.mpr hb') (show 0 < b - (1+b)*u by nlinarith)]

theorem count_certificate :
    56^127 < 10*(55:ℕ)^127 ∧ 100*81*509^127 < 97*40*(512:ℕ)^127 ∧
    2000*97^1024 < (100:ℕ)^1024 ∧
    2000*10^1024*2^128 < (128:ℕ)^511 := by decide +kernel

theorem scalar_certificate :
    2 < gain (81/40) (1/1000) ∧ 2/(509/512)-(509/512) < gain (56/55) (1/1000) := by
  norm_num [gain]

/-- First choose the special slope, then the ordinary one. The second
    equation only uses the ordinary output at the chosen special slope. -/
theorem roots {c a b : ℝ} (C B A : ℝ → ℝ)
    (hc : 1 ≤ c) (ha : 1 ≤ a) (hb : 0 < b)
    (hC : ContinuousOn C (Set.Icc 1 c)) (hA : ContinuousOn A (Set.Icc 1 a))
    (hC₁ : C 1 = 1) (hA₁ : A 1 = 1)
    (hC₂ : 2 < C c) (hA₂ : 2/b-b < A a)
    (hB : ∀ x ∈ Set.Icc 1 c, b ≤ B x ∧ B x < 1) :
    ∃ x ∈ Set.Icc 1 c, ∃ y ∈ Set.Icc 1 a, C x = 2 ∧
      2 - (B x)^2 - B x * A y = 0 := by
  obtain ⟨x, hx, ex⟩ := intermediate_value_Icc hc hC
    (show (2:ℝ) ∈ Set.Icc (C 1) (C c) from ⟨by linarith,hC₂.le⟩)
  obtain ⟨lo, hi⟩ := hB x hx
  have pos := hb.trans_le lo
  have hr : 2/B x ≤ 2/b := div_le_div_of_nonneg_left (by norm_num) hb lo
  have hl : 1 ≤ 2/B x-B x := by
    rw [le_sub_iff_add_le, le_div_iff₀ pos]
    nlinarith
  obtain ⟨y,hy,ey⟩ := intermediate_value_Icc ha hA
    (show 2/B x-B x ∈ Set.Icc (A 1) (A a) from ⟨by linarith, by linarith⟩)
  refine ⟨x,hx,y,hy,ex,?_⟩
  rw [ey]
  field_simp
  ring

#print axioms determinant
#print axioms thresholds
#print axioms count_certificate
#print axioms scalar_certificate
#print axioms roots
end PowerTriple
