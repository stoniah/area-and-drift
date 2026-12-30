import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Scalar certificate excluding a consecutive pair in a translated limit.
Fourier analysis and the numerical enclosure supplying these hypotheses
are proved separately. The pi bounds are explicit hypotheses. -/
noncomputable section
namespace UniqueLaw
open Finset
set_option maxHeartbeats 3200000

theorem c_range {γ c : ℝ} (h₁ : 63343/100000 ≤ γ) (h₂ : γ ≤ 63374/100000)
    (hu : c ≤ 1) (h : (1-c)^2+γ^2=1) :
    2261/10000 ≤ c ∧ c ≤ 2265/10000 := by
  constructor <;> nlinarith

theorem b_range {γ p b : ℝ} (h₁ : 63343/100000 ≤ γ) (h₂ : 314159/100000 ≤ p)
    (hb : b^2 ≤ 3/2*(2-p*γ)) : b ≤ 123/1000 := by
  have hh := mul_le_mul h₂ h₁ (by norm_num) (by linarith)
  nlinarith

theorem mass_range {γ c p M q : ℝ} (h₁ : 63343/100000 ≤ γ) (h₂ : γ ≤ 63374/100000)
    (hp : p ≤ 31416/10000) (hc : 2261/10000 ≤ c) (hu : c ≤ 2265/10000)
    (hm : 0 ≤ M) (hq : 0 ≤ q) (h : q*(1-c) = p*M)
    (hw : c^2 ≤ 2*γ*(γ-M)) : q ≤ 2411/1000 := by
  have he : 0 ≤ γ-M := by
    by_contra! hneg
    nlinarith [mul_neg_of_pos_of_neg (show 0 < γ by linarith) hneg]
  have hM : M ≤ 63374/100000 - (2261/10000)^2/(2*(63374/100000)) := by
    nlinarith [mul_le_mul_of_nonneg_right h₂ he]
  nlinarith [mul_le_mul_of_nonneg_right hp hm, mul_le_mul_of_nonneg_left hu hq]

theorem third_moment {c d G p b : ℝ}
    (h : 8*(c/3-d/5-(G/4-c-d)/21) ≤ p*b) :
    5/2*c-5/64*G-105/128*(p*b) ≤ d := by linarith

theorem paired {c d s G q : ℝ} (hc : 0 ≤ c) (hd : d ≤ 1)
    (hs : s ≤ 2) (hq : 0 < q)
    (h : 2*(2*G-q)*(1+c) ≤ q*(c*(1+c-d)*s+2*(G-1-2*c))) :
    (2*(1+c)/q-1)*G - c^2 + c*d ≤ 0 := by
  have hn := mul_nonneg hc (show 0 ≤ 1+c-d by linarith)
  have he := mul_le_mul_of_nonneg_left hs (mul_nonneg hq.le hn)
  field_simp
  nlinarith

theorem impossible {c d G q p b s : ℝ} (hc : 2261/10000 ≤ c)
    (hu : c ≤ 2265/10000) (hd : d ≤ 1) (hs : s ≤ 2)
    (hq : 0 < q) (hq' : q ≤ 2411/1000) (hG : 0 < G) (hg : G ≤ q)
    (hp : 0 ≤ p) (hp' : p ≤ 31416/10000) (hb : b ≤ 123/1000)
    (h3 : 8*(c/3-d/5-(G/4-c-d)/21) ≤ p*b)
    (h : 2*(2*G-q)*(1+c) ≤ q*(c*(1+c-d)*s+2*(G-1-2*c))) : False := by
  have he := paired (by linarith : 0 ≤ c) hd hs hq h
  have h1 : -(7/10000:ℝ) ≤ 2*(1+c)/q-1-5*c/64 := by
    have hmul : (1 + 5*c/64 - 7/10000)*q ≤ 2*(1+c) := by
      nlinarith [mul_le_mul_of_nonneg_left hu hq.le]
    linarith [(le_div_iff₀ hq).mpr hmul]
  have h2 : (22/1000:ℝ) ≤ 3/2*c-105/128*(p*b) := by
    nlinarith [mul_le_mul_of_nonneg_left hb hp]
  have h4 := mul_le_mul_of_nonneg_left (third_moment h3) (by linarith : 0 ≤ c)
  nlinarith only [he, h4, hc, hq', hg, mul_le_mul_of_nonneg_right h1 hG.le,
    mul_le_mul_of_nonneg_left h2 (by linarith : 0 ≤ c)]



#print axioms c_range
#print axioms b_range
#print axioms mass_range
#print axioms third_moment
#print axioms paired
#print axioms impossible
end UniqueLaw
