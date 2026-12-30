import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Scalar parts of the nonattainment proof. Series, integration and the
existence of a summable optimal dual are outside this module. -/
noncomputable section
namespace SharpGap

theorem pair_identity (u b U B c s : ℝ) :
    (u*(1-((1-U)*c-B*s))+b*((1-U)*s+B*c) +
     (u*(1-((1-U)*c+B*s))+b*(-(1-U)*s+B*c)))/2 =
    1-(1-u)*(1-c)-(1-(u*U+b*B))*c := by
  ring

theorem disk_gap {u b U B : ℝ} (h : u^2+b^2 ≤ 1) (g : U^2+B^2 ≤ 1) :
    (u-U)^2+(b-B)^2 ≤ 2*(1-(u*U+b*B)) := by
  nlinarith

theorem translated_upper {G y e c D t H P : ℝ}
    (hd : 0 ≤ D) (hc : c ≤ 1) (he : y-G ≤ e)
    (ht : 2*(1-c) ≤ t^2) (hg' : G ≤ 1)
    (hy : y ≤ G) (hp : 0 ≤ P)
    (h : (H+P)/2 = G-y*c-D-e) :
    H ≤ t^2 + 4*(G-y) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hy) (sub_nonneg.mpr hc),
    mul_nonneg (sub_nonneg.mpr hg') (sub_nonneg.mpr hc)]

theorem odd_estimate {G t D w : ℝ}
    (hg : 0 ≤ G) (hg' : 2*G^2 ≤ (91/100:ℝ)^2) (ht : 0 ≤ t)
    (hD : 2*D ≤ G*t^2) (hw : w^2 ≤ 4*G*D) :
    w ≤ 91/100*t := by
  have hh : w^2 ≤ (91/100*t)^2 := by
    nlinarith [mul_le_mul_of_nonneg_left hD hg,
      mul_le_mul_of_nonneg_right hg' (sq_nonneg t)]
  nlinarith

theorem left_barrier {t S w A : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 3/8)
    (hS : t-t^3/6 ≤ S) (hw : w ≤ 91/100*t) (hA : 0 ≤ A) :
    t/16 ≤ A + S - w := by
  have h2 : t^2 ≤ (3/8:ℝ)^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right h2 ht]

theorem origin_gap {p δ : ℝ} (hp : 0 ≤ p) (h1 : p ≤ 1)
    (h : ∀ t : ℝ, 0 ≤ t → t ≤ 3/8 → p*t/16 ≤ t^2+4*δ) :
    p^2 ≤ 4096*δ := by
  nlinarith [h (p/32) (by linarith) (by linarith)]

theorem dimension_gap {n p y G : ℝ} (hn : 1 ≤ n) (hg : 1/2 ≤ G)
    (hy : y ≤ n*p) (hp : p^2 ≤ 4096*(G-y)) :
    1 ≤ 65536*n^2*(G-y) := by
  by_cases h : 1/4 ≤ y
  · have hh : (1/4:ℝ)^2 ≤ (n*p)^2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left hp (sq_nonneg n)]
  · have h1 : 1 ≤ n^2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left (show 1/4 ≤ G-y by linarith) (sq_nonneg n)]



#print axioms pair_identity
#print axioms disk_gap
#print axioms translated_upper
#print axioms odd_estimate
#print axioms left_barrier
#print axioms origin_gap
#print axioms dimension_gap
end SharpGap
