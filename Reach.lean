import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace Reach
open Finset
set_option maxHeartbeats 480000
variable {ι : Type*}

theorem force_eighth (b7 b8 f7 f8 : ℝ)
    (h7 : 13/100 < b7) (h8 : 13/100 < b8) (hz : b7=f7)
    (hd : |f8-f7| ≤ 142/1000) :
    118/1000 < b8+f8 := by
  linarith [(abs_le.mp hd).1]

theorem finite_difference (c d x e h : ℝ)
    (hh : 0 < h) (he : |c-h*x| ≤ e) (hf : |d+h*x| ≤ e)
    (hc : c ≤ 1/1000000000) (hd : d ≤ 1/1000000000) :
    |x| ≤ (1/1000000000 + e)/h := by
  rw [le_div_iff₀ hh,← abs_of_pos hh,← abs_mul]
  have hp := (abs_le.mp he).1
  have hm := (abs_le.mp hf).1
  apply abs_le.mpr
  constructor <;> linarith

theorem derivative_size (D : ℝ)
    (h : |D| ≤ (1/1000000000 + (20*(1/20000)^2+2/100000000))/(1/20000)) :
    |D| ≤ 15/10000 := by
  linarith

theorem first_contact (a b x y : ℝ)
    (ha : 77/100 ≤ a) (hb : |b| ≤ 64/100)
    (h : |a*x+b*y| ≤ 15/10000) (hy : |y| ≤ 15/10000) :
    |x| ≤ 33/10000 := by
  have hd : |b*y| ≤ (64/100)*(15/10000) := by
    rw [abs_mul]
    exact mul_le_mul hb hy (abs_nonneg _) (by norm_num)
  have he := abs_add_le (a*x+b*y) (-(b*y))
  rw [add_neg_cancel_right, abs_neg, abs_mul, abs_of_pos (show 0<a by linarith)] at he
  nlinarith [abs_nonneg x]

theorem lower_estimate (δ p E A : ℝ)
    (hd : δ ≤ 1/1000000000000) (hp : p ≤ 1/100000000)
    (ha : 25/1000 - 24*(45/1000000) ≤ A)
    (he : A - 11/1000 - 24*p - 420*2500*δ ≤ E) :
    12/1000 < E := by
  linarith

theorem upper_estimate (E : ℝ)
    (he : E ≤ (28/100)*(15/10000)+(38/100)*(33/10000)+
        (27/10)*(15/10000)) : E < 6/1000 := by
  linarith



#print axioms force_eighth
#print axioms finite_difference
#print axioms derivative_size
#print axioms first_contact
#print axioms lower_estimate
#print axioms upper_estimate
end Reach
