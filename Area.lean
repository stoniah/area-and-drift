import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Coordinate and scalar steps in the quadratic area criterion. -/
noncomputable section
namespace BivectorArea

theorem support_entry {d b c B C p q : ℝ} (hd : 0 < d)
    (hp : d*p = b*C-B*c) (hq : d*q = b*C-B*c) : p=q :=
  mul_left_cancel₀ hd.ne' (hp.trans hq.symm)

theorem shift_square {h l r : ℝ} (hl : 0 ≤ l) (hu : l ≤ h) (hr : r ≤ 0) :
    (l+r)^2 ≤ h^2+r^2 := by
  nlinarith [mul_nonpos_of_nonneg_of_nonpos hl hr]

theorem shift_nonneg {h r w : ℝ} (hh : 0 < h)
    (ha : r < 0 → w ≤ h^2+r^2) (hb : r < 0 → (h-r)^2 ≤ w) :
    0 ≤ r := by
  by_contra! hneg
  nlinarith [ha hneg,hb hneg,mul_neg_of_pos_of_neg hh hneg]

theorem failing_score {h W : ℝ} (hw : h < W) : 4*W*h < (W+h)^2 := by
  nlinarith [sq_pos_of_pos (sub_pos.mpr hw)]

theorem bs_factor (e z : ℝ) :
    e*(1+z)^2+(1-z)^2-(e+1) = z*((e+1)*z-2*(1-e)) := by ring

theorem bs_violation {e z : ℝ} (hz : 0 < z) (hu : (e+1)*z < 2*(1-e)) :
    e*(1+z)^2+(1-z)^2 < e+1 := by
  have hh := mul_neg_of_pos_of_neg hz (sub_neg.mpr hu)
  linarith [bs_factor e z]

theorem bs_threshold {e : ℝ} :
    max ((e+2)-e) (e-e) ≤ e+e ↔ 1 ≤ e := by
  rw [max_eq_left (by linarith : e-e ≤ (e+2)-e)]
  constructor <;> intro h <;> linarith

#print axioms support_entry
#print axioms shift_square
#print axioms shift_nonneg
#print axioms failing_score
#print axioms bs_factor
#print axioms bs_violation
#print axioms bs_threshold
end BivectorArea
