import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace DiskContacts
set_option maxHeartbeats 2600000

theorem mix_relaxed {x y u v d e c θ lam : ℝ} (hθ : 0 ≤ θ) (hθ' : θ ≤ 1)
    (left : u+c*d < x) (right : v+c*e < y) (hd : 0 < d) (he : 0 < e)
    (bound : θ*x+(1-θ)*y ≤ θ*u+(1-θ)*v + lam*(θ*d+(1-θ)*e)) :
    c < lam := by
  have pos : 0 < θ*d+(1-θ)*e := by
    rcases hθ.eq_or_lt with h|h
    · rw [← h]
      linarith
    · exact add_pos_of_pos_of_nonneg (by positivity) (mul_nonneg (by linarith) he.le)
  have w : θ*u+(1-θ)*v+c*(θ*d+(1-θ)*e) < θ*x+(1-θ)*y := by
    rcases hθ.eq_or_lt with h|h
    · rw [← h]
      linarith
    · nlinarith [mul_lt_mul_of_pos_left left h,
        mul_le_mul_of_nonneg_left right.le (sub_nonneg.mpr hθ')]
  exact lt_of_mul_lt_mul_right (show c*(θ*d+(1-θ)*e) < lam*(θ*d+(1-θ)*e) by linarith) pos.le

theorem stability (u b x y c lam deficit : ℝ) (hc : 0 ≤ c) (hl : c ≤ lam)
    (hu : u^2+b^2=1) (hx : x^2+y^2 ≤ 1)
    (hd : lam*(1-(u*x+b*y)) ≤ deficit) :
    c*((x-u)^2+(y-b)^2) ≤ 2*deficit := by
  have disk : (x-u)^2+(y-b)^2 ≤ 2*(1-(u*x+b*y)) := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left disk (le_trans hc hl),
    mul_le_mul_of_nonneg_right hl (show 0 ≤ (x-u)^2+(y-b)^2 by positivity)]

theorem strong_concavity (x y z a b m h θ : ℝ) (hθ : 0 ≤ θ) (hu : θ ≤ 1)
    (hm : m=θ*a+(1-θ)*b)
    (hx : (x-z)^2 ≤ 2000*(z+h*(a-m)-x))
    (hy : (y-z)^2 ≤ 2000*(z+h*(b-m)-y)) :
    θ*(1-θ)*(x-y)^2 ≤ 2000*(z-(θ*x+(1-θ)*y)) := by
  rw [hm] at hx hy
  nlinarith [mul_le_mul_of_nonneg_left hx hθ, mul_le_mul_of_nonneg_left hy
    (sub_nonneg.mpr hu), sq_nonneg (θ*x+(1-θ)*y-z)]

theorem arc_line (x y : ℝ) (hd : x^2+y^2 ≤ 1) :
    x+(134/205)*y < 6/5 := by
  by_contra! h
  have a : (6/5:ℝ)^2 ≤ (x+(134/205)*y)^2 := by nlinarith
  have b : (x+(134/205)*y)^2 ≤ (1+(134/205:ℝ)^2)*(x^2+y^2) := by
    nlinarith [sq_nonneg ((134/205)*x-y)]
  linarith

theorem relaxed_point (x y : ℝ) (hx : 798/1000 ≤ x) (hy : 615/1000 ≤ y) :
    6/5 ≤ x+(134/205)*y := by linarith

theorem arc_segment (x y X Y θ : ℝ) (hd : x^2+y^2 ≤ 1)
    (hp : 6/5 ≤ X+(134/205)*Y) (ht : 0 ≤ θ)
    (hy : y=θ*Y) : x < θ*X + (1-θ)*(6/5) := by
  nlinarith [arc_line x y hd, mul_le_mul_of_nonneg_left hp ht]

#print axioms mix_relaxed
#print axioms stability
#print axioms strong_concavity
#print axioms arc_line
#print axioms relaxed_point
#print axioms arc_segment
end DiskContacts
