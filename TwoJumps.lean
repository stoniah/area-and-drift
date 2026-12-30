import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace TwoJumps
set_option maxHeartbeats 3200000

theorem variance (a k l : ℝ) :
    a*k^2+(1-a)*l^2-(a*k+(1-a)*l)^2=a*(1-a)*(k-l)^2 := by ring

theorem cube (a d : ℝ) :
    a*(1+(1-a)*d)^3+(1-a)*(1-a*d)^3-1 =
    a*(1-a)*d^2*(3-(2*a-1)*d) := by ring

theorem quotient (a d : ℝ) :
    (1-(2*a-1)*d)-(1+(1-a)*d)*(1-a*d)=a*(1-a)*d^2 := by ring

theorem remainder (x : ℝ) :
    (x^5-1-5*(x-1))*(x+2)=(x^3-1-3*(x-1))*((x^2+3)*(x+2)-2) := by ring

theorem fifth_control (x U : ℝ) (hx : 0 ≤ x) (hu : x ≤ U) :
    (x^5-1-5*(x-1))*(U+2) ≤ (x^3-1-3*(x-1))*((U^2+3)*(U+2)-2) := by
  have hn : 0 ≤ (U-x)*(x-1)^2*((U+2)*(x+2)*(U+x)+2) :=
    mul_nonneg (mul_nonneg (by linarith) (sq_nonneg _))
      (by have h : 0 ≤ U := hx.trans hu; positivity)
  linarith

theorem mix (q R W D A B F : ℝ) (hq : 0 < q) (hq' : q < 1)
    (test : F ≤ q*(A+B))
    (cost : A ≤ D + (1-q)*R/2)
    (gain : 12*R < W)
    (concave : B ≤ -(1-q)*W/24) :
    F < q*D := by
  have h : A+B < D := by linarith [mul_pos (sub_pos.mpr hq') (sub_pos.mpr gain)]
  exact test.trans_lt (mul_lt_mul_of_pos_left h hq)

theorem chord (M D q u : ℝ) (hd : D < 2)
    (ht : 0 < u) (hb : 2*M-1 < M*q*(2-D)) :
    M*(1-q*u) < M-(2*M-1)*u/(2-D) := by
  rw [lt_sub_comm, div_lt_iff₀ (by linarith : 0 < 2-D)]
  linarith [mul_lt_mul_of_pos_right hb ht]

theorem margins :
    (12:ℝ)*(26/25)/9 < (16/9)*(1-3/25) ∧
    12*(10/9)*(276/1000)^2 < (1222/1000:ℝ)*(955/1000)^4 ∧
    (1222/1000:ℝ) < 3*(1-11/10*12/30) ∧
    (1222/1000:ℝ) < 39/25*(1-11/10*5/30) ∧
    (124/100:ℝ) < (1+8/15*(95/1000))^4*(5/4)*(1-11/10*5/30) := by norm_num



#print axioms variance
#print axioms cube
#print axioms quotient
#print axioms remainder
#print axioms fifth_control
#print axioms mix
#print axioms chord
#print axioms margins
end TwoJumps
