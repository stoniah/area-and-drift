import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace BlockArea
open Finset
set_option maxHeartbeats 3200000

theorem gap (x d : ℝ) (cost : x*(1-x) ≤ d) :
    1-4*d ≤ (2*x-1)^2 := by linarith

theorem eigenPair (x y b : ℝ) (h : b ≤ 2*x-1) (k : b ≤ 2*y-1) :
    b ≤ x+y-1 := by linarith

theorem offDiagonal (x y b u v : ℝ) (hb : 0 ≤ b)
    (diag : b ≤ x-y) (eq : (x-y)*u=v) : b^2*u^2 ≤ v^2 := by
  rw [← eq, mul_pow]
  exact mul_le_mul_of_nonneg_right (by nlinarith) (sq_nonneg _)

theorem cutoff (d χ w v : ℝ) (hu : d≤1/16)
    (hl : χ≤1-8*d) (hw : 0≤w)
    (bound : (1-4*d)*w ≤ v) : 4*d*v ≤ v-χ*w := by
  have t := mul_le_mul_of_nonneg_left bound (show 0≤1-4*d by linarith)
  linarith [mul_le_mul_of_nonneg_right hl hw,mul_nonneg (sq_nonneg d) hw]

theorem normalError (N D o s : ℝ) (hn : N≤3*s*o) (hd : 0≤D) :
    2*D*N ≤ 3*(s^2*D^2+o^2) := by
  linarith [mul_le_mul_of_nonneg_left hn hd,sq_nonneg (D*s-o)]

theorem absorption (Q B E L R : ℝ) (hs : B<1/2) (he : 0≤E)
    (hr : 0≤R) (h : 0<E ∨ 0<R) (localTest : E/2+R ≤ L)
    (err : L-Q ≤ B*E) : 0<Q := by
  rcases h with a|a
  · linarith [mul_pos (sub_pos.mpr hs) a]
  · linarith [mul_nonneg (sub_nonneg.mpr hs.le) he]

theorem mixture (q m z : ℝ) (cancel : 2*(q-m)*z= -m) :
    m/2+(q-m)*z=0 ∧ m+(q-m)*(1-z)=q+m/2 := by
  constructor <;> linarith

theorem attainable (q m β : ℝ) (hm : m<q)
    (bound : m*(1+2*β) ≤ 2*β*q) : m/(2*(q-m)) ≤ β := by
  apply (div_le_iff₀ (by linarith)).mpr
  linarith

/-- Finite Jensen obstruction after each compression's Jensen bound.
Weights are positive, and each projected average is forbidden. -/
theorem obstruction (n r : ℕ) (w : Fin n → ℝ)
    (f : Fin r → Fin n → ℝ) (hw : ∀ i, 0<w i) (hn : 0<n)
    (jensen : ∀ j, ∑ i, w i*f j i ≤ 0) :
    ¬ (∀ i, 0 < ∑ j, f j i) := by
  intro h
  have hpos : 0 < ∑ i, w i * (∑ j, f j i) := by
    exact sum_pos (fun i _ => mul_pos (hw i) (h i)) ⟨⟨0,hn⟩,mem_univ _⟩
  simp_rw [mul_sum] at hpos
  rw [sum_comm] at hpos
  exact (not_lt.mpr (sum_nonpos (fun j _ => jensen j))) hpos



#print axioms gap
#print axioms eigenPair
#print axioms offDiagonal
#print axioms cutoff
#print axioms normalError
#print axioms absorption
#print axioms mixture
#print axioms attainable
#print axioms obstruction
end BlockArea
