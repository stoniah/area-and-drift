import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace Horizontal
open Matrix
set_option maxHeartbeats 2600000
variable {n k : ℕ}

/-- Horizontal decomposition at any frame. -/
theorem horizontal (X Y : Matrix (Fin n) (Fin k) ℝ) (L : Matrix (Fin k) (Fin n) ℝ)
    (left : L * X = 1) : L * (Y-X*(L*Y)) = 0 := by
  rw [Matrix.mul_sub, ← Matrix.mul_assoc L X, left, Matrix.one_mul, sub_self]

/-- First derivative identity after removing the vertical part.
A represents dL[H] and J represents dL[Y]. -/
theorem riccati (X Y : Matrix (Fin n) (Fin k) ℝ)
    (L A J : Matrix (Fin k) (Fin n) ℝ)
    (vertical : J = A-(L*Y)*L) (ann : A*X = 0) :
    J * Y = A*(Y-X*(L*Y)) - (L*Y)*(L*Y) := by
  rw [vertical, Matrix.sub_mul, Matrix.mul_sub, ← Matrix.mul_assoc A X, ann,
    Matrix.zero_mul, sub_zero, Matrix.mul_assoc (L*Y) L]

/-- Exact expression of the scalar gap in affine graph coordinates. -/
theorem gap (X Y : Matrix (Fin n) (Fin k) ℝ) (A B : Matrix (Fin k) (Fin n) ℝ)
    (t : ℝ) (left : A*X = 1) (hor : A*Y=0) :
    trace (((X+t • Y)*B)*(1-X*A)) = t*trace (B*Y) := by
  have eq : (1-X*A)*(X+t • Y) = t • Y := by
    rw [Matrix.sub_mul, Matrix.one_mul, Matrix.mul_assoc X A,
      Matrix.mul_add A, left, Matrix.mul_smul, hor, smul_zero, add_zero, Matrix.mul_one]
    abel
  rw [Matrix.mul_assoc, Matrix.trace_mul_comm, Matrix.mul_assoc, eq, Matrix.mul_smul,
      Matrix.trace_smul, smul_eq_mul]

/-- Positive semidefiniteness implies Cauchy, also on the null directions. -/
theorem semidefinite (a b c : ℝ)
    (h : ∀ s t : ℝ, 0 ≤ a*s^2+2*b*s*t+c*t^2) : b^2 ≤ a*c := by
  have hc : 0 ≤ c := by simpa using h 0 1
  rcases hc.eq_or_lt with h0 | hp
  · subst c
    have e := h 1 (-((a+1)*b)/(2*b^2))
    by_cases hz : b=0
    · simp [hz]
    have hn : 2*b^2 ≠ 0 := by positivity
    have hr : -((a+1)*b)/(2*b^2)*(2*b^2) = -((a+1)*b) := div_mul_cancel₀ _ hn
    have h1 := mul_nonneg e (sq_nonneg b)
    nlinarith [congrArg (fun z : ℝ => z*b) hr,sq_pos_of_ne_zero hz]
  · have e := h c (-b)
    by_contra! hne
    nlinarith [mul_pos (sub_pos.mpr hne) hp]

theorem traceControl (t E T I C : ℝ) (ht : 0 < t) (he : 0 ≤ E)
    (heq : E = T + I) (short : C*t^2 ≤ 1/2) (integral : I ≤ C*t^2*E) :
    t*E/2 ≤ t*T ∧ (t*T=0 → E=0) := by
  have h : E/2 ≤ T := by nlinarith [mul_le_mul_of_nonneg_right short he]
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left h ht.le]
  · intro zero
    have z := (mul_eq_zero.mp zero).resolve_left ht.ne'
    linarith

theorem ballSupport (v w q r : ℝ)
    (hyp : q ≤ 2*(1-v)) (h : w*r ≤ 1) (hq : 0 ≤ q) :
    v+r*w*q/2 ≤ 1 := by
  nlinarith [mul_le_mul_of_nonneg_right h hq]

/-- Variation of row space vanishes exactly when the derivative itself
vanishes on a horizontal direction. -/
theorem rowSpace (L A : Matrix (Fin k) (Fin n) ℝ) (X : Matrix (Fin n) (Fin k) ℝ)
    (left : L*X=1) (ann : A*X=0) :
    (∃ B : Matrix (Fin k) (Fin k) ℝ, A=B*L) ↔ A=0 := by
  constructor
  · rintro ⟨B,h⟩
    rw [h,Matrix.mul_assoc,left,Matrix.mul_one] at ann
    rw [h,ann, Matrix.zero_mul]
  · intro h
    exact ⟨0,by rw [h, Matrix.zero_mul]⟩

/-- Pairing with all horizontal matrices suffices to test a derivative
that annihilates X. -/
theorem horizontalPairing (L A : Matrix (Fin k) (Fin n) ℝ)
    (X : Matrix (Fin n) (Fin k) ℝ) (left : L*X=1) (ann : A*X=0)
    (pair : ∀ H : Matrix (Fin n) (Fin k) ℝ, L*H=0 → trace (A*H)=0) :
    ∀ Z : Matrix (Fin n) (Fin k) ℝ, trace (A*Z)=0 := by
  intro Z
  have e := pair _ (horizontal X Z L left)
  rwa [Matrix.mul_sub, ← Matrix.mul_assoc A X, ann, Matrix.zero_mul, sub_zero] at e

theorem maximizingBranch (c e p r : ℝ) (gap : c*r ≤ 1-p^2)
    (he : e < c) (hr : 0 < r) : p^2+e*r < 1 := by
  linarith [mul_lt_mul_of_pos_right he hr]

#print axioms horizontal
#print axioms riccati
#print axioms gap
#print axioms semidefinite
#print axioms traceControl
#print axioms ballSupport
#print axioms rowSpace
#print axioms horizontalPairing
#print axioms maximizingBranch
end Horizontal
