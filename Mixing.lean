import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Analysis.InnerProductSpace.Basic

noncomputable section
namespace Mixing
open Matrix
open scoped Kronecker
set_option maxHeartbeats 3200000
variable {ι κ : Type*}

/-- Two equivalent descriptions of the lifted operator. -/
theorem split (A D : Matrix ι ι ℝ) (Q J : Matrix κ κ ℝ) :
    (A ⊗ₖ Q) + ((D-A) ⊗ₖ J) = (A ⊗ₖ (Q-J)) + (D ⊗ₖ J) := by
  ext ⟨i,k⟩ ⟨j,l⟩
  simp only [Matrix.add_apply, kronecker_apply, Matrix.sub_apply]
  ring

theorem positive (A D : Matrix ι ι ℝ) (Q J : Matrix κ κ ℝ)
    (hA : ∀ i j, 0 ≤ A i j) (hD : ∀ i j, A i j ≤ D i j)
    (hQ : ∀ i j, 0 ≤ Q i j) (hJ : ∀ i j, 0 ≤ J i j) (i j : ι × κ) :
    0 ≤ ((A ⊗ₖ Q) + ((D-A) ⊗ₖ J)) i j := by
  obtain ⟨a,b⟩ := i
  obtain ⟨c,d⟩ := j
  simp only [Matrix.add_apply, kronecker_apply, Matrix.sub_apply]
  exact add_nonneg (mul_nonneg (hA a c) (hQ b d))
    (mul_nonneg (sub_nonneg.mpr (hD a c)) (hJ b d))

variable [Fintype ι] [Fintype κ]
section
variable [DecidableEq ι] [DecidableEq κ]

theorem lifted_power (A D : Matrix ι ι ℝ) (Q J : Matrix κ κ ℝ)
    (hQ : Q*J=J) (hQ' : J*Q=J) (hJ : J*J=J) (n : ℕ) :
    ((A ⊗ₖ Q) + ((D-A) ⊗ₖ J))^(n+1) =
      ((A^(n+1)) ⊗ₖ ((Q-J)^(n+1))) + ((D^(n+1)) ⊗ₖ J) := by
  rw [split]
  have hl : J*(Q-J)=0 := by rw [mul_sub,hQ',hJ,sub_self]
  have hr : (Q-J)*J=0 := by rw [sub_mul,hQ,hJ,sub_self]
  induction n with
  | zero => simp
  | succ n ih =>
    have h : (Q-J)^(n+1)*J = 0 := by rw [pow_succ, mul_assoc, hr, mul_zero]
    rw [pow_succ _ (n.succ), ih, add_mul, mul_add, mul_add,
        ← mul_kronecker_mul, ← mul_kronecker_mul, ← mul_kronecker_mul,
        ← mul_kronecker_mul, h, hl, hJ, kronecker_zero, kronecker_zero,
        add_zero, zero_add]
    simp only [pow_succ]

theorem exact_mixing (A D K : Matrix ι ι ℝ) (Q J : Matrix κ κ ℝ)
    (hQ : Q*J=J) (hQ' : J*Q=J) (hJ : J*J=J) (n : ℕ)
    (hA : A^(n+1)=0) (hD : D^(n+1)=K) :
    ((A ⊗ₖ Q) + ((D-A) ⊗ₖ J))^(n+1) = K ⊗ₖ J := by
  rw [lifted_power A D Q J hQ hQ' hJ n, hA, hD, zero_kronecker, zero_add]
end

theorem row_sums (A D : Matrix ι ι ℝ) (Q J : Matrix κ κ ℝ)
    (hD : ∀ i, ∑ j, D i j = 1)
    (hQ : ∀ i, ∑ j, Q i j = 1) (hJ : ∀ i, ∑ j, J i j = 1) (i : ι × κ) :
    ∑ j, ((A ⊗ₖ Q) + ((D-A) ⊗ₖ J)) i j = 1 := by
  obtain ⟨a,b⟩ := i
  rw [Fintype.sum_prod_type]
  simp only [Matrix.add_apply, kronecker_apply, Matrix.sub_apply,
    Finset.sum_add_distrib, ← Finset.mul_sum, hQ, hJ, mul_one, Finset.sum_sub_distrib, hD]
  ring

theorem col_sums (A D : Matrix ι ι ℝ) (Q J : Matrix κ κ ℝ)
    (hD : ∀ j, ∑ i, D i j = 1)
    (hQ : ∀ j, ∑ i, Q i j = 1) (hJ : ∀ j, ∑ i, J i j = 1) (j : ι × κ) :
    ∑ i, ((A ⊗ₖ Q) + ((D-A) ⊗ₖ J)) i j = 1 := by
  obtain ⟨a,b⟩ := j
  rw [Fintype.sum_prod_type]
  simp only [Matrix.add_apply, kronecker_apply, Matrix.sub_apply,
    Finset.sum_add_distrib, ← Finset.mul_sum, hQ, hJ, mul_one, Finset.sum_sub_distrib, hD]
  ring

#print axioms split
#print axioms positive
#print axioms lifted_power
#print axioms exact_mixing
#print axioms row_sums
#print axioms col_sums
end Mixing
