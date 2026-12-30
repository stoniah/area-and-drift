import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Module
import Mathlib.Tactic.Ring

noncomputable section
namespace CollisionLift
set_option maxHeartbeats 2600000
variable {V W : Type*} [AddCommGroup V] [Module ℝ V] [AddCommGroup W] [Module ℝ W]

/-- The extra row vanishes on the kernel of the top row.
    J factors the bottom right block of the enlarged plane through A. -/
theorem rank_test (A : V →ₗ[ℝ] W) (Q : V →ₗ[ℝ] V)
    (H U J : W →ₗ[ℝ] V) (d : ℝ)
    (inj : ∀ z, (1+d) • z + Q z = 0 → z = 0)
    (fixed : ∀ y, (1+d) • H y =
      d • (Q (U y) - ((1+d) • J y + Q (J y))))
    (x : V) (y : W)
    (top : (1+d) • x + Q x + H y + d • U y = 0) :
    A (Q x + H y) + d • A (J y) = 0 := by
  have t := congrArg Q top
  simp only [map_add, map_smul, map_zero] at t
  have q : Q x + H y + d • J y = 0 := by
    apply inj
    rw [map_add, map_add, map_smul, smul_add, smul_add, fixed y]
    calc
      _ = (1+d) • Q x + Q (Q x) + Q (H y) + d • Q (U y) := by module
      _ = 0 := t
  rw [← map_smul, ← map_add, q, map_zero]

theorem projection (A : V →ₗ[ℝ] W) (H : W →ₗ[ℝ] V)
    (x : V) (y : W) :
    let q := x - H (A x) + H y
    q - H (A q) + H (A q) = q ∧ (x-H (A x)+H (A x)) = x := by
  dsimp only
  constructor <;> module

theorem dimension_gap (n k : ℕ) :
    (n+n+1)*k < n*k+n*k+(k+1) := by
  rw [add_mul,add_mul,one_mul]
  exact Nat.lt_succ_self _

#print axioms rank_test
#print axioms projection
#print axioms dimension_gap
end CollisionLift
