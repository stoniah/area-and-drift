import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Module
import Mathlib.Tactic.FieldSimp

noncomputable section
namespace ThreePlanes
set_option maxHeartbeats 4800000

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- A positive two-point average is injective on the range of its first
projection. The second projection may be oblique. -/
theorem rank_obstruction (P Q : V →ₗ[ℝ] V) (x : V)
    (hQ : ∀ v, Q (Q v) = Q v) (hx : P x = x)
    {r : ℝ} (hr : 0 < r)
    (h : r • P x + (1-r) • Q x = 0) : x = 0 := by
  rw [hx] at h
  have hh := congrArg Q h
  simp only [map_add, map_smul, hQ, map_zero] at hh
  have hz : Q x = 0 := by
    calc
      Q x = r • Q x + (1-r) • Q x := by module
      _ = 0 := hh
  rw [hz, smul_zero, add_zero] at h
  exact (smul_eq_zero.mp h).resolve_left hr.ne'

theorem hollow {p q r : ℝ} (hp : p+q = -1) (hq : p+r = -1)
    (hr : q+r = -1) : p = -1/2 ∧ q = -1/2 ∧ r = -1/2 := by
  constructor
  · linarith
  constructor <;> linarith

theorem positive_minor {e : ℝ} (he : 0 < e) :
    0 < 35*e*(31008*e+611)/43046721 := by
  apply div_pos _ (by norm_num)
  exact mul_pos (by linarith) (by linarith)

theorem normalized {p q : ℝ} (h : p+q ≥ 0) (h' : p-q=3) :
    0 < p := by linarith

#print axioms rank_obstruction
#print axioms hollow
#print axioms positive_minor
#print axioms normalized
end ThreePlanes
