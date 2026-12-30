import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Module
import Mathlib.Tactic.FieldSimp

/- The gauge of a capsule and the two-projection obstruction for the
atomic condition. The exterior norm and its gradient are treated by hand. -/
noncomputable section
namespace TotalExample

def gauge (x y : ℝ) := if y ≤ x then x else (x^2+y^2)/(2*y)

theorem sublevel {x y r : ℝ} (hx : 0 ≤ x) (hr : 0 ≤ r) :
    gauge x y ≤ r ↔ x^2+(max (y-r) 0)^2 ≤ r^2 := by
  unfold gauge
  split_ifs with h
  · constructor
    · intro hy
      rw [max_eq_right (by linarith : y-r ≤ 0)]
      nlinarith
    · intro h1
      nlinarith [sq_nonneg (max (y-r) 0)]
  · have hy : 0 < 2*y := by linarith
    rw [div_le_iff₀ hy]
    by_cases h1 : y ≤ r
    · rw [max_eq_right (by linarith : y-r ≤ 0)]
      constructor
      · intro _
        nlinarith
      · intro _
        nlinarith
    · rw [max_eq_left (by linarith : 0 ≤ y-r)]
      constructor <;> intro H <;> nlinarith

theorem flat {y : ℝ} (h : y ≤ 1) : gauge 1 y = 1 := by simp [gauge,h]

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

def tilt (P U : V →ₗ[ℝ] V) (t : ℝ) : V →ₗ[ℝ] V := P + t • U

theorem projections (P U : V →ₗ[ℝ] V)
    (hp : ∀ x, P (P x) = P x) (hu : ∀ x, U (P x) = U x)
    (hz : ∀ x, P (U x) = 0) (t : ℝ) :
    (∀ x, tilt P U t (tilt P U t x) = tilt P U t x) ∧
    LinearMap.ker (tilt P U t) = LinearMap.ker P := by
  have hh : ∀ x, U (U x) = 0 := by
    intro x
    rw [← hu (U x), hz, map_zero]
  constructor
  · intro x
    simp [tilt, hp, hu, hz, hh]
  · ext x
    rw [LinearMap.mem_ker, LinearMap.mem_ker]
    constructor
    · intro he
      have h := congrArg P he
      simpa [tilt, hp, hz] using h
    · intro he
      have h : U x = 0 := by rw [← hu x, he, map_zero]
      simp [tilt, he, h]

theorem mean (P U : V →ₗ[ℝ] V) (t : ℝ) :
    (1/2:ℝ) • (tilt P U t + tilt P U (-t)) = P := by
  unfold tilt
  module

theorem different (P U : V →ₗ[ℝ] V) (x : V) (h : U x ≠ 0) :
    tilt P U (1/2) ≠ tilt P U (-(1/2)) := by
  intro he
  apply h
  have hd : tilt P U (1/2) x - tilt P U (-(1/2)) x = U x := by
    simp only [tilt, LinearMap.add_apply, LinearMap.smul_apply]
    module
  rw [← hd, he, sub_self]



#print axioms sublevel
#print axioms flat
#print axioms projections
#print axioms mean
#print axioms different
end TotalExample
