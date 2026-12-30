import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

noncomputable section
namespace Plucker
set_option maxHeartbeats 3200000

def test (a : ℝ) : ℝ := 32*a^11*(a-1)-a^23+1

/-- The area after projection is strictly larger for a rational stretch.
    Quantities are raised to power twelve and multiplied by 32. -/
theorem failed_projection :
    64 + (11/10:ℝ)^12 + (10/11:ℝ)^12 < 66 * ((2 + (11/10:ℝ) + 10/11)/4)^12 := by
  norm_num

theorem stretch_root :
    ∃ a : ℝ, 11/10 < a ∧ a < 6/5 ∧ test a = 0 := by
  have hc : Continuous test := by unfold test; fun_prop
  have h₁ : 0 < test (11/10) := by norm_num [test]
  have h₂ : test (6/5) < 0 := by norm_num [test]
  obtain ⟨a, ha, he⟩ := intermediate_value_Icc' (a:=11/10) (b:=6/5)
    (by norm_num) hc.continuousOn (show (0:ℝ) ∈ Set.Icc (test (6/5)) (test (11/10)) from
    ⟨h₂.le,h₁.le⟩)
  refine ⟨a, lt_of_le_of_ne ha.1 ?_, lt_of_le_of_ne ha.2 ?_, he⟩
  · intro h
    rw [← h] at he
    exact h₁.ne he.symm
  · intro h
    rw [h] at he
    exact h₂.ne he

/-- Two diagonal entries of the graph gradient. -/
theorem stationarity (a : ℝ) (ha : 1 < a) (he : test a = 0) :
    let D := 64 + a^12 + (1/a)^12
    (32/a + a^11)*(1+a) = D ∧ (32*a + (1/a)^11)*(1+1/a) = D := by
  have hp : a ≠ 0 := by linarith
  unfold test at he
  dsimp
  constructor <;> field_simp <;> nlinarith only [he,congrArg (fun x => a*x) he]

/-- After applying Hölder in both orders to the off-diagonal pair. -/
theorem minor {x y z u v : ℝ} (hz : 0 ≤ z) (hx : z ≤ x) (hy : z ≤ y)
    (hh : u*v ≤ (x-z)*(y-z)) :
    z^2 ≤ x*y-u*v := by
  nlinarith [mul_nonneg hz (sub_nonneg.mpr hx), mul_nonneg hz (sub_nonneg.mpr hy)]

/-- In coordinates adapted to the common kernel each plane is a graph
    over the same base. The average is another projection onto a graph. -/
theorem graph_average {E F : Type*} [AddCommGroup E] [AddCommGroup F]
    [Module ℝ E] [Module ℝ F] (u v : E →ₗ[ℝ] F) (s : ℝ) :
    let pu := LinearMap.prod (LinearMap.fst ℝ E F) (u.comp (LinearMap.fst ℝ E F))
    let pv := LinearMap.prod (LinearMap.fst ℝ E F) (v.comp (LinearMap.fst ℝ E F))
    let P := s • pu + (1-s) • pv
    (∀ x, P (P x) = P x) ∧ (∀ x, P x = 0 ↔ x.1 = 0) := by
  dsimp only
  constructor
  · intro x
    ext <;> simp [sub_smul]
  · intro x
    simp [Prod.ext_iff,sub_smul]
    intro h
    simp [h]

/-- For a fixed competitor, a small residual sum over intermediate
    minors forces a strict gain after projecting. -/
theorem amplify {x y u v e : ℝ} (he' : e ≤ 1/100)
    (hx : |x - 1/2| ≤ e) (hy : |y - 1/2| ≤ e) (hu : |u| ≤ e) (hv : |v| ≤ e) :
    11/10 < (1+x)*(1-y/2) + u*v/2 := by
  obtain ⟨hl, _⟩ := abs_le.mp hx
  obtain ⟨_, hr⟩ := abs_le.mp hy
  have ha : 0 ≤ 1+x-149/100 := by linarith
  have hb : 0 ≤ 1-y/2-149/200 := by linarith
  have hc : -(1/100)^2 ≤ u*v :=
    (abs_le.mp (show |u*v| ≤ (1/100)^2 from by
      rw [abs_mul, sq]
      exact mul_le_mul (hu.trans he') (hv.trans he') (abs_nonneg _) (by norm_num))).1
  nlinarith [mul_nonneg ha hb]

/-- Clear the denominators in the row-occupancy estimate.
    Here p = 2*e+2 and a = u/v.  The common power of d is d^(floor(d/2)*e). -/
def term (d e j : ℕ) : ℕ :=
  let l := min j (d-j)
  (d-2).choose (j-1) * l^(l*e) * d^((d/2-l)*e)

def total (d e : ℕ) : ℕ → ℕ
  | 0 => 0
  | i+1 => total d e i + term d e (i+1)

def certificate (d e u v : ℕ) : Prop :=
  (u*u-v*v)*u^(2*e+2)*total d e (d-1) <
  (u-3*v)*u*v^(2*e+2)*d^(d/2*e)

theorem cert16 : certificate 16 13 25 8 := by
  unfold certificate
  decide +kernel

/-- Visibility of the negative scalar on the complementary space,
    and cancellation by a convex combination. -/
theorem cancel {d k b : ℝ} (hd : 0 < d) (hk : 0 < k) (hb : k < b) :
    let t := k/b
    0 < t ∧ t < 1 ∧
    t*((k-b)/(2*d)) + (1-t)*(k/(2*d)) = 0 ∧
    t*((k+b)/(2*d)) + (1-t)*(k/(2*d)) = k/d := by
  have hp := hk.trans hb
  refine ⟨div_pos hk hp, (div_lt_one hp).mpr hb, ?_, ?_⟩ <;> field_simp <;> ring

theorem cert32 : certificate 32 5 13 4 := by
  unfold certificate
  decide +kernel

theorem cert64 : certificate 64 4 13 4 := by
  unfold certificate
  decide +kernel

#print axioms failed_projection
#print axioms stretch_root
#print axioms stationarity
#print axioms minor
#print axioms graph_average
#print axioms amplify
#print axioms cert16
#print axioms cancel
#print axioms cert32
#print axioms cert64
end Plucker
