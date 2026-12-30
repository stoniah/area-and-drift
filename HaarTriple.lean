import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring

noncomputable section
namespace HaarTriple
set_option maxHeartbeats 2600000

theorem reduced {M : Type*} [Ring M] (A B C E V H K L : M) :
    let T := 1-H*A+B*K+(1-L*C)
    let U := H+B*(1-K*B)+L
    let W := A*(1-H*A)+K+C*(1-L*C)
    let Z := A*H+(1-K*B)+C*L+E
    W-V*T = A+C-(V+V) + (-(A-V)*H*A+(1-V*B)*K-(C-V)*L*C) ∧
    Z-V*U = 1+E-V*B + ((A-V)*H-(1-V*B)*K*B+(C-V)*L) := by
  dsimp only
  constructor <;> noncomm_ring

theorem solve {M : Type*} [Ring M] (A₀ B₀ C E V S X Y : M)
    (ha : A₀+C=V+V) (hb : V*B₀=1+E) (hi : V*S=1) :
    (A₀-X)+C-(V+V)+X = 0 ∧ 1+E-V*(B₀+S*Y)+Y = 0 := by
  constructor
  · rw [← ha]
    noncomm_ring
  · rw [mul_add, hb, ← mul_assoc, hi]
    noncomm_ring

theorem product_estimate (a b k l t u : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hk : 0 ≤ k) (hl : 0 ≤ l)
    (ht : 0 ≤ t) (hu : 0 ≤ u) :
    a*b+2*a*l+2*b*k+2*k*l ≤ 2*(a+k+t)*(b+l+u) := by
  nlinarith [mul_nonneg ha hb,mul_nonneg ht (add_nonneg hb hl),
    mul_nonneg hu (add_nonneg (add_nonneg ha hk) ht)]

#print axioms reduced
#print axioms solve
#print axioms product_estimate
end HaarTriple
