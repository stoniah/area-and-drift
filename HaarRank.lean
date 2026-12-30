import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring

noncomputable section
namespace HaarRank
set_option maxHeartbeats 3200000

/-- The two blocks contributed by one missing row.
    The letter w denotes Z_r times the identity, E is the row projector.
    No commutation of unrelated blocks is needed. -/
theorem missing {M : Type*} [Ring M] (A R E L w : M)
    (hw : w*A = A*w) :
    let U := A-R
    let T := E*(w-A*L)
    ((1-E)*A-R)*(w-L*A) = U*(w-L*A)-T*A ∧
    ((1-E)*A-R)*L+E*w = U*L+T := by
  dsimp only
  constructor
  · have h : E*(w*A) = E*(A*w) := congrArg (fun z => E*z) hw
    rw [← mul_assoc, ← mul_assoc] at h
    noncomm_ring [h]
  · noncomm_ring

/-- After multiplying by [-R I], the swapped family exchanges the
    two output blocks and left multiplies by -R. -/
theorem combine {M : Type*} [Ring M] (R S X Y a b c d : M)
    (h : R*S=1) :
    (X-R+a)-R*(1+b) = X-(R+R)+(a-R*b) ∧
    (1+c)-R*(Y-S+d) = (1+1)-R*Y+(c-R*d) := by
  constructor
  · noncomm_ring
  · noncomm_ring [h]

theorem fixed_point {M : Type*} [AddCommGroup M] (R I X Y e f : M)
    (hx : X = R+R-e) (hy : Y = I+I+f) :
    X-(R+R)+e=0 ∧ I+I-Y+f=0 := by
  rw [hx,hy]
  simp

theorem radius {E : Type*} [NormedAddCommGroup E] (x e : E)
    (hx : ‖x‖ ≤ 1) (he : ‖e‖ ≤ 1) : ‖x+x+e‖ ≤ 3 := by
  linarith [norm_add_le x x,norm_add_le (x+x) e]

#print axioms missing
#print axioms combine
#print axioms fixed_point
#print axioms radius
end HaarRank
