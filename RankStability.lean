import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace RankStability
open Real Matrix Set
set_option maxHeartbeats 3200000
variable {n : ℕ}
abbrev Mat (n : ℕ) := Matrix (Fin n) (Fin n) ℝ

/-- A chord bound using the local Taylor estimate. -/
theorem chord (x : ℝ) (hx : 0 ≤ x) (hb : x ≤ π/2) (hp : π ≤ 4) :
    x ≤ 2*sin x := by
  let z := x/2
  have hz : 0≤z := by dsimp [z]; linarith
  have h1 : z≤1 := by dsimp [z]; linarith
  have h := Real.sin_bound (x:=z) (by rwa [abs_of_nonneg hz])
  rw [abs_of_nonneg hz] at h
  have b : 4*z/5 ≤ sin z := by
    have h3 := pow_le_of_le_one hz h1 (show 3≠0 by decide)
    have h5 := pow_le_of_le_one hz h1 (show 5≠0 by decide)
    linarith [(abs_le.mp h).1]
  have cosb : 5/8 ≤ cos z := by
    have ch := cos_le_cos_of_nonneg_of_le_pi hz (show π/4 ≤ π by linarith [pi_pos])
      (show z ≤ π/4 by dsimp [z]; linarith)
    rw [cos_pi_div_four] at ch
    nlinarith [Real.sq_sqrt (show (0:ℝ)≤2 by norm_num), sqrt_nonneg (2:ℝ)]
  have l := mul_le_mul b cosb (by norm_num) (by linarith)
  have heq : sin x = 2*sin z*cos z := by
    rw [← sin_two_mul, show 2*z=x by dsimp [z]; ring]
  dsimp [z] at l heq
  linarith

theorem residualSin (t : ℝ) :
    sin (t - arctan (sin t*cos t)) = sin t^3 / √(1+(sin t*cos t)^2) := by
  rw [sin_sub, sin_arctan, cos_arctan, ← mul_div_assoc, ← mul_div_assoc, ← sub_div]
  congr 1
  linarith [congrArg (fun z : ℝ => z*sin t) (sin_sq_add_cos_sq t)]

theorem residual (t : ℝ) (ht : 0≤t) (hu : t≤π/2) (hp : π≤4) :
    0 ≤ t-arctan (sin t*cos t) ∧ t-arctan (sin t*cos t) ≤ 2*sin t^3 := by
  have hs := sin_nonneg_of_nonneg_of_le_pi ht (show t≤π by linarith)
  have hc := cos_nonneg_of_mem_Icc (x:=t) ⟨by linarith,hu⟩
  let x := t-arctan (sin t*cos t)
  have hu' : x ≤ π/2 := by
    dsimp [x]
    linarith [arctan_nonneg.mpr (mul_nonneg hs hc)]
  have he : sin x = sin t^3 / √(1+(sin t*cos t)^2) := residualSin t
  have hx : 0≤x := by
    by_contra! h
    have hpos := sin_pos_of_pos_of_lt_pi (show 0< -x by linarith)
      (by dsimp [x]; linarith [arctan_lt_pi_div_two (sin t*cos t),pi_pos])
    have hsx : 0≤sin x := by rw [he]; positivity
    rw [sin_neg] at hpos
    linarith
  have hden := Real.sqrt_le_sqrt (show 1≤1+(sin t*cos t)^2 by nlinarith)
  rw [Real.sqrt_one] at hden
  have hsx : sin x≤sin t^3 := by
    rw [he]
    exact div_le_self (by positivity) hden
  exact ⟨hx, (chord x hx hu' hp).trans (by linarith)⟩

/-- The oblique part E has image in T and kills T.
T here denotes an orthogonal projection. -/
theorem firstLinear (Q T E : Mat n) (img : T*E=E) (ker : E*T=0) :
    trace (E*((1-T)*Q*T)) = trace (Q*(T+E))-trace (Q*T) := by
  have ez : E*(1-T)=E := by rw [Matrix.mul_sub,ker,Matrix.mul_one,sub_zero]
  rw [← Matrix.mul_assoc, ← Matrix.mul_assoc,ez,Matrix.trace_mul_comm _ T,
    ← Matrix.mul_assoc,img,Matrix.trace_mul_comm E Q,Matrix.mul_add,trace_add]
  ring

theorem secondLinear (Q V E X : Mat n) (ker : E*V=0) (orth : Q*X=0)
    (dom : X*Q=X) :
    trace (E*((1-V)*X)) = trace ((Q*E*(1-Q))*X) := by
  have ez : E*(1-V)=E := by rw [Matrix.mul_sub,ker,Matrix.mul_one,sub_zero]
  have xz : (1-Q)*X=X := by rw [Matrix.sub_mul,orth,Matrix.one_mul,sub_zero]
  rw [← Matrix.mul_assoc,ez,Matrix.mul_assoc (Q*E),xz,
    Matrix.mul_assoc,Matrix.trace_mul_comm Q, Matrix.mul_assoc,dom]

theorem offBlock (Q A H : Mat n) (im : Q*H=H) (ker : H*Q=0) :
    trace (H*((1-Q)*A*Q))=trace (H*A) := by
  have hz : H*(1-Q)=H := by rw [Matrix.mul_sub,ker,Matrix.mul_one,sub_zero]
  rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, hz, Matrix.trace_mul_comm _ Q,
    ← Matrix.mul_assoc, im]

theorem averageIdentity (Q A H E : Mat n) (im : Q*H=H) (ker : H*Q=0)
    (r S : ℝ) :
    S-(r-trace (Q*A))+trace (H*((1-Q)*(A-E)*Q)) =
    (trace A-r)+S-trace ((1-Q-H)*A)-trace (H*((1-Q)*E*Q)) := by
  rw [offBlock Q _ _ im ker,offBlock Q _ _ im ker,Matrix.mul_sub,trace_sub,
    Matrix.sub_mul,trace_sub,Matrix.sub_mul,trace_sub,Matrix.one_mul]
  ring

theorem radialSaving (s c : ℝ) (h : s^2+c^2=1) :
    s^2-(s*c)^2=s^4 := by
  linarith [congrArg (fun z : ℝ => z*s^2) h]

theorem solve (e x y : ℝ) (he : 0≤e) (hy : 0≤y)
    (h : x^4 ≤ y^4+(87/20)*e*x^3+3*e^2*x^2+6*e^4) :
    x≤5*e+y := by
  by_contra! hlt
  have hx : 0<x := by linarith
  have h1 := mul_nonneg (show 0≤x-5*e by linarith)
    (show 0≤e*x^2 by positivity)
  have h2 := mul_nonneg (show 0≤x^3-(5*e)^3 from sub_nonneg.mpr
    (pow_le_pow_left₀ (by positivity) (by linarith) 3)) (show 0≤e by assumption)
  have h3 := mul_nonneg he (show 0≤x^3 by positivity)
  have h4 := mul_pos (show 0<x-5*e-y by linarith) (show 0<x^3 by positivity)
  have h5 := mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ hy (show y≤x by linarith) 3) hy
  linarith



#print axioms chord
#print axioms residualSin
#print axioms residual
#print axioms firstLinear
#print axioms secondLinear
#print axioms offBlock
#print axioms averageIdentity
#print axioms radialSaving
#print axioms solve
end RankStability
