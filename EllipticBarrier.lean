import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace EllipticBarrier
open Matrix Finset
set_option maxHeartbeats 3200000
abbrev Mat (n : ℕ) := Matrix (Fin n) (Fin n) ℝ
variable {n : ℕ} {ι : Type*}

def repair (A X G : Mat n) (r : ℝ) : Mat n :=
  -(A * X) - r • (G * (1-X))

theorem killsMarked (A X G : Mat n) (r : ℝ) (idem : X*X=X) :
    (A + repair A X G r)*X=0 := by
  unfold repair
  rw [add_mul, sub_mul, neg_mul, mul_assoc A, idem, smul_mul_assoc,
    mul_assoc G, sub_mul, one_mul, idem, sub_self, mul_zero, smul_zero, sub_zero, add_neg_cancel]

theorem zeroMean (s : Finset ι) (p : ι → ℝ) (A X : ι → Mat n)
    (G : Mat n) (r d : ℝ)
    (sumOne : ∑ i ∈ s, p i = 1)
    (first : ∑ i ∈ s, p i • (-(A i * X i)) = G)
    (second : ∑ i ∈ s, p i • (G * X i) = d • G)
    (scale : r*(1-d)=1) :
    ∑ i ∈ s, p i • repair (A i) (X i) G r = 0 := by
  have t (i : ι) : p i • repair (A i) (X i) G r =
      p i • (-(A i * X i)) - r • (p i • G - p i • (G * X i)) := by
    unfold repair
    rw [mul_sub, mul_one, smul_sub, smul_comm, smul_sub]
  simp_rw [t]
  rw [sum_sub_distrib, ← smul_sum, sum_sub_distrib, first, second, ← sum_smul, sumOne]
  rw [← sub_smul, smul_smul, scale, one_smul, sub_self]

theorem preserved (s : Finset ι) (p w : ι → ℝ) (H : ι → Mat n)
    (L : Mat n →ₗ[ℝ] ℝ)
    (before : ∑ i ∈ s, p i * w i = 1)
    (zero : ∑ i ∈ s, p i • H i = 0) :
    ∑ i ∈ s, p i * (w i + L (H i)) = 1 := by
  simp_rw [mul_add]
  rw [sum_add_distrib, before]
  have h := congrArg L zero
  simp only [map_sum, map_smul, smul_eq_mul, map_zero] at h
  rw [h, add_zero]

theorem stressTrace (P Q : Mat n) (hP : P*P=P) (hQ : Q*Q=Q)
    (same : trace Q = trace P) :
    trace ((P-Q)*(P-Q)) = 2*trace (P*(1-Q)) := by
  rw [sub_mul, mul_sub P, mul_sub Q, hP, hQ, trace_sub, trace_sub, trace_sub,
    trace_mul_comm Q P, same, mul_sub, mul_one, trace_sub]
  ring

theorem balance (s : Finset ι) (p w : ι → ℝ) (P : ι → Mat n)
    (L : ι → Mat n →ₗ[ℝ] ℝ) (A G X : Mat n) (r : ℝ)
    (initial : ∑ i ∈ s, (p i * w i) • P i = A)
    (rightInv : ∀ H, ∑ i ∈ s, (p i * L i H) • P i = H)
    (idem : X*X=X) :
    (∑ i ∈ s, (p i * (w i + L i (repair A X G r))) • P i)*X = 0 := by
  simp_rw [mul_add, add_smul]
  rw [sum_add_distrib, initial, rightInv]
  exact killsMarked _ _ _ _ idem

theorem floor (r f h e : ℝ) (r1 : r ≤ 1) (f0 : 0 ≤ f)
    (small : |h| ≤ e) (margin : e < r) : 0 < (1-r)*f + r + h := by
  linarith [(abs_le.mp small).1, mul_nonneg (sub_nonneg.mpr r1) f0]

theorem uniformMix (b r : ℝ) (neg : b < 0) (rule : r*(1/2-b) = -b) :
    0 < r ∧ r < 1 ∧ (1-r)*b+r/2 = 0 := by
  have pos : 0 < 1/2-b := by linarith
  constructor
  · apply (mul_lt_mul_iff_left₀ pos).mp
    linarith
  constructor
  · apply (mul_lt_mul_iff_left₀ pos).mp
    linarith
  · linarith

theorem threshold (m s D : ℝ) (d0 : 0 < D) (sq : D^2 = 1+s^2)
    (m1 : m < 1/2) :
    0 < (1-D)/2 + D*m ↔ (1+s^2)*(1-2*m)^2 < 1 := by
  have p := mul_pos d0 (show 0 < 1 - 2*m by linarith)
  rw [← sq, ← mul_pow]
  constructor
  · intro h
    have q : D*(1-2*m) < 1 := by linarith
    nlinarith
  · intro h
    have q : D*(1-2*m) < 1 := by nlinarith
    linarith

theorem exponent (k : ℝ) :
    k + k*(k-1)/2 - k/2 = k^2/2 := by ring

theorem scale (m s : ℝ) (radius : (1+s^2)*(1-2*m)^2 = 1) :
    s^2*(1-2*m)^2 = 4*m*(1-m) := by linarith

theorem rankOne (m δ k : ℝ) (hk : 0 < k) (hm : k*m < δ*(1-2*m)) :
    m - δ*(1-2*m)/k < 0 := by
  apply sub_neg.mpr
  rw [lt_div_iff₀ hk, mul_comm]
  exact hm

theorem projectionCost (s D : ℝ) (h : D^2=1+s^2) :
    (D-1)/2 ≤ s^2/4 := by nlinarith [sq_nonneg (D-1)]

theorem positiveMean (a b e t p q : ℝ) (ht : 0 < t)
    (b0 : b < a/8) (small : e < a/8)
    (pos : a/4 ≤ t*p) (neg : t*q ≤ b+e) : 0 < p-q := by
  apply (mul_lt_mul_iff_right₀ ht).mp
  linarith

/-- The non-strict rank-one test after diagonal conjugation. -/
theorem secular {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (v : E) (d : ℝ) (hd : 0 ≤ d) :
    (∀ x : E, d * (inner ℝ v x)^2 ≤ ‖x‖^2) ↔ d * ‖v‖^2 ≤ 1 := by
  constructor
  · intro h
    have e := h v
    rw [real_inner_self_eq_norm_sq] at e
    by_cases hz : v = 0
    · simp [hz]
    apply (mul_le_mul_iff_left₀ (sq_pos_of_pos (norm_pos_iff.mpr hz))).mp
    nlinarith only [e]
  · intro h x
    have h1 := abs_real_inner_le_norm v x
    have h2 := pow_le_pow_left₀ (abs_nonneg _) h1 2
    rw [sq_abs, mul_pow] at h2
    calc
      _ ≤ d * (‖v‖^2 * ‖x‖^2) := mul_le_mul_of_nonneg_left h2 hd
      _ ≤ ‖x‖^2 := by rw [← mul_assoc]; exact mul_le_of_le_one_left (sq_nonneg _) h

theorem weightedVariance (s : Finset ι) (b : ι → ℝ) (V : ι → ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ b i) (C : ℝ) (hv : ∀ i ∈ s, ∀ j ∈ s, V i j ≤ C) :
    (∑ i ∈ s, ∑ j ∈ s, b i * b j * V i j) ≤ (∑ i ∈ s, b i)^2 * C := by
  rw [sq, sum_mul_sum, sum_mul]
  apply sum_le_sum
  intro i hi
  rw [sum_mul]
  exact sum_le_sum fun j hj => mul_le_mul_of_nonneg_left (hv i hi j hj)
    (mul_nonneg (h i hi) (h j hj))

theorem diffuse (s : Finset ι) (d : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, 0 ≤ d i ∧ d i ≤ b) :
    ∑ i ∈ s, (d i)^2 ≤ b * ∑ i ∈ s, d i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [sq]
    exact mul_le_mul_of_nonneg_right (h i hi).2 (h i hi).1

theorem window (M G F B e D h t : ℝ) (nt : 0 ≤ t) (ut : t ≤ 1)
    (mix : (1-t)*M + t*F ≤ G) (ht : e*D = t*B) (budget : e*D+h ≤ B) :
    min (M-B) F ≤ G-h := by
  have ha := mul_le_mul_of_nonneg_left (min_le_left (M-B) F) (sub_nonneg.mpr ut)
  have hb := mul_le_mul_of_nonneg_left (min_le_right (M-B) F) nt
  linarith

#print axioms killsMarked
#print axioms zeroMean
#print axioms preserved
#print axioms stressTrace
#print axioms balance
#print axioms floor
#print axioms uniformMix
#print axioms threshold
#print axioms exponent
#print axioms scale
#print axioms rankOne
#print axioms projectionCost
#print axioms positiveMean
#print axioms secular
#print axioms weightedVariance
#print axioms diffuse
#print axioms window
end EllipticBarrier
