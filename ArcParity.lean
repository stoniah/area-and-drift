import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace ArcParity
set_option maxHeartbeats 3200000

theorem evenOnlyImpossible (A B y : ℝ) (zero : A+B-y=0)
    (reflection : 0 ≤ A-B-y) (pos : 0<B) : False := by linarith

theorem total (G c p : ℝ) (hc : 226/1000 ≤ c) (hu : c<1) (hp : 314159/100000 ≤ p)
    (bound : (1-c)*G ≤ 2-p^2*c^2/4) : G < 2+2*c-30/1000 := by
  have coeff : 46/100 ≤ p^2/4-2 := by nlinarith
  have h : 0 ≤ (p^2/4-2-46/100)*c^2 :=
    mul_nonneg (by linarith) (sq_nonneg _)
  have hc' : (226/1000:ℝ)^2 ≤ c^2 := by nlinarith
  apply (mul_lt_mul_iff_right₀ (sub_pos.mpr hu)).mp
  linarith

theorem endpoint (G c p b e : ℝ) (hc : 226/1000 ≤ c) (hp : 0<p)
    (hp' : p ≤ 31416/10000) (hb : b≤1261/10000)
    (sum : G ≤ 2+2*c-30/1000)
    (third : 5*c/2-5*G/64-105*p*b/128 ≤ e) :
    0 < 2-G+c+4*e := by
  linarith [mul_le_mul_of_nonneg_left hb hp.le]

theorem cubic (G c e x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1/2) (he : 0 ≤ e)
    (left : 0 < 2-G+2*c) (right : 0 < 2-G+c+4*e) :
    0 < 2-G+2*c*(1-x)+2*e*(1+3*x-4*x^3) := by
  have aux : 0 ≤ 2*e*(1-2*x^2*2)*x :=
    mul_nonneg (mul_nonneg (by linarith) (by nlinarith)) hx
  have val := mul_nonneg (show 0 ≤ 1-2*x by linarith) he
  rcases hx.eq_or_lt with h|h
  · subst x
    linarith
  · linarith [mul_nonneg (show 0 ≤ 1-2*x by linarith) left.le,
      mul_pos (show 0 < 2*x by positivity) right]

theorem zeros (m k : ℕ) (lower : m ≤ 2*k+1) (even : m%2=0) :
    m ≤ 2*k := by omega

theorem paritySign (C f r : ℝ) (small : |r|<C)
    (zero : C+f+r=0) : f<0 := by linarith [(abs_lt.mp small).1]

theorem spacing (p r d a : ℝ) (ac : a≤r) (osc : p-2*a ≤ r*d) :
    p ≤ (d+2)*r := by linarith

theorem nine (r d p : ℝ) (hp : 0<p) (hr : 0≤r) (h : r≤9*p/100)
    (hd : d≤9) : (d+2)*r < p := by
  linarith [mul_le_mul_of_nonneg_right hd hr]

theorem reflection (x y T : ℝ) (hx : 0≤x) (hu : x≤T)
    (hy : T/4≤y) (hv : y≤T/3) :
    ∃ t, 0≤t ∧ t≤3*T/4 ∧ |x-t|=y := by
  by_cases h : y≤x
  · refine ⟨x-y, by linarith, by linarith, ?_⟩
    rw [abs_of_nonneg (by linarith)]
    ring
  · refine ⟨x+y, by linarith, by linarith, ?_⟩
    rw [abs_of_nonpos (by linarith)]
    ring

/-- Two rows of a Markov operator with a common submeasure.
The last two hypotheses encode the Poisson equations at extreme points. -/
theorem poisson (m M α common a b d : ℝ) (pos : 0<α) (ord : m≤M)
    (lower : common+(1-α)*m ≤ a) (upper : b ≤ common+(1-α)*M)
    (lo : m-a=d) (hi : M-b=d) : m=M := by
  by_contra h
  have lt := lt_of_le_of_ne ord h
  linarith [mul_pos pos (sub_pos.mpr lt)]

theorem telescope (w f : ℕ → ℝ) (h : ∀ i, w i - w (i+1) = -f i)
    (n : ℕ) : w 0 = w n - ∑ i ∈ Finset.range n, f i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ]
    linarith [h n]

/-- Finite analogue of the odd primitive cancellation in the invariant tail formula. -/
theorem invariant {n : ℕ} (p J : Fin n → ℝ)
    (F B : Fin n → Fin n → ℝ)
    (hp : ∑ i, p i=1) (split : ∀ i j, F i j=J j+B i j)
    (odd : ∀ i j, B i j= -B j i) :
    (∑ i, ∑ j, p i*p j*F i j) = ∑ j, p j*J j := by
  have vanish : (∑ i, ∑ j, p i*p j*B i j)=0 := by
    have eq : (∑ i, ∑ j, p i*p j*B i j) = -(∑ i, ∑ j, p i*p j*B i j) := by
      nth_rw 1 [Finset.sum_comm]
      rw [← Finset.sum_neg_distrib]
      apply Finset.sum_congr rfl
      intro i _
      rw [← Finset.sum_neg_distrib]
      apply Finset.sum_congr rfl
      intro j _
      rw [odd j i]
      ring
    linarith
  simp_rw [split, mul_add, Finset.sum_add_distrib]
  rw [vanish,add_zero]
  simp_rw [mul_assoc, ← Finset.mul_sum, ← Finset.sum_mul, hp, one_mul]

theorem fullContact (h m u r : ℝ) (hm : 0<m) (hr : 0≤r)
    (identity : h*m-u=r) : u/m≤h ∧ (u/m=h ↔ r=0) := by
  rw [div_le_iff₀ hm, div_eq_iff hm.ne']
  constructor
  · linarith
  · constructor <;> intro hh <;> linarith



#print axioms evenOnlyImpossible
#print axioms total
#print axioms endpoint
#print axioms cubic
#print axioms zeros
#print axioms paritySign
#print axioms spacing
#print axioms nine
#print axioms reflection
#print axioms poisson
#print axioms telescope
#print axioms invariant
#print axioms fullContact
end ArcParity
