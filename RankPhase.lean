import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

noncomputable section
namespace RankPhase
open Real Finset
set_option maxHeartbeats 2400000

theorem positive_jump (h c x : ℝ) (hh : 0 < h) (hc : c < 2)
    (e : h - c * |x| ≤ 2*x-x^2) : 0 < x := by
  by_contra! h'
  rw [abs_of_nonpos h'] at e
  nlinarith [mul_nonpos_of_nonneg_of_nonpos (sub_pos.mpr hc).le h']

theorem contact_gap (h c x : ℝ) (hh : 0 < h) (hc : 0 ≤ c) (hb : c < 2)
    (e : h - c * |x| ≤ 2*x-x^2) : h / (2+c) ≤ x := by
  rw [abs_of_pos (positive_jump h c x hh hb e)] at e
  rw [div_le_iff₀ (by linarith : 0 < 2+c)]
  nlinarith [sq_nonneg x]

theorem smaller_angle {u v k : ℝ} (hu : 0 < u) (ha : u ≤ π/2)
    (hv : 0 < v) (hv' : v < π) (hk : k < 1)
    (he : sin u = k * sin v) : u < v := by
  by_contra! h
  have hm := Real.sin_le_sin_of_le_of_le_pi_div_two
    (by linarith [Real.pi_pos] : -(π/2) ≤ v) ha h
  nlinarith [Real.sin_pos_of_pos_of_lt_pi hv hv']

theorem combine {u v x y k : ℝ} (hu : 0 < u) (hx : 0 < x)
    (huv : u < v) (hxy : x < y) (ha : u+x ≤ π/2) (hb : v+y ≤ π)
    (hk : 0 < k) (h : k*sin v ≤ sin u) (g : sin x = k*sin y) :
    k*sin (v+y) < sin (u+x) := by
  have hv : 0 < sin v := Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have hy : 0 < sin y := Real.sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have hc : 0 < cos x := Real.cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
  have h1 := Real.cos_lt_cos_of_nonneg_of_le_pi hu.le (by linarith : v ≤ π) huv
  have h2 := Real.cos_lt_cos_of_nonneg_of_le_pi hx.le (by linarith : y ≤ π) hxy
  rw [sin_add, sin_add, g]
  linarith [mul_le_mul_of_nonneg_right h hc.le, mul_lt_mul_of_pos_left h2 (mul_pos hk hv),
    mul_lt_mul_of_pos_left h1 (mul_pos hk hy)]

theorem strict_sum {ι : Type*} (u v : ι → ℝ) (s : Finset ι) {k : ℝ} (hk : 0 < k)
    (hk' : k < 1) (hs : 2 ≤ s.card) (hu : ∀ i ∈ s, 0 < u i)
    (hv : ∀ i ∈ s, 0 < v i) (hab : ∑ i ∈ s, u i ≤ π/2)
    (hcd : ∑ i ∈ s, v i ≤ π) (hg : ∀ i ∈ s, sin (u i) = k*sin (v i)) :
    k*sin (∑ i ∈ s, v i) < sin (∑ i ∈ s, u i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp at hs
  | @insert a s ha ih =>
    rw [card_insert_of_notMem ha] at hs
    rw [sum_insert ha] at hab hcd ⊢
    have ne : s.Nonempty := card_pos.mp (by omega)
    simp only [forall_mem_insert] at hu hv hg
    have h1 := sum_pos hu.2 ne
    have h2 := sum_pos hv.2 ne
    have small : ∀ i ∈ s, u i < v i := by
      intro i hi
      have l := single_le_sum (f := u) (fun j hj => (hu.2 j hj).le) hi
      have r := single_le_sum (f := v) (fun j hj => (hv.2 j hj).le) hi
      exact smaller_angle (hu.2 i hi) (by linarith [hu.1])
        (hv.2 i hi) (by linarith [hv.1]) hk' (hg.2 i hi)
    have lt := sum_lt_sum_of_nonempty ne small
    have one := smaller_angle hu.1 (by linarith) hv.1 (by linarith) hk' hg.1
    have hw : k*sin (∑ i ∈ s, v i) ≤ sin (∑ i ∈ s, u i) := by
      by_cases h : 2 ≤ s.card
      · exact (ih h hu.2 hv.2 (by linarith [hu.1]) (by linarith [hv.1]) hg.2).le
      · obtain ⟨i, hi⟩ := card_eq_one.mp (show s.card = 1 by omega)
        rw [hi, sum_singleton, sum_singleton]
        exact (hg.2 i (by simp [hi])).symm.le
    rw [sum_insert ha, add_comm (v a), add_comm (u a)]
    exact combine h1 hu.1 lt one (by linarith) (by linarith) hk hw hg.1

theorem no_pair {ι : Type*} (u v : ι → ℝ) (s : Finset ι) {k a b : ℝ} (hk : 0 < k)
    (hk' : k < 1) (hs : 2 ≤ s.card) (hu : ∀ i ∈ s, 0 < u i)
    (hv : ∀ i ∈ s, 0 < v i) (ha : π/2 ≤ a) (hb : 0 ≤ b)
    (e : a + ∑ i ∈ s, u i = π) (f : b + ∑ i ∈ s, v i = π)
    (hg : ∀ i ∈ s, sin (u i) = k*sin (v i)) (hx : sin a = k*sin b) : False := by
  have g := strict_sum u v s hk hk' hs hu hv (by linarith) (by linarith) hg
  rw [show ∑ i ∈ s, u i = π-a by linarith, show ∑ i ∈ s, v i = π-b by linarith,
      sin_pi_sub, sin_pi_sub] at g
  exact g.ne hx.symm

theorem one_cosine (a H v x y : ℝ) (ha : 0 < a) (hh : 0 < H)
    (hc : 4*v^2 ≤ a*H) (hx : H*x ≤ 2) (hy : H*y ≤ 2)
    (he : v^2*(1-x^2)+a*x = v^2*(1-y^2)+a*y) : x = y := by
  have fac : (x-y)*(a-v^2*(x+y)) = 0 := by linarith
  rcases mul_eq_zero.mp fac with h|h
  · exact sub_eq_zero.mp h
  have hv : 0 < v^2 := by
    by_contra! h'
    have hz : v^2 = 0 := by nlinarith
    rw [hz] at h
    linarith
  have hxy : 4 ≤ H*(x+y) := by
    apply le_of_mul_le_mul_left _ hv
    linarith [congrArg (fun z : ℝ => z*H) h]
  apply mul_left_cancel₀ hh.ne'
  linarith

theorem two_lengths (v A b c x y : ℝ)
    (hb : A^2+b^2=1) (hc : A^2+c^2=1)
    (hx : 1-x = v*b) (hy : 1-y = v*c) : x=y ∨ x+y=2 := by
  have e : (b-c)*(b+c) = 0 := by linarith
  rcases mul_eq_zero.mp e with h|h
  · left
    linarith [congrArg (fun a : ℝ => v*a) h]
  · right
    linarith [congrArg (fun a : ℝ => v*a) h]

#print axioms positive_jump
#print axioms contact_gap
#print axioms smaller_angle
#print axioms combine
#print axioms strict_sum
#print axioms no_pair
#print axioms one_cosine
#print axioms two_lengths
end RankPhase
