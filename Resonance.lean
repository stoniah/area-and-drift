import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

noncomputable section
namespace Resonance
open Finset
variable {ι : Type*} [Fintype ι]
set_option maxHeartbeats 2600000

theorem one_disk (p f L : ι → ℝ) (M g D a : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hm : ∑ i, p i ≤ M) (hD : M*D=1)
    (ha : 0 ≤ a) (hg : 0 < g-a*D) (hL : ∑ i, p i * L i ≤ 1)
    (hs : ∀ i, f i-a*L i ≤ g-a*D) :
    (∑ i, p i * f i) ≤ M*g ∧
    ((∑ i, p i * f i) = M*g →
    (∑ i, p i) = M ∧ ∀ i, 0 < p i → f i-a*L i = g-a*D) := by
  let e (i : ι) := p i * ((g-a*D)-(f i-a*L i))
  have he (i : ι) : 0 ≤ e i := mul_nonneg (hp i) (sub_nonneg.mpr (hs i))
  have hs0 : 0 ≤ ∑ i, e i := sum_nonneg (fun i _ => he i)
  have ha0 := mul_nonneg ha (sub_nonneg.mpr hL)
  have hm0 := mul_nonneg (sub_nonneg.mpr hm) hg.le
  have hh : M*g - (∑ i, p i * f i) = (∑ i, e i) +
      (M-∑ i, p i)*(g-a*D) + a*(1-∑ i, p i * L i) := by
    have ee : ∑ i, e i = (∑ i, p i)*(g-a*D) - (∑ i, p i*f i) +
        a*(∑ i, p i*L i) := by
      rw [sum_mul, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
      exact sum_congr rfl fun i _ => by unfold e; ring
    rw [ee]
    linarith only [congrArg (fun x : ℝ => x*a) hD]
  refine ⟨by linarith, fun h => ⟨?_, ?_⟩⟩
  · rcases hm.eq_or_lt with q|q
    · exact q
    linarith [mul_pos (sub_pos.mpr q) hg]
  intro i hi
  have hh' := single_le_sum (f:=e) (fun j _ => he j) (mem_univ i)
  rcases (hs i).eq_or_lt with q|q
  · exact q
  have ee : 0 < e i := mul_pos hi (sub_pos.mpr q)
  linarith

theorem jump_moments (M r : ℝ) :
    M*(1+r)/2*(1-r)+M*(1-r)/2*(1+r) = M*(1-r^2) ∧
    M*(1+r)/2*(1-r)^2+M*(1-r)/2*(1+r)^2 = M*(1-r^2) := by
  constructor <;> ring

/-- After rotating the transform by exp(it), the coordinates are
cos(t)-cos(rt) and sin(t)-r sin(rt). -/
theorem derivative_factor (a b c d r : ℝ) :
    2*(a-c)*(-b+r*d)+2*(b-r*d)*(a-r^2*c) = 2*(1-r^2)*c*(b-r*d) := by ring

/-- Algebra for the endpoint N=3. -/
theorem triple (c : ℝ) (hc : 3*c^2=1) :
    c-(4*c^3-3*c)=8*c/3 := by
  linarith only [congrArg (fun t : ℝ => t*c) hc]

theorem discard (x y b : ℝ) (hb : 0 < b) (hx : x ≤ 1)
    (hy : y < -2*b) : x < (x-y)/(1+2*b) := by
  rw [lt_div_iff₀ (by linarith : 0 < 1+2*b)]
  nlinarith [mul_le_mul_of_nonneg_right hx hb.le]

theorem no_sink_free (l : ι → ℤ) [Nonempty ι] :
    ¬ (∀ i, ∃ j, l i < l j) := by
  obtain ⟨i, _, hi⟩ := Finset.exists_max_image univ l univ_nonempty
  intro h
  obtain ⟨j,hj⟩ := h i
  exact hj.not_ge (hi j (mem_univ j))

theorem circulation_size (n : ℕ) [NeZero n] [Nonempty ι]
    (l : ι → ZMod n) (step : ∀ i, ∃ j, l j = l i + 1) :
    n ≤ Fintype.card ι := by
  let i₀ : ι := Classical.arbitrary ι
  have h (m : ℕ) : ∃ j, l j = l i₀ + m := by
    induction m with
    | zero => exact ⟨i₀, by simp⟩
    | succ k ih =>
      obtain ⟨i,hi⟩ := ih
      obtain ⟨j,hj⟩ := step i
      exact ⟨j, by rw [hj,hi,Nat.cast_succ,add_assoc]⟩
  have hs : Function.Surjective l := by
    intro x
    obtain ⟨j,hj⟩ := h (x-l i₀).val
    exact ⟨j, by rw [hj,ZMod.natCast_zmod_val,add_sub_cancel]⟩
  simpa only [ZMod.card] using Fintype.card_le_of_surjective l hs

#print axioms one_disk
#print axioms jump_moments
#print axioms derivative_factor
#print axioms triple
#print axioms discard
#print axioms no_sink_free
#print axioms circulation_size
end Resonance
