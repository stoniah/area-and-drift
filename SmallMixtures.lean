import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Module
import Mathlib.Tactic.Positivity

noncomputable section
namespace SmallMixtures
open Module LinearMap
set_option maxHeartbeats 1400000
variable {V : Type*} [AddCommGroup V] [Module ℝ V]

theorem shifted_zero (P : V →ₗ[ℝ] V) (hp : ∀ x, P (P x) = P x) (x : V)
    (a b : ℝ) (ha : 0 < a) (hb : 0 < b) (h : a • P x + b • x = 0) : x = 0 := by
  have hh := congrArg P h
  rw [map_add, map_smul, hp, map_smul, map_zero, ← add_smul] at hh
  have t := (smul_eq_zero.mp hh).resolve_left (by positivity : a+b ≠ 0)
  rw [t, smul_zero, zero_add] at h
  exact (smul_eq_zero.mp h).resolve_left hb.ne'

theorem no_pair (P Q R M : V →ₗ[ℝ] V)
    (hp : ∀ x, P (P x) = P x) (hq : ∀ x, Q (Q x) = Q x)
    (hr : ∀ x, R (R x) = R x)
    (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (total : a+b+c = 1) (hm : ∀ z, M z = a • P z+b • Q z+c • R z)
    (x : V) (h : R x = x) (h1 : M x = 0) (h2 : M (P x) = 0) : x = 0 := by
  rw [hm, h] at h1
  have hh := congrArg Q h1
  simp only [map_add, map_smul, hq, map_zero] at hh
  let y := (a*(1+c)) • P x + (c*(b+c)) • x
  have hy : a • P y + b • Q y = y := by
    unfold y
    simp only [map_add, map_smul, hp]
    calc
      _ = (a*(1+c)) • P x + (c*(b+c)) • x +
          (b*(1+c)) • (a • Q (P x) + b • Q x + c • Q x) -
          (b+c) • (a • P x+b • Q x+c • x) +
          (a*(1+c)*(a+b+c-1)) • P x := by module
      _ = _ := by rw [hh, h1, total]; module
  have hz : M y = 0 := by
    have H := hm x
    rw [h] at H
    unfold y
    rw [map_add, map_smul, map_smul, h2, H, h1, smul_zero, smul_zero, zero_add]
  rw [hm, hy] at hz
  have hzero := shifted_zero R hr y c 1 hc one_pos (by rw [one_smul, add_comm]; exact hz)
  exact shifted_zero P hp x (a*(1+c)) (c*(b+c)) (by positivity) (by positivity) hzero

theorem three_rank [FiniteDimensional ℝ V] (P Q R M : V →ₗ[ℝ] V)
    (hp : ∀ x, P (P x) = P x) (hq : ∀ x, Q (Q x) = Q x)
    (hr : ∀ x, R (R x) = R x)
    (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (total : a+b+c = 1) (hm : ∀ z, M z = a • P z+b • Q z+c • R z) :
    finrank ℝ (range R) ≤ 2*finrank ℝ (range M) := by
  let L : range R →ₗ[ℝ] range M × range M :=
    (M.rangeRestrict.prod (M.rangeRestrict.comp P)).domRestrict (range R)
  have inj : Function.Injective L := by
    apply LinearMap.ker_eq_bot.mp
    apply LinearMap.ker_eq_bot'.mpr
    intro x h
    have h1 : M x.val = 0 := congrArg (fun z => z.1.val) h
    have h2 : M (P x.val) = 0 := congrArg (fun z => z.2.val) h
    have fix : R x.val = x.val := by
      obtain ⟨y,hy⟩ := x.property
      rw [← hy, hr]
    exact Subtype.ext (no_pair P Q R M hp hq hr a b c ha hb hc total hm x.val fix h1 h2)
  have t := LinearMap.finrank_le_finrank_of_injective inj
  rw [Module.finrank_prod] at t
  omega

theorem pair_split (s t : ℝ) (ht : t ≠ 0) :
    s/2 + t*((2-s)/(2*t)) = 1 ∧ s/2 - (-1)*(s/2) = s := by
  constructor
  · field_simp
    ring
  · ring

theorem cauchy_entry (s t : ℝ) (hs : 0 < s) (ht : 0 < t) :
    s/(s+t)+t/(s+t) = 1 := by
  rw [← add_div, div_self (by positivity : s+t ≠ 0)]

#print axioms shifted_zero
#print axioms no_pair
#print axioms three_rank
#print axioms pair_split
#print axioms cauchy_entry
end SmallMixtures
