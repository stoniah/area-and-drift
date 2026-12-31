import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Module
import Mathlib.Tactic.Positivity

noncomputable section
namespace RankOneSize
open Module LinearMap
set_option maxHeartbeats 1400000
variable {E V D : Type*} [AddCommGroup E] [AddCommGroup V] [AddCommGroup D]
  [Module ℝ E] [Module ℝ V] [Module ℝ D]
  [FiniteDimensional ℝ E] [FiniteDimensional ℝ V] [FiniteDimensional ℝ D]
variable {m k : ℕ}

omit [FiniteDimensional ℝ V] in
/-- Nullity of the primal defect cannot exceed nullity of the lifted defect. -/
theorem kernel_lift (U : E →ₗ[ℝ] V) (J : V →ₗ[ℝ] E) :
    finrank ℝ (ker (LinearMap.id - U.comp J)) ≤
      finrank ℝ (ker (LinearMap.id - J.comp U)) := by
  let M := LinearMap.id - U.comp J
  let A := LinearMap.id - J.comp U
  have fix (x : ker M) : U (J x.val) = x.val := by
    have hh := LinearMap.mem_ker.mp x.property
    exact (sub_eq_zero.mp (show x.val - U (J x.val) = 0 from hh)).symm
  have mem (x : ker M) : J x.val ∈ ker A := by
    apply LinearMap.mem_ker.mpr
    change J x.val - J (U (J x.val)) = 0
    rw [fix, sub_self]
  let L : ker M →ₗ[ℝ] ker A := (J.domRestrict (ker M)).codRestrict (ker A) mem
  apply LinearMap.finrank_le_finrank_of_injective (f := L)
  intro x y he
  have h : J x.val = J y.val := congrArg Subtype.val he
  apply Subtype.ext
  exact (fix x).symm.trans ((congrArg U h).trans (fix y))

/-- If the range is at most one block wide, every coordinate restriction
is an isomorphism. Consequently the action on the range is scalar. -/
theorem block_scalar (A : E →ₗ[ℝ] E)
    (I : Fin m → D →ₗ[ℝ] E) (R : Fin m → E →ₗ[ℝ] D)
    (c : Fin m → ℝ) (hc : ∀ i, c i ≠ 0)
    (diag : ∀ i x, R i (A (I i x)) = c i • x)
    (decomp : ∀ x, ∑ i, I i (R i x) = x)
    (dim : finrank ℝ (range A) ≤ finrank ℝ D)
    (y : E) (hy : y ∈ range A) :
    A y = (∑ i, c i) • y := by
  have eq (i : Fin m) : A (I i (R i y)) = c i • y := by
    let L := (R i).domRestrict (range A)
    have surj : Function.Surjective L := by
      intro x
      refine ⟨A.rangeRestrict (I i ((c i)⁻¹ • x)), ?_⟩
      change R i (A (I i ((c i)⁻¹ • x))) = x
      rw [diag, smul_inv_smul₀ (hc i)]
    have inj : Function.Injective L :=
      (LinearMap.injective_iff_surjective_of_finrank_eq_finrank
        (le_antisymm dim (LinearMap.finrank_le_finrank_of_surjective surj))).mpr surj
    have h : A.rangeRestrict (I i (R i y)) = c i • (⟨y,hy⟩ : range A) := by
      apply inj
      change R i (A (I i (R i y))) = R i (c i • y)
      rw [diag, map_smul]
    exact congrArg Subtype.val h
  calc
    A y = A (∑ i, I i (R i y)) := by rw [decomp]
    _ = ∑ i, c i • y := by rw [map_sum]; exact Finset.sum_congr rfl fun i _ => eq i
    _ = _ := Finset.sum_smul.symm

/-- Lower bound in arbitrary codimension for a factored average.
The eigenvalue k of the rank-one mean comes from its trace. -/
theorem rank_one_bound (U : E →ₗ[ℝ] V) (J : V →ₗ[ℝ] E)
    (I : Fin m → D →ₗ[ℝ] E) (R : Fin m → E →ₗ[ℝ] D)
    (c : Fin m → ℝ) (hc : ∀ i, c i ≠ 0)
    (diag : ∀ i x, R i ((LinearMap.id - J.comp U : E →ₗ[ℝ] E) (I i x)) = c i • x)
    (decomp : ∀ x, ∑ i, I i (R i x) = x)
    (total : ∑ i, c i = (m:ℝ)-1)
    (hd : 2 ≤ finrank ℝ D) (hm : 3 ≤ m) (hk : 2 ≤ k)
    (he : finrank ℝ E = m * finrank ℝ D)
    (hv : finrank ℝ V = k + finrank ℝ D)
    (rank : finrank ℝ (range (LinearMap.id - U.comp J)) = 1)
    (x : V) (hx : x ≠ 0) (eigen : x - U (J x) = (k:ℝ) • x) :
    k + 2 * finrank ℝ D ≤ m * finrank ℝ D := by
  let A := LinearMap.id - J.comp U
  have hk' : (1:ℝ) < k := by exact_mod_cast (show 1 < k from hk)
  have nonzero : J x ≠ 0 := by
    intro hz
    rw [hz, map_zero, sub_zero] at eigen
    have hu : ((k:ℝ)-1) • x = 0 := by rw [sub_smul, one_smul, ← eigen, sub_self]
    exact (smul_ne_zero (sub_ne_zero.mpr hk'.ne') hx) hu
  have e : A (J x) = (k:ℝ) • J x := by
    have h := congrArg J eigen
    rw [map_sub, map_smul] at h
    exact h
  have mem : J x ∈ range A := by
    refine ⟨(k:ℝ)⁻¹ • J x, ?_⟩
    rw [map_smul, e, inv_smul_smul₀ (by linarith : (k:ℝ) ≠ 0)]
  by_contra! h
  have dim : finrank ℝ (range A) ≤ finrank ℝ D := by
    have a := (LinearMap.id - U.comp J).finrank_range_add_finrank_ker
    have b := A.finrank_range_add_finrank_ker
    have j : finrank ℝ (ker (LinearMap.id - U.comp J)) ≤ finrank ℝ (ker A) :=
      kernel_lift U J
    omega
  have eq := block_scalar A I R c hc diag decomp dim (J x) mem
  rw [total, e] at eq
  have hmk : m < k+1 := by
    have q : (m:ℤ)*finrank ℝ D < (k:ℤ)+2*finrank ℝ D := by exact_mod_cast h
    have r : 2 ≤ (finrank ℝ D:ℤ) := by exact_mod_cast hd
    have s : 3 ≤ (m:ℤ) := by exact_mod_cast hm
    have t : (m:ℤ) < k+1 := by
      nlinarith [mul_nonneg (show 0 ≤ (m:ℤ)-2 by omega) (show 0 ≤ (finrank ℝ D:ℤ)-2 by omega)]
    exact_mod_cast t
  have lt : (m:ℝ)-1 < k := by
    have hh : (m:ℝ) < k+1 := by exact_mod_cast hmk
    linarith
  have hh : ((k:ℝ) - ((m:ℝ)-1)) • J x = 0 := by rw [sub_smul, eq, sub_self]
  exact (smul_ne_zero (sub_ne_zero.mpr lt.ne') nonzero) hh

/-- The extension kills off-diagonal pairings without affecting tangents. -/
theorem interpolate {W : Type*} [AddCommGroup W] [Module ℝ W]
    (z : Fin m → W) (l : Fin m → W →ₗ[ℝ] ℝ)
    (h : ∀ i j, l i (z j) = if i = j then 1 else 0)
    (i : Fin m) (x : W) : (∑ j, l j (z i) * l j x) = l i x := by
  simp [h]

omit [FiniteDimensional ℝ E] [FiniteDimensional ℝ V] [FiniteDimensional ℝ D] in
theorem quotient_block (B : E →ₗ[ℝ] E)
    (U : E →ₗ[ℝ] V) (J : V →ₗ[ℝ] E)
    (I : D →ₗ[ℝ] E) (R : E →ₗ[ℝ] D)
    (fact : ∀ x, J (U x) = B x)
    (diag : ∀ x, (m:ℝ) • R (B (I x)) = x) (v : V) :
    U (I ((m:ℝ) • R (J (U (I ((m:ℝ) • R (J v))))))) =
      U (I ((m:ℝ) • R (J v))) := by
  rw [fact, diag]

omit [FiniteDimensional ℝ E] [FiniteDimensional ℝ V] in
theorem no_extra_kernel (C : E →ₗ[ℝ] E) (X : V →ₗ[ℝ] E) (Y : E →ₗ[ℝ] V)
    (fact : ∀ v, C v = v - X (Y v)) (z : E) (h : C z = 0) :
    z = X (Y z) ∧ Y z = Y (X (Y z)) := by
  rw [fact, sub_eq_zero] at h
  exact ⟨h, congrArg Y h⟩

theorem ellipse (u v c a : ℝ) (hu : u^2+v^2 = 1) :
    c + u*((1-c)*u)+v*((1-c)*v)=1 ∧
    (-v)*(-(1-a)*v)+u*((1-a)*u)+a=1 ∧
    u*(-(1-a)*v)+v*((1-a)*u)=0 ∧
    (-v)*((1-c)*u)+u*((1-c)*v)=0 := by
  refine ⟨?_, ?_, by ring, by ring⟩ <;> nlinarith [congrArg (· * c) hu, congrArg (· * a) hu]



#print axioms kernel_lift
#print axioms block_scalar
#print axioms rank_one_bound
#print axioms interpolate
#print axioms quotient_block
#print axioms no_extra_kernel
#print axioms ellipse
end RankOneSize
