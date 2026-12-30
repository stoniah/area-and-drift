import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.InnerProductSpace.Continuous
import Mathlib.Analysis.Normed.Operator.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Module
import Mathlib.Tactic.FieldSimp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.Calculus.MeanValue

/-!
Numerical ranges of dissipative generators. Work with the positive
Laplacian sign: form = diagonal minus a matrix of nonnegative weights.
A complex certificate v below already includes conjugation.
-/
noncomputable section
namespace Drift
open Finset
open scoped ComplexConjugate
set_option maxHeartbeats 2400000
variable {ι κ σ : Type*} [Fintype ι] [Fintype κ] [Fintype σ]

def form (d : ι → ℝ) (W : ι × ι → ℝ) (x : ι → ℂ) : ℂ :=
  ∑ i, (d i:ℂ)*conj (x i)*x i -
    ∑ e : ι × ι, (W e:ℂ)*conj (x e.1)*x e.2

def vector (s : ι → ℝ) (u : ι → ℂ) (i : ι) := (s i:ℂ)*u i
def mass (d s : ι → ℝ) := ∑ i, d i * (s i)^2
def wt (W : ι × ι → ℝ) (s : ι → ℝ) (e : ι × ι) := W e*s e.1*s e.2
def edge (u : ι → ℂ) (e : ι × ι) := conj (u e.1)*u e.2
def response {α : Type*} [Fintype α] (D : ℝ) (w : α → ℝ) (z : α → ℂ) :=
  (D:ℂ)-∑ a, (w a:ℂ)*z a

lemma norm_vector {s : ι → ℝ} {u : ι → ℂ}
    (hu : ∀ i, ‖u i‖ = 1) (hs : ∑ i, (s i)^2=1) :
    ∑ i, ‖vector s u i‖^2 = 1 := by
  simp only [vector,norm_mul,hu,mul_one,Complex.norm_real,Real.norm_eq_abs,sq_abs,hs]

theorem phases (d s : ι → ℝ) (W : ι × ι → ℝ) (u : ι → ℂ)
    (hu : ∀ i, ‖u i‖ = 1) :
    form d W (vector s u) = response (mass d s) (wt W s) (edge u) := by
  unfold form response mass
  rw [Complex.ofReal_sum]
  congr 1
  · apply Finset.sum_congr rfl
    intro i _
    have hz : conj (u i)*u i=1 := by rw [Complex.conj_mul',hu]; norm_num
    simp only [vector,map_mul,Complex.conj_ofReal,Complex.ofReal_mul,Complex.ofReal_pow]
    linear_combination (d i:ℂ)*(s i:ℂ)^2 * hz
  · apply Finset.sum_congr rfl
    intro i _
    simp only [wt,vector,edge,map_mul,Complex.conj_ofReal,Complex.ofReal_mul]
    ring

theorem powers (d s : ι → ℝ) (W : ι × ι → ℝ) (u : ι → ℂ)
    (hu : ∀ i, ‖u i‖ = 1) (hs : ∑ i, (s i)^2=1)
    (hb : ∀ x, ∑ i, ‖x i‖^2 = 1 → ‖form d W x‖ ≤ 1) (k : ℕ) :
    ‖response (mass d s) (wt W s) (fun e => edge u e ^ k)‖ ≤ 1 := by
  have hp : ∀ i, ‖u i ^ k‖=1 := by intro i; rw [norm_pow,hu,one_pow]
  have h := hb _ (norm_vector hp hs)
  rw [phases d s W _ hp] at h
  simpa only [response,edge,map_pow,mul_pow] using h

theorem surplus (d s : ι → ℝ) (W : ι × ι → ℝ)
    (hd : ∀ i, d i ≤ 1) (hs : ∑ i, (s i)^2=1)
    (ha : ∀ x, 0 ≤ (form d W x).re) :
    ∑ e, wt W s e ≤ mass d s ∧ mass d s ≤ 1 := by
  constructor
  · have h := ha (vector s (fun _ => 1))
    rw [phases d s W _ (fun _ => norm_one)] at h
    simp only [response,edge,map_one,mul_one,Complex.sub_re,
      Complex.ofReal_re,Complex.re_sum] at h
    exact sub_nonneg.mp h
  · change ∑ i, d i * (s i)^2 ≤ 1
    rw [← hs]
    apply Finset.sum_le_sum
    intro i _
    exact mul_le_of_le_one_left (sq_nonneg _) (hd i)

/-- A single complex disk gives a real linear constraint for any choice of normal. -/
lemma support {α : Type*} [Fintype α] (D : ℝ) (w : α → ℝ) (z : α → ℂ)
    (v : ℂ) (h : ‖response D w z‖ ≤ 1) :
    (∑ e, w e * (v*(1-z e)).re) + (D-∑ e, w e)*v.re ≤ ‖v‖ := by
  have b : (v*response D w z).re ≤ ‖v‖ := by
    refine le_trans ((le_abs_self _).trans (Complex.abs_re_le_norm _)) ?_
    rw [norm_mul]
    exact mul_le_of_le_one_right (norm_nonneg _) h
  have h1 (e : α) : (v * (↑(w e) * z e)).re = w e*(v*z e).re := by
    rw [mul_left_comm,Complex.re_ofReal_mul]
  simp only [response,mul_sub,mul_one,Complex.sub_re,Complex.re_mul_ofReal,
    Finset.mul_sum,Complex.re_sum,h1] at b ⊢
  simp only [sum_sub_distrib,← sum_mul] at *
  linarith

theorem dual {α : Type*} [Fintype α] (D : ℝ) (w f : α → ℝ)
    (hw : ∀ e, 0 ≤ w e) (hm : ∑ e, w e ≤ D) (hm' : D ≤ 1)
    (Z : κ → α → ℂ) (v : κ → ℂ) (u : ℝ)
    (hu : 0 ≤ u) (hv : 0 ≤ ∑ k, (v k).re)
    (hb : ∀ k, ‖response D w (Z k)‖ ≤ 1)
    (hc : ∀ e, f e ≤ u + ∑ k, (v k*(1-Z k e)).re) :
    (∑ e, w e*f e) ≤ u + ∑ k, ‖v k‖ := by
  have hh := Finset.sum_le_sum (s:=univ) (fun k _ => support D w (Z k) (v k) (hb k))
  rw [sum_add_distrib,← mul_sum] at hh
  have he := mul_nonneg (sub_nonneg.mpr hm) hv
  calc
    _ ≤ ∑ e, w e*(u + ∑ k, (v k*(1-Z k e)).re) := by
      exact sum_le_sum (fun e _ => mul_le_mul_of_nonneg_left (hc e) (hw e))
    _ ≤ _ := by
      simp only [mul_add,mul_sum,sum_add_distrib,← sum_mul]
      rw [sum_comm (f:=fun e k => w e * (v k*(1-Z k e)).re)]
      linarith only [hh,he,mul_le_of_le_one_left hu (hm.trans hm')]

/-- Lift an arbitrary pointwise finite certificate on quantized phases
to a uniform estimate on an unquantized numerical-range ordinate. -/
theorem round_transfer {α : Type*} [Fintype α] (w : α → ℝ) (f : α → ℝ)
    (g : σ → α → ℝ) (p : σ → ℝ) (U δ : ℝ)
    (hw : ∀ e, 0 ≤ w e) (hm : ∑ e, w e ≤ 1) (hd : 0 ≤ δ)
    (hp : ∀ j, 0 ≤ p j) (hs : ∑ j, p j=1)
    (hq : ∀ j, ∑ e, w e*g j e ≤ U)
    (ha : ∀ e, f e ≤ δ + ∑ j, p j*g j e) :
    ∑ e, w e*f e ≤ U + δ := by
  calc
    _ ≤ ∑ e, w e*(δ + ∑ j, p j*g j e) :=
      sum_le_sum (fun e _ => mul_le_mul_of_nonneg_left (ha e) (hw e))
    _ = (∑ e, w e)*δ + ∑ j, p j*(∑ e, w e*g j e) := by
      simp only [mul_add,mul_sum,sum_add_distrib,sum_mul]
      rw [sum_comm (f:=fun e j => w e * (p j * g j e))]
      simp only [mul_left_comm (p _) (w _)]
    _ ≤ _ := by
      have hh := sum_le_sum (s:=univ) (fun j _ => mul_le_mul_of_nonneg_left (hq j) (hp j))
      rw [← sum_mul,hs,one_mul] at hh
      linarith only [hh,mul_le_of_le_one_left hd hm]

/-- Cosine is one-Lipschitz. -/
theorem cos_change (x y : ℝ) :
    |Real.cos y - Real.cos x| ≤ |y-x| := by
  have hh := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
    (f:=Real.cos) (f':=fun t => -Real.sin t) (C:=1)
    (fun t _ => (Real.hasDerivAt_cos t).hasDerivWithinAt)
    (fun t _ => by simpa [Real.norm_eq_abs] using Real.abs_sin_le_one t)
    (convex_univ : Convex ℝ (Set.univ : Set ℝ)) (Set.mem_univ x) (Set.mem_univ y)
  simpa [Real.norm_eq_abs] using hh

/-- Sine is bounded below by the tangent minus half the squared step.
Prove it by a first-derivative estimate on a corrected function. -/
theorem sin_lower (x d : ℝ) :
    Real.sin x + d * Real.cos x - d^2/2 ≤ Real.sin (x+d) := by
  let f (s : ℝ) := Real.sin (x+s*d) - s*d*Real.cos x + s^2*d^2/2 - d^2*s
  let g (s : ℝ) := (Real.cos (x+s*d)-Real.cos x)*d + s*d^2 - d^2
  have hg (s : ℝ) : HasDerivAt f (g s) s := by
    have hs := hasDerivAt_id' s
    have h1 := ((hs.mul_const d).const_add x).sin
    have h2 := (hs.mul_const d).mul_const (Real.cos x)
    have h3 := ((hs.fun_pow 2).mul_const (d^2)).div_const (2:ℝ)
    have h4 := hs.const_mul (d^2)
    convert (((h1.sub h2).add h3).sub h4) using 1
    dsimp [g]
    ring
  have hb (s : ℝ) (hs : s ∈ Set.Icc (0:ℝ) 1) : ‖g s‖ ≤ d^2 := by
    have h := mul_le_mul_of_nonneg_right (cos_change x (x+s*d)) (abs_nonneg d)
    rw [add_sub_cancel_left,← abs_mul,abs_mul s d,abs_of_nonneg hs.1,
      mul_assoc,← sq, sq_abs] at h
    rw [Real.norm_eq_abs,abs_le]
    obtain ⟨hl,hu⟩ := abs_le.mp h
    dsimp [g]
    constructor <;> linarith only [hl,hu,mul_le_of_le_one_left (sq_nonneg d) hs.2]
  have h := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
    (fun s _ => (hg s).hasDerivWithinAt) hb (convex_Icc 0 1)
      (Set.left_mem_Icc.mpr zero_le_one) (Set.right_mem_Icc.mpr zero_le_one)
  simp only [f,Real.norm_eq_abs,sub_zero,abs_one,mul_one,one_mul,one_pow,zero_pow,
    ne_eq,OfNat.ofNat_ne_zero,not_false_eq_true,zero_mul,zero_div,add_zero] at h
  linarith only [(abs_le.mp h).1]

theorem chord (x a b t : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1) (hx : x=(1-t)*a+t*b) :
    Real.sin x ≤ (b-a)^2/8 + ((1-t)*Real.sin a + t*Real.sin b) := by
  have ha := mul_le_mul_of_nonneg_left (sin_lower x (a-x)) (sub_nonneg.mpr ht')
  have hb := mul_le_mul_of_nonneg_left (sin_lower x (b-x)) ht
  rw [add_sub_cancel] at ha hb
  subst x
  linarith only [ha,hb,sq_nonneg ((b-a)*(2*t-1))]

def bit (a t : ℝ) : ℝ := if a ≤ t then 1 else 0

/-- Finite common randomness. For any prescribed finite family of thresholds
the cumulative mass below each one agrees exactly with interval length. -/
theorem partition (s : Finset ℝ) (D : ℝ) (hp : 0 ≤ D)
    (hs : ∀ t ∈ s, 0 ≤ t ∧ t ≤ D) :
    ∃ (n : ℕ) (u p : Fin n → ℝ), (∀ j, 0 ≤ p j ∧ u j ≤ D) ∧
      (∑ j, p j) = D ∧ (∀ t ∈ s, ∑ j, p j * bit (u j) t = t) := by
  induction s using Finset.strongInductionOn generalizing D with
  | _ s ih =>
    by_cases h : s.Nonempty
    · let m := s.max' h
      have hm : m ∈ s := s.max'_mem h
      obtain ⟨hl,hu⟩ := hs m hm
      obtain ⟨n,u,p,hp',ht,hb⟩ := ih (s.erase m) (erase_ssubset hm) m hl
        (fun t ht => ⟨(hs t (mem_of_mem_erase ht)).1, s.le_max' t (mem_of_mem_erase ht)⟩)
      refine ⟨n+1,Fin.cons D u,Fin.cons (D-m) p,?_,?_,?_⟩
      · intro j
        cases j using Fin.cases with
        | zero => simp [hu]
        | succ k => simpa using And.intro (hp' k).1 ((hp' k).2.trans hu)
      · rw [Fin.sum_univ_succ]
        simp [ht]
      · intro t hts
        rw [Fin.sum_univ_succ]
        simp only [Fin.cons_zero,Fin.cons_succ]
        have hzero : (D-m)*bit D t=0 := by
          unfold bit
          split
          · next hdt =>
              have ht' : t ≤ m := s.le_max' t hts
              rw [show D=m by linarith]; ring
          · ring
        rw [hzero,zero_add]
        by_cases he : t=m
        · subst t
          have h1 (j : Fin n) : bit (u j) m = 1 := by simp [bit,(hp' j).2]
          simpa only [h1,mul_one] using ht
        · exact hb t (mem_erase.mpr ⟨he,hts⟩)
    · rw [not_nonempty_iff_eq_empty.mp h]
      exact ⟨1,fun _ => D,fun _ => D,by simp [hp]⟩

/-- The expected sine on a two-point support differs from the sine of
the mean by at most one eighth of the squared spacing. -/
theorem interpolate (p l : σ → ℝ) (x a b : ℝ)
    (hp : ∀ j, 0 ≤ p j) (hs : ∑ j, p j=1)
    (hl : ∀ j, l j = 0 ∨ l j = 1) (hx : x = a + (∑ j, p j*l j)*(b-a)) :
    Real.sin x ≤ (b-a)^2/8 + ∑ j, p j*Real.sin (a+l j*(b-a)) := by
  have hn : 0 ≤ ∑ j, p j*l j :=
    sum_nonneg (fun j _ => mul_nonneg (hp j) (by rcases hl j with h|h <;> simp [h]))
  have hu : ∑ j, p j*l j ≤ 1 := by
    refine le_trans ?_ hs.le
    exact sum_le_sum (fun j _ => mul_le_of_le_one_right (hp j)
      (by rcases hl j with h|h <;> simp [h]))
  have he (j : σ) : p j * Real.sin (a+l j*(b-a)) =
      p j*Real.sin a + p j*l j*(Real.sin b-Real.sin a) := by
    rcases hl j with h|h
    · rw [h]; ring_nf
    · rw [h,one_mul,add_sub_cancel]; ring
  simp only [he,sum_add_distrib,← sum_mul,hs]
  have h := chord x a b _ hn hu (by rw [hx]; ring)
  linarith only [h]

theorem coupled (p u : σ → ℝ) (hp : ∀ j, 0 ≤ p j)
    (hs : ∑ j, p j=1) (a b z h : ℝ)
    (ha : ∑ j, p j*bit (u j) a = a) (hb : ∑ j, p j*bit (u j) b = b) :
    Real.sin (z + (b-a)*h) ≤ h^2/8 +
      ∑ j, p j * Real.sin (z + (bit (u j) b-bit (u j) a)*h) := by
  by_cases hab : a ≤ b
  · have hl (j : σ) : bit (u j) b - bit (u j) a = 0 ∨ bit (u j) b - bit (u j) a = 1 := by
      unfold bit
      split_ifs <;> norm_num
      linarith
    have H := interpolate p (fun j => bit (u j) b-bit (u j) a)
      (z+(b-a)*h) z (z+h) hp hs hl (by simp only [mul_sub,sum_sub_distrib,hb,ha]; ring)
    simpa only [add_sub_cancel_left] using H
  · let l := fun j => 1 + (bit (u j) b-bit (u j) a)
    have hl (j : σ) : l j = 0 ∨ l j = 1 := by
      unfold l bit
      split_ifs <;> norm_num
      linarith
    have H := interpolate p l (z+(b-a)*h) (z-h) z hp hs hl (by
      simp only [l,mul_add,mul_one,mul_sub,sum_add_distrib,sum_sub_distrib,hs,hb,ha]; ring)
    have he (j : σ) : z-h+l j*(z-(z-h))=z+(bit (u j) b-bit (u j) a)*h := by
      dsimp [l]; ring
    simp only [he] at H
    rwa [show z-(z-h)=h by ring] at H

/-- Uniform lifting from arbitrary integer labels with step h to all
real labels on a finite weighted digraph. -/
theorem grid_lift (w : ι × ι → ℝ) (U h : ℝ) (hh : 0 < h)
    (hw : ∀ e, 0 ≤ w e) (hm : ∑ e, w e ≤ 1)
    (hq : ∀ a : ι → ℤ, ∑ e : ι × ι, w e *
      Real.sin (((a e.2:ℝ)-(a e.1:ℝ))*h) ≤ U) (x : ι → ℝ) :
    ∑ e : ι × ι, w e * Real.sin (x e.2 - x e.1) ≤ U + h^2/8 := by
  let k := fun i => ⌊x i/h⌋
  let f := fun i => x i/h - (k i:ℝ)
  let A := univ.image f
  have ha (t : ℝ) (ht : t ∈ A) : 0 ≤ t ∧ t ≤ 1 := by
    obtain ⟨i,_,rfl⟩ := mem_image.mp ht
    exact ⟨Int.fract_nonneg _, (Int.fract_lt_one _).le⟩
  obtain ⟨n,u,p,hp,hs,hb⟩ := partition A 1 zero_le_one ha
  have ht (i : ι) := hb (f i) (mem_image_of_mem f (mem_univ i))
  have hp' (j : Fin n) := (hp j).1
  let a := fun j i => k i + (if u j ≤ f i then (1:ℤ) else 0)
  have he (j : Fin n) (i : ι) : (a j i:ℝ) = (k i:ℝ)+bit (u j) (f i) := by
    simp only [a,Int.cast_add,Int.cast_ite,Int.cast_one,Int.cast_zero,bit]
  refine round_transfer w (fun e => Real.sin (x e.2-x e.1))
    (fun j e => Real.sin (((a j e.2:ℝ)-(a j e.1:ℝ))*h))
    p U (h^2/8) hw hm (by positivity) hp' hs (fun j => hq (a j)) ?_
  intro e
  let z := ((k e.2:ℝ)-(k e.1:ℝ))*h
  have HX := coupled p u hp' hs (f e.1) (f e.2) z h (ht e.1) (ht e.2)
  have Hx : z+(f e.2-f e.1)*h=x e.2-x e.1 := by
    dsimp [z,f]; field_simp; ring
  have Hr (j : Fin n) : z+(bit (u j) (f e.2)-bit (u j) (f e.1))*h =
      ((a j e.2:ℝ)-(a j e.1:ℝ))*h := by
    rw [he,he]; dsimp [z]; ring
  simpa only [Hx,Hr] using HX

def rot (x : ℝ) : ℂ := Complex.exp ((x : ℂ)*Complex.I)
lemma unit_rot (x : ℝ) : ‖rot x‖=1 := Complex.norm_exp_ofReal_mul_I _
lemma angle_sub (x y : ℝ) : conj (rot x)*rot y=rot (y-x) := by
  have he : conj (rot x)*rot x=1 := by rw [Complex.conj_mul',unit_rot]; norm_num
  have hx : rot x ≠ 0 := Complex.exp_ne_zero _
  apply mul_right_cancel₀ hx
  calc
    _ = conj (rot x)*rot x*rot y := by ring
    _ = rot y := by rw [he,one_mul]
    _ = _ := by unfold rot; rw [← Complex.exp_add, Complex.ofReal_sub]; congr 1; ring

theorem certificate (d s : ι → ℝ) (W : ι × ι → ℝ) (x : ι → ℝ)
    (hd : ∀ i, d i ≤ 1) (hw : ∀ e, 0 ≤ W e)
    (hs : ∑ i, (s i)^2=1) (hs' : ∀ i, 0 ≤ s i)
    (ha : ∀ z, 0 ≤ (form d W z).re)
    (hb : ∀ z, ∑ i, ‖z i‖^2 = 1 → ‖form d W z‖ ≤ 1)
    (h u : ℝ) (χ : κ → ℤ → ℂ) (v : κ → ℂ)
    (hh : 0 < h) (hu : 0 ≤ u) (hv : 0 ≤ ∑ j, (v j).re)
    (hn : ∀ j k, ‖χ j k‖=1)
    (ht : ∀ j a b, conj (χ j a)*χ j b=χ j (b-a))
    (hc : ∀ m : ℤ, Real.sin (m*h) ≤ u+∑ j, (v j*(1-χ j m)).re) :
    |(form d W (vector s (fun i => rot (x i)))).im| ≤
      (u + ∑ j, ‖v j‖) + h^2/8 := by
  have hm := surplus d s W hd hs ha
  have hp (e) : 0 ≤ wt W s e := mul_nonneg (mul_nonneg (hw e) (hs' _)) (hs' _)
  have hg (a : ι → ℤ) :
      ∑ e : ι × ι, wt W s e * Real.sin (((a e.2:ℝ)-(a e.1:ℝ))*h) ≤ u+∑ j, ‖v j‖ := by
    refine dual (mass d s) _ _ hp hm.1 hm.2
      (fun j => edge (fun i => χ j (a i))) v u hu hv ?_ ?_
    · intro j
      have hh' (i) := hn j (a i)
      rw [← phases d s W _ hh']
      exact hb _ (norm_vector hh' hs)
    · intro e
      simp only [edge,ht]
      simpa only [Int.cast_sub] using hc (a e.2-a e.1)
  have h1 := grid_lift _ _ _ hh hp (hm.1.trans hm.2) hg x
  have h2 := grid_lift _ _ _ hh hp (hm.1.trans hm.2) hg (fun i => -x i)
  have negsub (a b : ℝ) : -a - -b = -(a-b) := by ring
  simp only [negsub,Real.sin_neg,mul_neg,sum_neg_distrib] at h2
  rw [phases d s W _ (fun i => unit_rot (x i))]
  simp only [response,edge,angle_sub,Complex.sub_im,Complex.ofReal_im,Complex.im_sum,
    Complex.im_ofReal_mul]
  simp only [rot,Complex.exp_ofReal_mul_I_im]
  rw [abs_le]
  constructor <;> linarith only [h1,h2]

/-- Explicit characters for the cyclic certificate. -/
def freq (h : ℝ) (r m : ℤ) := rot (-(r:ℝ)*(m:ℝ)*h)
theorem freq_edges (h : ℝ) (r a b : ℤ) :
    conj (freq h r a)*freq h r b = freq h r (b-a) := by
  unfold freq
  rw [angle_sub,Int.cast_sub]
  congr 1
  ring

theorem scalar_error (n : ℝ) (hn : 0 < n) (hpi : Real.pi^2 ≤ 10) :
    (2*Real.pi/n)^2/8 ≤ 5/n^2 := by
  field_simp
  linarith

def step (n : ℤ) := 2*Real.pi/(n:ℝ)

theorem reduce_grid (n : ℤ) (hn : 0 < n) (r : κ → ℤ) (v : κ → ℂ) (u : ℝ)
    (hc : ∀ m : ℤ, 0 ≤ m → m < n →
      Real.sin (m*step n) ≤ u+∑ j, (v j*(1-freq (step n) (r j) m)).re)
    (m : ℤ) :
    Real.sin (m*step n) ≤ u+∑ j, (v j*(1-freq (step n) (r j) m)).re := by
  let a := m % n
  let b := m / n
  have he : (m:ℝ) = (a:ℝ)+(n:ℝ)*(b:ℝ) := by
    exact_mod_cast (Int.emod_add_mul_ediv m n).symm
  have hh : (m:ℝ)*step n=(a:ℝ)*step n+(b:ℝ)*(2*Real.pi) := by
    rw [he]; unfold step
    have hp : (0:ℝ)<n := by exact_mod_cast hn
    field_simp
  have hf (k : ℤ) : freq (step n) k m=freq (step n) k a := by
    have hx : -(k:ℝ)*(m:ℝ)*step n =
        -(k:ℝ)*(a:ℝ)*step n + ((-k*b:ℤ):ℝ)*(2*Real.pi) := by
      rw [mul_assoc,hh,Int.cast_mul,Int.cast_neg]
      ring
    unfold freq rot
    rw [hx,Complex.ofReal_add,add_mul,Complex.exp_add]
    have hz : (↑(((-k*b:ℤ):ℝ)*(2*Real.pi)):ℂ)*Complex.I = ((-k*b:ℤ):ℂ) *
        (2*(Real.pi:ℂ)*Complex.I) := by
      rw [Complex.ofReal_mul,Complex.ofReal_mul,Complex.ofReal_intCast,Complex.ofReal_ofNat]; ring
    rw [hz,Complex.exp_int_mul_two_pi_mul_I,mul_one]
  simp only [hh,Real.sin_add_int_mul_two_pi,hf]
  exact hc a (Int.emod_nonneg _ hn.ne') (Int.emod_lt_of_pos m hn)

/-- End-to-end implication of finite inequalities only. The frequency
list and its complex coefficients need no optimality certificate. -/
theorem finite_certificate (d s : ι → ℝ) (W : ι × ι → ℝ) (x : ι → ℝ)
    (hd : ∀ i, d i ≤ 1) (hw : ∀ e, 0 ≤ W e)
    (hs : ∑ i, (s i)^2=1) (hs' : ∀ i, 0 ≤ s i)
    (ha : ∀ z, 0 ≤ (form d W z).re)
    (hb : ∀ z, ∑ i, ‖z i‖^2 = 1 → ‖form d W z‖ ≤ 1)
    (n : ℤ) (hn : 0 < n) (r : κ → ℤ) (v : κ → ℂ) (u : ℝ)
    (hu : 0 ≤ u) (hv : 0 ≤ ∑ j, (v j).re)
    (hc : ∀ m : ℤ, 0 ≤ m → m < n →
      Real.sin (m*step n) ≤ u+∑ j, (v j*(1-freq (step n) (r j) m)).re) :
    |(form d W (vector s (fun i => rot (x i)))).im| ≤
      (u + ∑ j, ‖v j‖) + (step n)^2/8 := by
  have hh : 0 < step n := by unfold step; positivity
  exact certificate d s W x hd hw hs hs' ha hb (step n) u
    (fun j => freq (step n) (r j)) v hh hu hv
    (fun _ _ => unit_rot _) (fun _ _ _ => freq_edges _ _ _ _) (reduce_grid n hn r v u hc)

/-- The extra witness only has to satisfy the disks from frequency two on. -/
theorem first_active (f g : ℕ → ℂ) (hf : ∀ k, 1 ≤ k → ‖f k‖ ≤ 1)
    (hg : ∀ k, 2 ≤ k → ‖g k‖ ≤ 1) (hi : (f 1).im < (g 1).im)
    (hmax : ∀ t : ℝ, 0 ≤ t → t ≤ 1 →
      (∀ k, 1 ≤ k → ‖(1-t) • f k + t • g k‖ ≤ 1) →
      ((1-t) • f 1 + t • g 1).im ≤ (f 1).im) :
    ‖f 1‖ = 1 := by
  by_contra hn
  have hh := lt_of_le_of_ne (hf 1 le_rfl) hn
  let t := (1-‖f 1‖)/(1+‖g 1-f 1‖)
  have he : 0 < 1+‖g 1-f 1‖ := by positivity
  have ht : 0 < t := div_pos (by linarith) he
  have ht' : t ≤ 1 := by
    unfold t
    rw [div_le_iff₀ he]
    linarith [norm_nonneg (f 1),norm_nonneg (g 1-f 1)]
  have heq : t*(1+‖g 1-f 1‖) = 1-‖f 1‖ := div_mul_cancel₀ _ he.ne'
  have hb (k : ℕ) (hk : 1 ≤ k) : ‖(1-t) • f k + t • g k‖ ≤ 1 := by
    by_cases hk' : k=1
    · subst k
      rw [show (1-t) • f 1 + t • g 1 = f 1 + t • (g 1-f 1) by module]
      refine (norm_add_le _ _).trans ?_
      rw [norm_smul,Real.norm_eq_abs,abs_of_pos ht]
      linarith
    · refine (norm_add_le _ _).trans ?_
      rw [norm_smul,norm_smul,Real.norm_eq_abs,Real.norm_eq_abs,
        abs_of_pos ht,abs_of_nonneg (sub_nonneg.mpr ht')]
      linarith only [mul_le_of_le_one_right ht.le (hg k (by omega)),
        mul_le_of_le_one_right (sub_nonneg.mpr ht') (hf k hk)]
  have hc := hmax t ht.le ht' hb
  simp only [Complex.add_im,Complex.real_smul,Complex.im_ofReal_mul] at hc
  linarith only [hc,mul_pos ht (sub_pos.mpr hi)]

theorem clipped_angle (r a g x y : ℝ) (hr : 0 ≤ r) (ha : r ≤ a)
    (hap : 0 < a) (hg : 0 ≤ g) (ht : a^2+g^2=1)
    (hz : x^2+y^2 ≤ 1) (hy : y ≤ g) :
    (1-r*a)*y ≤ g*(1-r*x) := by
  have hs : 0 ≤ 1-a*x-g*y := by
    linarith only [sq_nonneg (a-x),sq_nonneg (g-y),hz,ht]
  apply le_of_mul_le_mul_left _ hap
  linarith only [mul_nonneg (mul_nonneg hr hg) hs,
    mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hy),
    congrArg (fun z => r*y*z) ht]

theorem disk_angle (r c x y : ℝ) (hc : r^2+c^2=1)
    (hz : x^2+y^2 ≤ 1) : c*y ≤ 1-r*x := by
  linarith only [sq_nonneg (r-x),sq_nonneg (c-y),hc,hz]

#print axioms norm_vector
#print axioms phases
#print axioms powers
#print axioms surplus
#print axioms support
#print axioms dual
#print axioms round_transfer
#print axioms cos_change
#print axioms sin_lower
#print axioms chord
#print axioms partition
#print axioms interpolate
#print axioms coupled
#print axioms grid_lift
#print axioms angle_sub
#print axioms certificate
#print axioms freq_edges
#print axioms scalar_error
#print axioms reduce_grid
#print axioms finite_certificate
#print axioms first_active
#print axioms clipped_angle
#print axioms disk_angle
end Drift
