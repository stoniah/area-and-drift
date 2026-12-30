# Quadratic area and directed networks

Two independent lines of research with proofs, exact arithmetic checks and partial Lean formalizations. These are AI-assisted research drafts. The results need independent review. Priority is unresolved.

## 1. Can four planes behave like one direction?

**Yes, even with an area norm from a positive definite inner product.** In four dimensions the four normalized first variation matrices in the [counterexample](atomic.md) are projections of rank two. Their mean is exactly $\operatorname{diag}(2,0,0,0)$. This contradicts the rank inequality asked about in [Question 11.8 of *Geometry of the Atomic Condition*, v1](https://arxiv.org/pdf/2607.22782v1#page=46). The example extends to planes of dimension $k$ in dimension $k+2$ for every $k\ge2$.

[Quadratic area and projections](area.md) gives a four-dimensional spectral criterion for projecting onto each plane without increasing the area of parallelograms. Applied to the classical Busemann–Straus example it gives the exact threshold $\varepsilon=1$. Contracting a prescribed norm on *every* exterior vector is a stronger requirement.

### What the projection criterion tells us about the atomic condition

* [The exact classification](atomic-spectrum.md) reduces a test over all distributions of planes to an eigenvalue inequality on every four-dimensional subspace. For positive quadratic two-areas, the atomic, exposed and scalar atomic conditions coincide. The **strict** spectral inequality characterizes both uniform scalar positivity and the quadratic exposed condition. This addresses a subclass of Questions 11.2 and 11.6.
* [A smooth example with flat faces](atomic-total.md) gives a negative answer to Question 11.4 **as written** in v1. A totally convex norm can have the same supporting functional along a family of planes. The stronger question adding strict convexity remains open here in general.
* [Stability of the rank failure](atomic-robust.md) gives a second four-plane configuration that persists for all sufficiently small $C^1$ perturbations in four dimensions.

## 2. How much asymmetry can a directed network have?

For a nonzero real matrix $B$ with nonpositive off-diagonal entries and positive semidefinite symmetric part, let $w$ be the complex numerical radius and use the spectral norm. Then

$$
 \|(B-B^\top)/2\| \le \Gamma w(B) \le \Gamma \|B\|,\qquad
 0.6335452519558\le\Gamma\le0.6335452522501 .
$$

The same constant is sharp for both denominators. Examples include balanced directed Laplacians and $I-P$ for doubly stochastic $P$.

* [The exact circle reduction](drift-proof.md) identifies the closure of the numerical values with a constrained Fourier moment region. Mixtures of cyclic shifts suffice to reach the closure.
* [The dimension gap](drift-nonattainment.md) proves by hand that **no finite matrix attains the limit**. The best gap in dimension $n$ has order $1/n^2$. Every maximizing circle probability has bounded density. The exact density and uniqueness remain open here.
* [Structure of maximizers](drift-structure.md) restricts every maximizing probability to one semicircle. The density jumps at the origin and is continuous elsewhere. We obtain bounded gaps between active frequencies and a conditional uniqueness theorem.
* [The interval certificate](drift-checks.md) and [independent arithmetic implementation](drift-audit2.md) explain the computer-assisted enclosure and the comparison with rate-normalized generator spectra.

## Reproduction

Run from the repository root with Python 3.11. The following needs only the standard library. The included integer sequences are synthetic mathematical proof certificates. No observations or external data are used.

```sh
python3 -S verify.py
```

This checks both four-plane configurations and the stability determinant using exact fractions, checks both Fourier witnesses with a fixed-point FFT, and repeats the latter checks with a chirp transform using exact decimal polynomial multiplication. The last step is the most memory intensive. For just the geometric example run `python3 -S atomic_check.py`.

Two optional cross-checks use third-party packages. Run `python3 atomic_robust.py` with SymPy 1.14.0 for an independent symbolic Jacobian calculation, and `python3 atomic_spectral_test.py` with NumPy 2.2.5 for floating-point tests of the spectral theorem. The latter is a stress test, with no role in the proof.

### Lean 4

Install Lean through elan, then run the following with network access for the initial mathlib dependency and cache. Lean and mathlib are pinned to 4.37.1.

```sh
lake exe cache get
bash check-lean.sh
```

Each file prints axiom dependencies. The seven files report 58 statements in total. The scope of these checks is limited.

| File | Machine-checked part | Main steps outside Lean |
| --- | --- | --- |
| [Atomic.lean](Atomic.lean) | Definiteness, simple coordinates, energy, averaged formula for every test matrix | Identification with the geometric first variation and lifting |
| [Area.lean](Area.lean) | Scalar support uniqueness and spectral inequalities | Cone reduction, global equivalence, metric classification |
| [Total.lean](Total.lean) | Capsule gauge and the two linear projections | Simple gradients, convex extension, axisymmetric classification |
| [SpectrumAC.lean](SpectrumAC.lean) | Scalar moment bounds and endpoint identity | Trace estimate, compactness and ambient second variation |
| [ArcSupport.lean](ArcSupport.lean) | Sine estimate, finite weighted sum and scalar bounds | Infinite dual, localization, bounded frequency gaps and uniqueness test |
| [Drift.lean](Drift.lean) | Finite certificate implication, including shared-threshold rounding | Integer computation, connecting its outputs to the hypotheses, and the full moment region |
| [Gap.lean](Gap.lean) | Translation algebra, scalar inequalities and dimension estimate under stated hypotheses | Existence of the dual, integration, density argument and matrix reduction |

The decimal interval is a computer-assisted hand proof. The Lean results do not certify its digits end to end.

### Optional search for new certificates

For the optional search, in an isolated environment use NumPy 2.2.5 and SciPy 1.15.3. The regenerated proposals can vary across platforms. The integer checkers evaluate them independently.

```sh
python3 drift_relax.py relax-new.txt
python3 -S drift_second.py relax-new.txt
python3 drift_generate.py regenerated.txt.gz
python3 -S drift_verify.py regenerated.txt.gz
```

The two tracks share an interest in sharp inequalities for linear maps. Neither proof depends on the other.
