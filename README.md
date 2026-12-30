# Quadratic area and directed networks

Two independent lines of research with proofs, exact arithmetic checks and partial Lean formalizations. These are AI-assisted research drafts. The results need independent review. Priority is unresolved.

## 1. How many planes can collapse to one direction?

**Three suffice, and two cannot.** In four dimensions the [three normalized first variations](atomic-three.md) are rank-two projections coming from a single positive definite quadratic area. Their mean is exactly $\operatorname{diag}(2,0,0,0)$. This contradicts the rank inequality asked about in [Question 11.8 of *Geometry of the Atomic Condition*, v1](https://arxiv.org/pdf/2607.22782v1#page=46). The [original four-plane example](atomic.md) gives the setup and the argument extending this to planes of dimension $k$ in dimension $k+2$ for every $k\ge2$.

[Quadratic area and projections](area.md) gives a four-dimensional spectral criterion for projecting onto each plane without increasing the area of parallelograms. Applied to the classical Busemann–Straus example it gives the exact threshold $\varepsilon=1$. Contracting a prescribed norm on *every* exterior vector is a stronger requirement.

### What else follows for the atomic condition

* [The exact classification](atomic-spectrum.md) reduces a test over all distributions of planes to an eigenvalue inequality on every four-dimensional subspace. For positive quadratic two-areas, the atomic, exposed and scalar atomic conditions coincide. The **strict** spectral inequality characterizes both uniform scalar positivity and the quadratic exposed condition. This addresses a subclass of Questions 11.2 and 11.6.
* [A smooth example with flat faces](atomic-total.md) gives a negative answer to Question 11.4 **as written** in v1. A totally convex norm can have the same supporting functional along a family of planes. The stronger question adding strict convexity remains open here in general.
* [The normal form for triples](atomic-normal.md) describes all quadratic rank-one averages of three equally weighted two-planes in four dimensions. A whole open set of metrics has such a triple. The proof explains why a direct test of the nine rank equations must lose a dimension. A nonquadratic perturbation restores that dimension and gives persistence under small $C^1$ changes.
* [Stability of the rank failure](atomic-robust.md) gives a second four-plane configuration that persists for all sufficiently small $C^1$ perturbations in four dimensions.

## 2. How much asymmetry can a directed network have?

For a nonzero real matrix $B$ with nonpositive off-diagonal entries and positive semidefinite symmetric part, let $w$ be the complex numerical radius and use the spectral norm. Then

$$
 \|(B-B^\top)/2\| \le \Gamma w(B) \le \Gamma \|B\|,\qquad
 0.6335452519558\le\Gamma\le0.6335452522501 .
$$

The same constant is sharp for both denominators. Examples include balanced directed Laplacians and $I-P$ for doubly stochastic $P$.

* [The exact circle reduction](drift-proof.md) identifies the closure of the numerical values with a constrained Fourier moment region. Mixtures of cyclic shifts suffice to reach the closure.
* [The dimension gap](drift-nonattainment.md) proves by hand that **no finite matrix attains the limit**. The best gap in dimension $n$ has order $1/n^2$. The maximizing circle probability has bounded density. Its exact formula is unknown here.
* [Structure of maximizers](drift-structure.md) restricts every maximizing probability to one semicircle. The density jumps at the origin and is continuous elsewhere. The first proof of these structural properties leaves a possible gap in the support.
* [Uniqueness and sharp stability](drift-unique.md) show that **all nearly extremal networks approach the same probability law** for their weighted phase differences, after orienting the sign and using a near-maximizing vector. A score deficit $\delta$ bounds the Wasserstein distance by $C\sqrt{\delta}$, with optimal exponent. The proof uses two 128-point arithmetic witnesses and works with disconnected support. Different networks can give the same law.
* [The interval certificate](drift-checks.md) and [independent arithmetic implementation](drift-audit2.md) explain the computer-assisted enclosure and the comparison with rate-normalized generator spectra.

## Reproduction

Run from the repository root with Python 3.11. The following needs only the standard library. The included integer sequences are synthetic mathematical proof certificates. No observations or external data are used.

```sh
python3 -S verify.py
```

This checks the three-plane and four-plane configurations and derivative minors using exact fractions. It verifies the small uniqueness witnesses by direct sums. It also checks the high-precision Fourier witnesses with a fixed-point FFT and repeats those checks with a chirp transform using exact decimal polynomial multiplication. The last step is the most memory intensive. For just the small uniqueness inputs run `python3 -S drift_mini.py`. For the first geometric example run `python3 -S atomic_check.py`.

Optional symbolic Jacobian checks use SymPy 1.14.0. Run each of `atomic_three.py`, `atomic_fixed.py` and `atomic_robust.py` with Python. Run `python3 atomic_spectral_test.py` with NumPy 2.2.5 for floating-point tests of the spectral theorem. The latter is a stress test, with no role in the proof.

### Lean 4

Install Lean through elan, then run the following with network access for the initial mathlib dependency and cache. Lean and mathlib are pinned to 4.37.1.

```sh
lake exe cache get
bash check-lean.sh
```

Each file prints axiom dependencies. The nine files report 68 statements in total. The scope of these checks is limited.

| File | Machine-checked part | Main steps outside Lean |
| --- | --- | --- |
| [Atomic.lean](Atomic.lean) | Definiteness, simple coordinates, energy, averaged formula for every test matrix | Identification with the geometric first variation and lifting |
| [Triple.lean](Triple.lean) | Obstruction for two projections, three scalar implications | Symplectic normal form, rank of the Jacobian and perturbations |
| [Area.lean](Area.lean) | Scalar support uniqueness and spectral inequalities | Cone reduction, global equivalence, metric classification |
| [Total.lean](Total.lean) | Capsule gauge and the two linear projections | Simple gradients, convex extension, axisymmetric classification |
| [SpectrumAC.lean](SpectrumAC.lean) | Scalar moment bounds and endpoint identity | Trace estimate, compactness and ambient second variation |
| [ArcSupport.lean](ArcSupport.lean) | Sine estimate, finite weighted sum and scalar bounds | Infinite dual, localization, bounded frequency gaps and uniqueness test |
| [Drift.lean](Drift.lean) | Finite certificate implication, including shared-threshold rounding | Integer computation, connecting its outputs to the hypotheses, and the full moment region |
| [UniqueLaw.lean](UniqueLaw.lean) | Six scalar steps excluding a pair of small dual frequencies under the stated estimates | Contact argument, sampling, transport and numerical inputs |
| [Gap.lean](Gap.lean) | Translation algebra, scalar inequalities and dimension estimate under stated hypotheses | Existence of the dual, integration, density argument and matrix reduction |

The decimal interval is a computer-assisted hand proof. The Lean results do not certify its digits end to end.

### Optional search for new certificates

For the optional search, in an isolated environment use NumPy 2.2.5 and SciPy 1.15.3. The regenerated proposals can vary across platforms. The integer checkers evaluate them independently.

```sh
python3 drift_mini.py --generate mini-new.txt
python3 drift_relax.py relax-new.txt
python3 -S drift_second.py relax-new.txt
python3 drift_generate.py regenerated.txt.gz
python3 -S drift_verify.py regenerated.txt.gz
```

The two tracks share an interest in sharp inequalities for linear maps. Neither proof depends on the other.
