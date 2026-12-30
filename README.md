# Quadratic area and directed networks

Two independent research notes with proofs, exact arithmetic checks and partial Lean formalizations. These are AI-assisted research drafts. The results need independent review. Priority is unresolved.

## 1. Can four planes behave like one direction?

**Yes, even with an area norm from a positive definite inner product.** In four dimensions the four normalized first variation matrices in the [counterexample](atomic.md) are projections of rank two. Their mean is exactly $\operatorname{diag}(2,0,0,0)$. This contradicts the rank inequality asked about in [Question 11.8 of *Geometry of the Atomic Condition*, v1](https://arxiv.org/pdf/2607.22782v1#page=46). The example extends to planes of dimension $k$ in dimension $k+2$ for every $k\ge2$.

[Quadratic area and projections](area.md) gives a four-dimensional spectral criterion for projecting onto each plane without increasing the area of parallelograms. Applied to the classical Busemann–Straus example it gives the exact threshold $\varepsilon=1$. Contracting a prescribed norm on *every* exterior vector is a stronger requirement. The counterexample does not answer Question 11.4 about totally convex norms.

## 2. How much asymmetry can a directed network have?

For a nonzero real matrix $B$ with nonpositive off-diagonal entries and positive semidefinite symmetric part, let $w$ be the complex numerical radius and use the spectral norm. Then

$$
 \|(B-B^\top)/2\| \le \Gamma w(B) \le \Gamma \|B\|,\qquad
 0.6335452519558\le\Gamma\le0.6335452522501 .
$$

The same constant is sharp for both denominators. Examples include balanced directed Laplacians and $I-P$ for doubly stochastic $P$.

* [The exact circle reduction](drift-proof.md) identifies the closure of the numerical values with a constrained Fourier moment region. Mixtures of cyclic shifts suffice to reach the closure.
* [The dimension gap](drift-nonattainment.md) proves by hand that **no finite matrix attains the limit**. The best gap in dimension $n$ has order $1/n^2$. Every maximizing circle probability has bounded density. The exact density and uniqueness remain open here.
* [The interval certificate](drift-checks.md) and [independent arithmetic implementation](drift-audit2.md) explain the computer-assisted enclosure and the comparison with rate-normalized generator spectra.

## Reproduction

Run from the repository root with Python 3.11. The following needs only the standard library. The included integer sequences are synthetic mathematical proof certificates. No observations or external data are used.

```sh
python3 -S verify.py
```

This checks the four planes using exact fractions, checks both Fourier witnesses with a fixed-point FFT, and repeats the latter checks with a chirp transform using exact decimal polynomial multiplication. The last step is the most memory intensive. For just the geometric example run `python3 -S atomic_check.py`.

### Lean 4

Install Lean through elan, then run the following with network access for the initial mathlib dependency and cache. Lean and mathlib are pinned to 4.37.1.

```sh
lake exe cache get
bash check-lean.sh
```

Each file prints axiom dependencies. The four files report 41 statements in total. The scope of these checks is limited.

| File | Machine-checked part | Main steps outside Lean |
| --- | --- | --- |
| [Atomic.lean](Atomic.lean) | Definiteness, simple coordinates, energy, averaged formula for every test matrix | Identification with the geometric first variation and lifting |
| [Area.lean](Area.lean) | Scalar support uniqueness and spectral inequalities | Cone reduction, global equivalence, metric classification |
| [Drift.lean](Drift.lean) | Finite certificate implication, including shared-threshold rounding | Integer computation, connecting its outputs to the hypotheses, and the full moment region |
| [Gap.lean](Gap.lean) | Translation algebra, scalar inequalities and dimension estimate under stated hypotheses | Existence of the dual, integration, density argument and matrix reduction |

The decimal interval is a computer-assisted hand proof. The Lean results do not certify its digits end to end.

### Optional search for new certificates

Only this step uses third-party Python packages. In an isolated environment use NumPy 2.2.5 and SciPy 1.15.3. The regenerated proposals can vary across platforms. The integer checkers evaluate them independently.

```sh
python3 drift_relax.py relax-new.txt
python3 -S drift_second.py relax-new.txt
python3 drift_generate.py regenerated.txt.gz
python3 -S drift_verify.py regenerated.txt.gz
```

The two tracks share an interest in sharp inequalities for linear maps. Neither proof depends on the other.
