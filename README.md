# Area, projections and directed networks

Two independent lines of research with proofs, exact arithmetic checks and partial Lean formalizations. These are AI-assisted research drafts. The results need independent review. Priority is unresolved.

## 1. How many planes can collapse to one direction?

**Three suffice, and two cannot.** In four dimensions the [three normalized first variations](atomic-three.md) are rank-two projections coming from a single positive definite quadratic area. Their mean is exactly $\operatorname{diag}(2,0,0,0)$. This contradicts the rank inequality asked about in [Question 11.8 of *Geometry of the Atomic Condition*, v1](https://arxiv.org/pdf/2607.22782v1#page=46). The [original four-plane example](atomic.md) gives the setup and the argument extending this to planes of dimension $k$ in dimension $k+2$ for every $k\ge2$.

**[Can any number of dimensions collapse to one?](weighted-faces.md)** Yes, even when area is the square root of a weighted sum of squared coordinate minors. In every dimension and codimension at least two there are strictly positive weights for which the convex hull of responses contains a neighborhood of a rank-one matrix within the trace hyperplane. The construction enlarges one off-diagonal entry at a time. The same multipliers of the minors work for all finite powers above one. The mixture may depend on the power.

**[How many planes are needed?](rank-one-size.md)** For $k$-planes in dimension $k+2$, with $k\ge2$, the minimum for a rank-one average is exactly $2+\lceil k/2\rceil$. The lower bound allows arbitrary projections and positive weights. The matching construction uses a single inner product and equal weights. It builds the projections first, then fits the area to their derivatives.

**[Why does a fourth plane make such a difference?](small-mixtures.md)** In ambient dimension at least $2k$, three $k$-planes always retain at least half the directions, but four can collapse to one. In general codimension $d\ge2$ the minimum rank for three is $\max(k-d,\lceil k/2\rceil)$. For $k\ge3$, four can reach rank one exactly when $\max(k-d,0)^2\le k+d$. Necessity allows arbitrary oblique projections. The matching examples come from a single quadratic area.

[Quadratic area and projections](area.md) gives a four-dimensional spectral criterion for projecting onto each plane without increasing the area of parallelograms. Applied to the classical Busemann–Straus example it gives the exact threshold $\varepsilon=1$. Contracting a prescribed norm on *every* exterior vector is a stronger requirement.

### Does strict area decrease guarantee the atomic condition?

**No, even with smooth positive curvature.** The atomic condition asks whether an average of first-variation matrices can have rank at most the plane dimension without being concentrated on one plane. In the [four-plane construction](strict-four.md) every plane has a projection that strictly shrinks the area of all other planes. Yet four planes give exactly the first variation of a fifth after normalization. The norm is smooth off zero, its square has positive definite Hessian there, and every nonzero simple vector has a simple norming gradient. This gives a proposed negative answer to [Question 11.4](https://arxiv.org/pdf/2607.22782v1#page=46) that survives imposing strict convexity.

**[Three planes suffice](strict-three.md)** for an average of rank exactly two. This failure persists under small changes of the area in four dimensions. Two planes cannot do it under strict projection decrease. The three-plane construction extends to every dimension and codimension at least two. This is a different failure from the quadratic example above, where the average rank actually drops below the plane dimension.

**Even the lower rank bound fails.** The [block construction](strict-block.md) combines small four-dimensional examples while preserving the projection property on arbitrary tilted planes. It gives a smooth strongly convex totally convex exterior norm for which an average of rank-$(2q+1)$ first variations has rank $2q$ in dimension $4q$ for all sufficiently large $q$.

**How close to perpendicular can the projections be?** Suppose every canonical projection decreases area and differs from the orthogonal projection by at most $\eta$ in operator norm. As $\eta$ tends to zero, the smallest plane dimension allowing any rank loss has [order $\eta^{-4}$](rank-order.md). The [stronger estimate](rank-stability.md) controls both the missing dimensions and how far the planes spread around the range of their average. The sum of fourth powers of the singular values of each projection error is the critical quantity. The proof covers approximate rank too.

**How can one verify all projections?** The [horizontal Hessian criterion](horizontal.md) tests locally Lipschitz first derivatives using a matrix of second derivatives at almost every plane. In the [smooth, nondegenerate case](horizontal-smooth.md) even a nonzero determinant suffices and gives a smooth strongly convex totally convex extension. At lower regularity [one area can have arbitrarily small clusters](strict-cusp.md) violating the rank condition despite strict projections and every Hölder exponent below one for its gradient.

### Do ordinary power norms of the coordinate areas work?

Take all coordinate minors of a frame, then measure that list with an $\ell_p$ norm. [De Rosa and Tione, Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26) raised a rank question for higher dimensions and described numerical evidence for a stronger property in dimension four. Here are the obstructions and the ranges we can prove.

**[Proposed complete classification for two-planes in four dimensions](power-signs.md).** Averaging first variations of different planes gives rank greater than two exactly in the range $p_0\le p\le4$, where $2^{1-p_0/2}=2p_0-1$ and $p_0$ is about 1.16728. The atomic, exposed and scalar atomic conditions all have that range. The uniform scalar and quadratic exposed conditions hold exactly for $p_0<p\le2$. This gives an explicit family for [Question 11.6](https://arxiv.org/pdf/2607.22782v1#page=46). The lower endpoint in general dimension remains open here.

**[The upper half of the two-plane problem in all ambient dimensions](gram-power.md).** For $2\le p\le4$ a mixture of distinct planes always gives a response of rank greater than two. The proof gives a strict trace inequality with sharp distance exponent $p$. For coordinate areas in dimension at least four, every $p>4$ fails. The positive result includes products of continuous measurement distributions and characterizes when a quadratic estimate is possible. Its key step is a positive matrix representation for the derivative after a change of basis. The proof is analytical.

**[What if each coordinate area has its own weight?](weighted-faces.md)** Above two a change of weights can preserve the atomic condition only when it amounts to rescaling the original axes. Otherwise three distinct planes have the same first-variation kernel. For dimension or codimension two this gives a classification by the exponent and elementary four-coordinate identities.

**[What changes with dimension below two?](angular.md)** Every $1<p\le1.241195$ fails both projection and atomic rigidity in sufficiently high dimension. The example uses weighted polygons. In particular $p=6/5$ works in four dimensions and fails in large dimensions. The same note gives the shorter proof of the projection estimate used for the sharp exponent above.

**[What if a mixture looks almost like a single plane?](recovery.md)** In four dimensions the third singular value of the average response bounds the spread of the planes with a sharp exponent. At $p_0$ it can take a fourth root to recover the spread. Below $p_0$ even an atomless mixture can give exactly the same response as a single plane.

**Why the lower endpoint matters.** The [local estimate](power-local.md) shows that the gap between two planes can be as small as a constant times the fourth power of the distance at $p_0$. Only finitely many planes admit this degeneracy. Combining local control with the new global strict inequality gives a sharp global fourth-power estimate.

**How to check the proof.** Start with [the projection theorem](power-window.md) for necessity and [the trace theorem](power-trace.md) for sufficiency on $[7/5,4]$. In the remaining interval the [midpoint reduction](power-center.md) and [orthant theorem](power-orthant.md) handle compatible signs. The [last step](power-signs.md) treats all other signs by separating the contributions of three complementary pairs of coordinates. Both sign arguments include finite integer comparisons with rational replays. The [diagonal orbit argument](power-orbit.md) is a separate special case. Earlier notes describe the gaps at the time of writing.

**Prior work on this family.** [De Rosa, Firester and Tsiamis, Theorem 1.2 and Remark 2](https://arxiv.org/pdf/2609.20459v2#page=3) proved the uniform scalar condition on a one-sided interval up to two in all dimensions and already disproved the scalar condition for every $p>4$. Their example also yields an expanding projection for every such power by [a short additional calculation in section 8](power-window.md), hence failure of the atomic condition. We missed this comparison in the first version of the projection note.

* [Two-planes in four dimensions](plucker.md) always satisfy the rank lower bound, as the authors proved. Their proof also works in larger ambient spaces for two-planes. Yet at $p=12$ two different planes can have the same first variation kernel. A rational inequality already disproves the stronger property suggested by the numerical experiments.
* [Rank really can drop in higher dimensions](plucker-rank.md). At $p=12$ an average of rank-33 projections in 64 dimensions has rank 32. The construction works for every fixed $p\ge6$ in sufficiently high dimension and codimension. The norm uses exactly the usual coordinate minors.
* [Every fixed power above four](plucker-haar.md) admits rank loss in sufficiently high dimension. The proof uses a random orthogonal matrix and a fixed point. Whether rank can drop anywhere in $[4/3,4]$ across all dimensions remains open here.
* [Three planes suffice](power-triple.md) for fixed $p\ge6$ in sufficiently high dimensions. An explicit regime at $p=1024$ has rank 384 instead of 385. This concerns the number of planes needed. The smallest dimension for failure is unknown here.
* [Small powers also fail](small-power.md). At $p=1.02$, averaging the responses of five-planes in eight dimensions can give rank four. Every power $1<p<4/3$ fails in sufficiently high dimension. Three equally weighted planes suffice there and [for every fixed power above four](haar-triple.md).
* [Positive results in any ambient dimension](rank-window.md) give the rank inequality for three-planes when $6/5\le p\le6$, four-planes when $4/3\le p\le4$ and codimension two when $11/10\le p\le11$. More generally an explicit neighborhood of two works for each fixed plane dimension or codimension. This covers the rank inequality alone.

**The fourth power satisfies the scalar atomic condition on two-planes.** The [Gram matrix proof](quartic-atomic.md) works in any ambient dimension. It also covers codimension two for ordinary coordinate minors and gives a new class of areas in arbitrary dimension via a convex minimization. A quantitative estimate separates distinct planes. The loss of quadratic separation for some measurements has an exact spanning criterion. A [different proof using harmonics](quartic-kernel.md) establishes the strict area projection property alone.

**How can we test the missing range?** [A projection test](collision-lift.md) lets us work in a smaller dimension. If the canonical projection onto even one plane increases the area of another plane, the rank inequality fails in some larger dimension at the same power. The proof uses a regular kernel collision, one extra line and cyclic direct sums. A separate topological argument turns non-strict projection inequalities into strict ones for real analytic areas.

**A limit on the concave barrier method.** The [rank-loss obstruction](barrier.md) rules out a proposed route to extending the [anisotropic Michael–Simon result of Firester and Tsiamis, Remark 2](https://arxiv.org/pdf/2608.31164v2#page=16) to all powers in all dimensions. The underlying inequality for rectifiable varifolds remains a separate question.

**Can the inequality hold while all projected barriers fail?** [Yes, in every dimension $2\le k<n$](barrier-split.md). For one smooth positive integrand every average retains at least $k$ directions. The [ambient rank theorem of De Philippis, Gennaioli, Pigati and Rindler](https://arxiv.org/pdf/2609.34573#page=4) therefore gives the Michael–Simon inequality under its stated hypotheses. But each projection lets us split the same finite probability into groups whose projected averages are singular. This defeats all positive sums of the specified concave barriers. The example uses large changes of first derivatives, with no assertion of convexity or the full atomic condition.

**How close to Euclidean can failure occur?** For $k$-planes in dimension $2k$, measure how far the preferred projections tilt away from perpendicular ones. There is an [exact threshold for arbitrary projection families](barrier-threshold.md) in operator norm. It is asymptotic to $1.659688/k$ (rounded). Even [smooth, uniformly elliptic examples](barrier-elliptic.md) can break the method just above that scale. They satisfy the uniform scalar atomic condition and come from strictly convex exterior norms whose squared-norm Hessians approach the Euclidean ones uniformly. An [analysis of all Schatten norms](barrier-spike.md) finds a transition between putting the tilt in one direction and spreading it equally. The limit laws used for random matrices are established results. The application to sharp barrier thresholds is a proposed result pending independent review.

**How much does concentration change the answer?** When measuring the square root of the sum of squared tilts, one bad direction is asymptotically worst. Its leading radius factor is about $1.3959$ in units of $1/\sqrt{k}$. [A two-column Gaussian integral](barrier-root.md) reduces the defining infinite random minimum to two ordinary integrals and certifies its parameter lies strictly between $.48$ and $.49$. The derivation also gives a two-by-two matrix distribution for testing a subtraction in one or two directions near the smallest real Wishart eigenvalues.

### What else follows for the atomic condition

* [Can the projections come from one area?](atomic-switching.md) For a continuous assignment of projections, a spectral test on finite products determines whether any common norm contracts their exterior actions. Every such norm induces the same area up to scale. Including partial shrinkages gives the non-strict scalar trace test.
* [The exact classification](atomic-spectrum.md) reduces a test over all distributions of planes to an eigenvalue inequality on every four-dimensional subspace. For positive quadratic two-areas, the atomic, exposed and scalar atomic conditions coincide. The **strict** spectral inequality characterizes both uniform scalar positivity and the quadratic exposed condition. This addresses a subclass of Questions 11.2 and 11.6.
* [A differentiable example with flat faces](atomic-total.md) gives the elementary obstruction in Question 11.4. A totally convex norm can have the same supporting functional along a family of planes.
* [Strictly decreasing projections](strict-support.md) characterize when **some** strictly convex, totally convex extension exists. This separates the area of actual parallelograms and higher-dimensional parallelotopes from the choice of a norm on arbitrary exterior vectors.
* [The Lewis-position theorem](lewis.md) gives a positive class in every dimension. Fit the largest ellipsoid with a fixed mean power of finitely many measured radii. For every $1<p<\infty$ the area satisfies the scalar atomic condition, and a change of coordinates gives a sharp lower estimate. A spanning test determines exactly when the original planes have uniform quadratic separation.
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
* [Networks with allowed vertex types](drift-graph.md) have a limiting numerical region governed by one classical graph parameter, the vector chromatic number. Class sizes are arbitrary. For an odd cycle of $q\ge5$ types, [the smallest optimal network](drift-minimal.md) needs $2q$ vertices with operator norm and just $q+1$ with numerical radius. For three colors the sizes are six and five. The best edge-budget order also holds for numerical radius.
* [Connected balanced networks](balanced-cycles.md) behave differently. With three colors and equal incoming and outgoing weights at each vertex, the possible sizes start at six for both normalizations. Nine vertices work only for numerical radius. We give all sizes for odd cycle and bipartite templates.
* [How many edges does this take?](drift-local.md) For the operator norm, the optimal deficit with $E$ available directed edges has order $1/(E+1)$. A network reaching the best dimension rate must be dense. The proof recovers the step law at individual vertices in weighted mean and shows that vertex phases approach the uniform distribution.
* [Why eigenvalues can miss the effect](drift-mixing.md) shows that the whole limiting region survives even if a doubly stochastic transition matrix becomes exactly uniform after finitely many steps. All its nontrivial eigenvalues are then zero. Normalization of the Laplacian is essential. [A polynomial estimate](drift-filter.md) improves the dependence on the number of steps and identifies the best order within a scalar approximation problem.
* [What does a fixed mixing deadline cost?](drift-causal.md) If the chain must forget its starting state in $r$ steps, the shortfall from the best possible ratio lies between $c r^{-2\kappa/(2+\kappa)}$ and $C r^{-1/101}$ with $\kappa=1/2+\arcsin(\Gamma)/\pi$. The lower exponent is about 0.529. The correct rate is open. The proof also attains the exact height with a nonnegative real jump satisfying all real-frequency tests. Every such optimum has infinite mean.
* [What does it cost to forbid backward jumps?](drift-tails.md) With either sign available an optimal real jump can be bounded by $2\pi$. Every nonnegative optimizer has a heavy tail at every scale. The bound also applies to nearly optimal laws, with an allowance for the shortfall and for the probability of a negative jump.
* [Can the jumps be kept short in both directions?](drift-reach.md) The smallest symmetric bound on the magnitude of an optimal real jump lies strictly above $3\pi/2$ and at most $2\pi$. Five Fourier contacts certify a lower bound even for nearly optimal laws with rare large jumps.
* [Can the actual jump lengths have different optimal laws?](drift-modes.md) Consecutive slack orders at even distance supply perturbations preserving the disk inequalities. Two extra density assumptions make them probabilities. Under a separate contact hypothesis, a rank-one spectral calculation shows why the odd distances cannot supply independent directions. Unconditional uniqueness of the jump law within one turn is open here.
* [Can the angle law be reconstructed from the unused tests?](drift-inverse.md) Under full contact there is one unknown zero per even gap. The integral equations for these zeros have a nonsingular derivative on every finite group at the true solution. Full contact and the full set of unused tests are still unknown. Independently of these assumptions, allowing slightly over one turn gives infinitely many optimal jump distributions, even with zero conditional means.
* [What does positivity contribute?](drift-signed.md) Allow negative mass only on the upper semicircle. The optimum reaches $2/\pi$ at an explicit budget, with a cubic deficit just below the transition. Restricting the location of negative mass gives a test for full contact. These are relaxed Fourier problems and a signed witness need not correspond to a network.
* [The interval certificate](drift-checks.md) and [independent arithmetic implementation](drift-audit2.md) explain the computer-assisted enclosure and the comparison with rate-normalized generator spectra.

### Which angles and Fourier tests matter at maximum rotation?

The [optimal support](drift-parity.md) contains more than 91 percent of the positive semicircle. Two sufficiently high Fourier orders at which the disk constraint is strict must differ by at least eleven if their parities differ. If the support is connected, the asymptotic frequency of parity changes recovers the endpoint. The [reflected walk argument](drift-dual-gap.md) also gives uniqueness of the summable dual weights in that case, and an unconditional completeness theorem for the unused tests. Whether the support is connected remains open here. A [38-weight witness](arc_short.py) suffices for a short alternative proof of uniqueness of the optimizing probability itself.

**How complicated is the optimal density?** [One analytic formula on the whole open interval is impossible](drift-knots.md). There must be at least two interior points where real analyticity fails. If the support is connected with an irrational endpoint in units of $\pi$, there are infinitely many. A description by finitely many analytic pieces extending through their endpoints would need at least five internal derivative jumps at the same odd order. This comes from studying the high Fourier orders where the disk constraints are strict. A [separate boundary estimate](drift-defect.md) shows that the remainder in the uniqueness argument is an atomless positive measure, zero for any optimizer of bounded variation.

**How smooth can the optimal angle density be?** [At least five interior points](drift-volterra.md) have no neighborhood with a square-integrable third derivative, even if the support has gaps. [The overlap argument](drift-roughness.md) uses two nonnegative functions which vanish wherever the other is positive. How fast their overlap grows under a shift imposes the regularity limit. The new fourth-order estimate gives a dichotomy. Either the slacks have infinite second moment or an uncountable set of points on the common boundary has poor regularity. Actual slope changes remain conditional.

**Can we say where it loses smoothness?** [A conditional location theorem](drift-interlace.md) gives at least four specific interior points. Take the last angle in the support, repeatedly add that angle and fold the result back to $[0,\pi]$ by reflection. The second through fifth such points must be singular if the dual inequality is an equality throughout the support interval. Connected support suffices. The same condition is equivalent to an interpolation formula which forces the zeros of two analytic functions to interlace the unused frequency orders, after accounting for the required integer zeros. Whether this condition holds remains open here.

**Which frequency tests have room to spare?** The [first three strict inequalities](drift-residues.md) occur at orders **3, 5 and 7**. The others through 7 are equalities. This holds without a support assumption. A sign estimate at every frequency sharpens the preceding conditional result. Under the same dual contact hypothesis there are no exceptions to interlacing, and the density cannot be twice continuously differentiable near the indicated points. A finite description by smooth pieces extending through their endpoints would require actual corners there.

### How much dissipation must accompany rotation?

For the same matrices, let $x+iy=v^*Bv$ for a complex unit vector $v$. The horizontal coordinate measures dissipation and the vertical coordinate measures rotation. The [sharp inequality](drift-parabola.md) is

$$
 y^2\le (4/\pi)\,w(B)\,x .
$$

Equality requires $y=0$. Even circulant Laplacians approach this coefficient. At unit numerical radius the leftmost possible horizontal coordinate at height $y$ is $\pi y^2/4+O(y^4)$ near zero in the closure. [The fourth-order coefficient oscillates](drift-oscillation.md). The unique limiting distribution after rescaling has an explicit Bessel density. This analytic result concerns a different extremum from the maximum height $\Gamma$.

[The full fourth-order formula](drift-phase.md) determines the oscillation by a one-variable convex minimization. Set $h=\pi |y|/2$. The set of subsequential limits of $(2x_{\min}(y)-2h^2/\pi)/h^4$ as $h$ goes to zero is exactly

$$
 \left[\frac1{2\pi},\,\frac{\pi^2+6}{3\pi^3}\right].
$$

The result accounts for the shift between the sampled integer frequencies and the contact frequencies of the limiting law. The infinite series comes with a truncation bound.

### What if each diagonal entry is capped?

[Two jump sizes suffice at infinitely many caps](drift-resonance.md). The leading dissipation coefficient at small rotation has an explicit efficiency envelope. Equality occurs at a discrete sequence labeled by odd integers $N\ge3$, with strict gaps in between. At each such cap there are infinitely many exact exposed points of the numerical region. An oriented $N$-cycle realizes them with numerical radius one and uses the fewest possible vertices. No finite operator contraction realizes any of these points. The cycle has constant diagonal, so the construction need not be a Markov Laplacian.

[The sharp small-rotation efficiency is also a global bound](drift-global.md) for every cap. With $C(M)$ the optimal real-line moment ratio, the entire normalized numerical region satisfies $y^2\le 2C(M)x$, strictly at nonzero height. [Only the odd resonances](drift-two.md) admit two-jump optimizers for $M>1/2$. The curve of optimal efficiency against the cap has a corner at every resonance.

[Three jump sizes are optimal at the even indices](drift-even.md). The first example has cap $(3+2\sqrt2)/8$ and efficiency $(1+\sqrt2)/4$. The optimal jumps are $1/2,1,3/2$. Every even index gives another corner interlaced with the odd ones. At any sufficiently close but different cap at least four jump lengths are necessary. The main scalar inequality for the upper bound is proved in Lean for every admissible real parameter.

[Why three lengths must share a common unit](drift-rank.md). Except at the odd caps, even arbitrarily many jumps with just one independent integer relation stay a positive distance below the best efficiency. [Equally spaced triples](drift-progressions.md) occur only at the even indices. The case of unequal gaps remains unresolved here.

**There is no upper bound on the number of lengths needed.** For every integer $n\ge2$, infinitely many exit-rate caps near one half have [exactly $n$ jump lengths in the unique optimum](drift-ladders.md). Even a small change of cap [forces more lengths](drift-lock.md). This is a result about the limiting efficiency problem. Whether a single cap strictly between one half and one forces infinitely many lengths remains open here.

**Near cap one there is an exact formula.** At $M=\cos^N(\pi/(2N))$, $N\ge3$, the [unique optimal law](drift-chebyshev.md) uses exactly $N-1$ lengths. The efficiency is $\cot(\pi/(2N))/N$. The mass for a prescribed consecutive list is classical. Our hand argument uses interpolation to compare efficiency across all real lengths. This gives a [quadratic loss near one](drift-endpoint.md) and [isolated support sizes](drift-grid-lock.md).

**A separate question asks how much mass can fit on at most $n$ positive lengths.** Through six, [skipping lengths cannot improve the consecutive construction](drift-sparse.md), using external lonely runner classifications and an exact rational certificate. For every fixed $n$, [the maximum is attained and algebraic](drift-finite-search.md). A short-relation bound reduces all optimizers up to scale to finitely many integer lists. The algorithm is finite, but its bounds are large. The seven-length optimum remains unresolved here.

**What determines the extra jumps?** Near the threshold two main lengths carry almost all the weight, yet their Fourier contributions can reinforce one another too much. A [sixth-order loss formula](drift-satellites.md) determines the first cost of correcting the peaks and the limiting positions and weights after folding about the center. A [slope formula](drift-corners.md) quantifies the corners at the exact grid solutions. Neither argument uses the numerical enclosure for the maximum height.

### Why four colors and five colors differ

[The chord theorem](drift-chord.md) solves the sharp bound when the allowed graph has vector chromatic number $2\le t\le t_*$, where $4<t_*<5$. For a four-color template the answer is $(1+\sqrt2)/4$. At five colors a constraint on the first Fourier coefficient rules out this construction. The optimum above the transition for finite $t$ remains open here.

The auxiliary problem asks how far a random point on a circle can move on average, measured by chord length, when a fixed share stays put and all cosine averages are nonnegative. It has a unique reflection-symmetric optimizer for each required share in $(0,1/2]$. As this share changes, the optimal value has a dense set of corners accounting for its entire curvature. A second parameter, the width of the gap around the starting point, determines whether finitely many angles suffice. [At the transition this width parameter is irrational](drift-crossing.md), so the unique maximizing law has infinitely many atoms. Whether any finite graph has exactly the transition value $t_*$ is a separate question.

### What can we prove beyond the transition?

[Four forced Fourier modes](drift-contacts.md) give the **whole right boundary** for vector chromatic number at least five. At every attainable height the rightmost numerical value in the closure lies on the unit circle. Every optimizer shares the same four complex moments of orders 1, 2, 4 and 6. Near-optimal networks satisfy quantitative versions. The proof combines a family of dual inequalities with an integer certificate, filtering the higher harmonics of finite test measures.

[The support theorem](drift-finite-gap.md) gives another restriction. At any finite graph parameter, nonzero steps in a maximizing law stay strictly inside the upper semicircle with gaps at both ends. At least another fraction $1/t$ of the probability besides the required atom must lie on a set of zero length. These results leave the full maximizing law and finite attainment beyond the transition open.

## Reproduction

Run from the repository root with Python 3.11. The following needs only the standard library. The included integer sequences are synthetic mathematical proof certificates. No observations or external data are used.

```sh
python3 -S verify.py
```

This checks the three-plane and four-plane configurations and derivative minors using exact fractions. It verifies the rational projection violation and the three finite rank-drop bounds for coordinate power norms. It checks the projected derivative at 27 finite examples and the three-plane power construction's endpoint inequalities and block formulas. It checks the small-power inequalities, complementary derivatives, projection sums and all 32 strict endpoint comparisons in the four-mode proof. It checks finite mixing powers and median weights in exact rational examples. It verifies the small uniqueness witnesses by direct sums. It also checks the high-precision Fourier witnesses with a fixed-point FFT and repeats those checks with a chirp transform using exact decimal polynomial multiplication. The last step is the most memory intensive. For just the small uniqueness inputs run `python3 -S drift_mini.py`. For the first geometric example run `python3 -S atomic_check.py`.

For the [hard-edge integral](barrier-root.md), run **python3 -S -W error -B barrier_root.py** for the integer certificate. The optional quadrature uses NumPy 2.2.5 and SciPy 1.15.3 with **python3 -W error -B barrier_root.py --float**. The independent reweighting simulations use NumPy 2.2.5 with **python3 -W error -B two_probe_check.py**.

For the coordinate power certificates alone run `python3 -S plucker.py --exact`. With NumPy 2.2.5 installed, run `python3 plucker.py` for independent derivative checks and `python3 drift_graph.py` for finite network constructions and numerical tests.

For the new numerical diagnostics run each of `balanced_cycles.py` (NumPy 2.2.5), `chord_test.py` and `chord_curvature.py` (NumPy 2.2.5 and SciPy 1.15.3), and `crossing_test.py` (mpmath 1.3.0) with `python3 -W error -B`. These test finite examples, linear programs, a slowly converging curvature series and conjugation identities.

For the new rank and Fourier results, run `python3 -S disk_active.py` for the integer proof alone, `python3 -S small_power.py` for an added direct floating-point derivative test, and `python3 rank_window.py` and `python3 disk_audit.py` with NumPy 2.2.5 for numerical checks of the rank estimates and a separate frequency scan.

With NumPy 2.2.5 and SciPy 1.15.3, run **python3 -W error -B parabola_check.py** and **python3 -W error -B collision_lift.py** for numerical checks of the Bessel solution, signed perturbation and rank construction. The two proofs do not depend on these numerical outputs.

Run **python3 -W error -B edge_phase.py** with NumPy 2.2.5 and SciPy 1.15.3 to evaluate the asymptotic correction. For independent numerical checks of the fourth-power projection curvature run **python3 -W error -B quartic_kernel.py** with NumPy 2.2.5.

Run **python3 -W error -B quartic_atomic.py** and **python3 -W error -B drift_resonance.py** with NumPy 2.2.5 and SciPy 1.15.3 for the Gram trace identity, direct fourth-power derivatives, oriented cycles and sampled Fourier envelopes.

Run **python3 -S -W error -B window_audit.py** for the exact rational projection and third-resonance angle checks. The numerical diagnostics **python3 -W error -B power_window.py** and **python3 -W error -B drift_two.py** use NumPy 2.2.5 and mpmath 1.3.0.

Run **python3 -W error -B power_trace.py** for the separate trace and projection checks with NumPy 2.2.5.

Run **python3 -W error -B drift_even.py** for the three-jump tests with NumPy 2.2.5 and mpmath 1.3.0.

For three and four planes run **python3 -B -W error small_mixtures.py** with SymPy 1.14.0. It checks seven projection sums exactly and computes the full quadratic form for four-planes in seven dimensions.

For the minimum number of planes run **OPENBLAS_NUM_THREADS=1 python3 -B -W error rank_one_size.py** with NumPy 2.2.5 and SymPy 1.14.0. This builds exact Gram matrices in dimensions five and six and tests larger projection sums numerically. For the signed Fourier relaxation run **python3 -B -W error drift_signed.py** with NumPy 2.2.5 for grid and interval diagnostics.

For the weighted rank-one examples and kernel collision run **python3 -S -B -W error weighted_faces.py** with Python 3.11 or later. This checks exact rational averages. For the phase equations run **OPENBLAS_NUM_THREADS=1 python3 -B -W error drift_inverse.py** with NumPy 2.2.5 and SciPy 1.15.3. This compares two curvature matrices on a finite approximation.

For the all-dimensional two-plane trace theorem run **python3 -B -W error gram_power.py** with NumPy 2.2.5, SciPy 1.15.3 and SymPy 1.14.0. For the real-jump modes run **OPENBLAS_NUM_THREADS=1 python3 -B -W error drift_modes.py** with NumPy 2.2.5 and SciPy 1.15.3. These are numerical diagnostics.

For the arbitrary-dimensional projection theorem run **python3 -B -W error angular.py**. It checks the polynomial signs by exact arithmetic and runs separate numerical checks. For the inverse estimates run **python3 -B -W error recovery.py**. Together these use NumPy 2.2.5, SciPy 1.15.3, SymPy 1.14.0 and mpmath 1.3.0.

The first ten commands use the standard library. They verify the long positive interval, residue bounds, renewal estimate, smaller support witness, exact-mixing comparisons and the geometric subdivision. The two geometric checks each include an integer comparison and a rational replay. The two real jump checks use the contact test above and the full network certificate. The remaining programs are diagnostics with NumPy 2.2.5. The shrinking-chart check also uses SymPy 1.14.0. Their numerical samples do not certify the universal geometric bounds or the topology of the optimal support.

~~~sh
python3 -S -W error -B drift_bluestein.py
python3 -S -W error -B drift_arc.py
python3 -S -W error -B drift_residues.py
python3 -S -W error -B drift_volterra.py
python3 -S -W error -B arc_short.py
python3 -S -W error -B drift_causal.py
python3 -S -W error -B orthant_recheck.py
python3 -S -W error -B sign_recheck.py
python3 -S -W error -B drift_tails.py
python3 -S -W error -B drift_reach.py
python3 -W error -B tail_check.py
python3 -W error -B block_check.py
python3 -W error -B rank_order_check.py
python3 -W error -B rank_stability.py
python3 -W error -B drift_knots.py
python3 -W error -B barrier_split.py
python3 -W error -B drift_interlace.py
python3 -W error -B barrier_threshold.py
python3 -W error -B barrier_spike.py
~~~

The following commands check the new geometric identities with SymPy 1.14.0, the sparse certificate and relation cutoffs with the standard library, and the contact and quadrature diagnostics with NumPy 2.2.5 and mpmath 1.3.0. The certificate is a table of integer proof witnesses. Its regeneration is optional and uses SciPy 1.15.3 as described in [the sparse proof](drift-sparse.md).

~~~sh
python3 -W error -B strict_check.py
python3 -S -W error -B sparse_verify.py
python3 -S -W error -B relation_bounds.py
python3 -W error -B drift_chebyshev.py
~~~

The grid system, alias comparisons, polynomial root tests and local geometry calculations can be run with the following commands. Use mpmath 1.3.0 and NumPy 2.2.5. The optional final optimization also uses SciPy 1.15.3. Floating-point searches are diagnostics.

~~~sh
python3 -W error -B drift_ladders.py
python3 -W error -B drift_grid_roots.py
python3 -W error -B drift_corners.py
python3 -W error -B drift_progressions.py
python3 -W error -B power_local.py
python3 -W error -B power_orbit.py
python3 -W error -B power_center.py
python3 -W error -B trace_search.py
~~~

Optional symbolic Jacobian checks use SymPy 1.14.0. Run each of `atomic_three.py`, `atomic_fixed.py` and `atomic_robust.py` with Python. Run `python3 atomic_spectral_test.py` with NumPy 2.2.5 for floating-point tests of the spectral theorem. Additional floating-point checks use `python3 -W error drift_local_check.py` with NumPy 2.2.5 and `python3 -W error lewis_check.py` with NumPy 2.2.5 and SciPy 1.15.3. None of the floating-point tests is used as a proof.

### Lean 4

Install Lean through elan, then run the following with network access for the initial mathlib dependency and cache. Lean and mathlib are pinned to 4.37.1.

```sh
lake exe cache get
bash check-lean.sh
```

Each file prints axiom dependencies. The 74 files report 575 statements in total. The scope of these checks is limited.

| File | Machine-checked part | Main steps outside Lean |
| --- | --- | --- |
| [Atomic.lean](Atomic.lean) | Definiteness, simple coordinates, energy, averaged formula for every test matrix | Identification with the geometric first variation and lifting |
| [Triple.lean](Triple.lean) | Obstruction for two projections, three scalar implications | Symplectic normal form, rank of the Jacobian and perturbations |
| [BlockArea.lean](BlockArea.lean) | Eigenvalue bounds, curvature absorption, mixture and finite Jensen obstruction | Uniform block estimates and the exterior norm construction |
| [EllipticBarrier.lean](EllipticBarrier.lean) | Matrix repair, mass and balance, trace estimate, tilt threshold algebra, rank-one and transition tests | Orbit averaging, hard-edge limits, smooth construction |
| [EdgeRoot.lean](EdgeRoot.lean) | Exponential and gamma bounds, angular monotonicity and two determinant identities | Random matrix laws, integration and integer program |
| [SignedArc.lean](SignedArc.lean) | Three disk tests, reflection estimates and penalty algebra | Periodic estimate, measure duality and exact grid ceiling |
| [PhaseInverse.lean](PhaseInverse.lean) | Finite contact formula, curvature sign implication and splitting checks | Spectral factorization, inverse theorem, complex analysis and sampling |
| [LiftModes.lean](LiftModes.lean) | Derivative estimate, split and finite resolvent identities | Integral inverse, sampling, spectral completeness and positivity of actual laws |
| [Reach.lean](Reach.lean) | Eighth multiplier, finite differences and contradiction margins | Fourier duality, real-line probability, interpolation and grid check |
| [FractionalTail.lean](FractionalTail.lean) | Contact-loss, fractional projection and scale comparisons | Integral transform, polynomial positivity, probability and tail bounds |
| [CausalClock.lean](CausalClock.lean) | Nilpotent phase compression, lens geometry, distortion implications, Fourier signs and clock algebra | Conformal and polynomial estimates, jump construction and asymptotic rates |
| [VolterraTest.lean](VolterraTest.lean) | Bootstrap and order-seven improvement, exponential and finite sum bounds, overlap and index tests | Numerical enumeration, renewal analysis, localization and the limit measure |
| [Roughness.lean](Roughness.lean) | Impossibility of simultaneous moment cancellation, finite differences and frequency overlap | Renewal, Fourier localization and boundary arguments |
| [ResidueSigns.lean](ResidueSigns.lean) | Envelope argument, finite remainder, low-frequency tests, paired poles, moment sign | Rational certificate, Fourier series and smoothness conclusions |
| [Interlace.lean](Interlace.lean) | Signed kernel, moment division and propagation of a finite cosine bound | Critical sampling, infinite series and singularity transfer |
| [BarrierSplit.lean](BarrierSplit.lean) | Group weights, strict margins, finite recombination and trace gap | Orbit averages, convex separation, smooth realization and lift |
| [KnotCount.lean](KnotCount.lean) | Consecutive zeros, translated blocks and counting | Analytic localization, periodic reduction and dual averaging |
| [BoundaryDefect.lean](BoundaryDefect.lean) | Complex cancellation, interval shifts and a square estimate | Weak limits, atomlessness and regularity consequences |
| [RankOrder.lean](RankOrder.lean) | Angle errors, scalar trace bounds and exact negative endpoint formula | Principal frames, determinant comparisons and chart construction |
| [RankStability.lean](RankStability.lean) | Partial rotation, trace identities and final polynomial inequality | Graph estimate, Schatten comparisons and averaging |
| [Area.lean](Area.lean) | Scalar support uniqueness and spectral inequalities | Cone reduction, global equivalence, metric classification |
| [Total.lean](Total.lean) | Capsule gauge and the two linear projections | Simple gradients, convex extension, axisymmetric classification |
| [SpectrumAC.lean](SpectrumAC.lean) | Scalar moment bounds and endpoint identity | Trace estimate, compactness and ambient second variation |
| [Plucker.lean](Plucker.lean) | Stretch inequality and root, kernel equations, graph average, rank estimates and three finite integer certificates | Differential identities, group average, minor bounds, probability and asymptotics |
| [GraphRegion.lean](GraphRegion.lean) | Vector coloring inequality, mode bounds, finite variance and scalar tests for split cycles | Graph duality, Fourier realization, optimal sizes and matrix reductions |
| [HaarRank.lean](HaarRank.lean) | Matrix identities, cancellation and radius estimate | Random minor estimates, geometric derivative and fixed point |
| [PowerTriple.lean](PowerTriple.lean) | Determinant, finite bounds and scalar existence given continuity and bounds | Walsh symmetries, minor estimates and direct sums |
| [BalancedCycles.lean](BalancedCycles.lean) | Sign law and two scalar block estimates | Equality cases and Fourier decomposition |
| [Chord.lean](Chord.lean) | Sine comparison, finite convolution, disk inequalities and slope identities | Limiting measures, completeness of exponentials and curvature analysis |
| [Crossing.lean](Crossing.lean) | Sine identity, tail and scalar bounds, contradiction | Cyclotomic conjugation, recurrence and product estimates |
| [SmallPower.lean](SmallPower.lean) | Trace and gain inequalities, explicit examples and scalar existence | Matrix averaging, minor estimates and asymptotic argument |
| [HaarTriple.lean](HaarTriple.lean) | Noncommutative block expansion, cancellation and scalar norm estimate | Orthogonal moments, gradients, fixed point and rank |
| [RankWindow.lean](RankWindow.lean) | Hyperbolic inequality, finite pairing estimate and explicit thresholds | Exterior contraction, Lewis position, trace tests and complex interpolation |
| [FiniteGap.lean](FiniteGap.lean) | Frequency coefficient, support inequality and asymmetry | Measure duality, translations and singular mass |
| [DiskContacts.lean](DiskContacts.lean) | Interpolation implication, stability, variance and arc inequalities | Integer verification, duality and realization |
| [Parabola.lean](Parabola.lean) | Taylor estimates, the inner interval of the loss bound, interpolation algebra and two perturbation steps | Transform pair, supporting measure, outer intervals and limiting argument |
| [CollisionLift.lean](CollisionLift.lean) | Operator kernel containment, row formula and dimension gap | Local parametrization, topology, fixed point and geometric realization |
| [EdgePhase.lean](EdgePhase.lean) | Exact scalar maximin over integer offsets, shift and second-order identities, high-frequency square bound | Analytic sampling estimates, construction and convergence |
| [QuarticKernel.lean](QuarticKernel.lean) | Determinant identity, moment substitution, least squares and curvature inequalities | Harmonics, change of basis and local-to-global argument |
| [QuarticAtomic.lean](QuarticAtomic.lean) | Finite Gram identity, cube positivity, least squares and the quantitative trace bound under the six balance equations | Basis selection, derivatives, geometric interpretation, uniform criterion and general construction |
| [Resonance.lean](Resonance.lean) | Finite dual estimate with equality support, two-jump algebra, terminal vertex and label bounds | Measures, all-frequency estimates, irrationality, matrix and circulation arguments |
| [PowerTrace.lean](PowerTrace.lean) | Scalar reduction, rational inequalities and signed group bound given block estimates | Trace identity, real powers, derivation of the block estimates and geometric consequences |
| [EvenJump.lean](EvenJump.lean) | The trigonometric inequality in section 3 and exact equality set on the whole half-line | Peak analysis, application to measures, corners, interlacing and isolation |
| [RankPhase.lean](RankPhase.lean) | Support exclusion, phase inequality for unequal multipliers and single-pattern curvature step | Duality, torus reduction, remaining phase cases and uniform gap |
| [Horizontal.lean](Horizontal.lean) | Matrix differentiation identities, horizontal tests, trace and support estimates | Local to global argument, regularity, smooth extension |
| [FourPlanes.lean](FourPlanes.lean) | Simple support determinant, radial root, four projections, patch bounds and Schur derivative terms | Full Hessian estimates, global area, perturbation and dimension extension |
| [ChebJump.lean](ChebJump.lean) | Trigonometric and hyperbolic signs, reflection and alias estimates | Interpolation remainder, contour integral, uniqueness and isolation |
| [SparseJump.lean](SparseJump.lean) | Weighted certificate implication, tent and packing algebra | Classification, particular rational witnesses and limiting argument |
| [ShortRelations.lean](ShortRelations.lean) | Sine and correlation inequalities, attenuations and two-disk estimate | Lattice transfer, finiteness and attainment |
| [JumpLadder.lean](JumpLadder.lean) | Alias signs and splitting, coefficient signs under the recurrences and Basel bound, finite variance collapse, scale and slope implications | Moment limits, interpolation, uniform positivity, isolation and corner widths |
| [JumpProgression.lean](JumpProgression.lean) | Scalar peak and derivative tests | Global peak count and compactness argument |
| [SmallMixtures.lean](SmallMixtures.lean) | Three-projection half-rank lower bound and splitting identities | Commutator count, sharpness and simultaneous realization |
| [RankOneSize.lean](RankOneSize.lean) | Abstract lower bound for the factored mean, nullity transfer, construction identities | Input factorization and eigenvalue, quotient geometry, common exterior norm |
| [WeightedFaces.lean](WeightedFaces.lean) | Graph variations, block identities, balancing, convex bounds | Real powers, weight construction, separation and rank conclusions |
| [GramPower.lean](GramPower.lean) | Real-power tangent bound, finite tensor positivity, diagonal sign, paired trace gap and absorption | Frame normalization, binomial series, derivative representation and geometric conclusions |
| [Angular.lean](Angular.lean) | Fourier sign induction, scalar mixed sums and limit, projection gap and polynomial sign | Frame normalization, Fourier expansion, variations and symbolic simplification |
| [Recovery.lean](Recovery.lean) | Finite dispersion and inverse implications, folded blocks and scalar collision algebra | Singular values, stability of kernel and planes, hyperbolic functions and asymptotics |
| [SignTrace.lean](SignTrace.lean) | Three-pair implication, capping, price, monotonicity and factor bounds | Geometric reduction, real powers, integer certificate and replay |
| [Orthant.lean](Orthant.lean) | Square gain, slope clipping, interval minimization step and final small-region comparison | Real powers, geometric reduction, finite boxes and rational verification |
| [PowerCenter.lean](PowerCenter.lean) | Midpoint and trace algebra, affine and chord estimates, balancing and sign compensation | Moment interpolation, series and the plane reduction |
| [PowerOrbit.lean](PowerOrbit.lean) | Balancing, numerical margins and the trace implication from the scalar estimate | Orbit reduction and hyperbolic estimates |
| [PowerLocal.lean](PowerLocal.lean) | Critical coefficient, signs, secant and midpoint estimates under stated hypotheses | The Taylor expansion, uniformity and rank consequence |
| [PowerWindow.lean](PowerWindow.lean) | Simple completion, strict support under block hypotheses, threshold algebra and an exact expanding round trip | Real-power inequalities, second variation, global argument and switching equivalence |
| [GlobalParabola.lean](GlobalParabola.lean) | Disk deletion, trigonometric loss, endpoint test and scale comparison | Compactness, frequency interpolation, optimality and realization |
| [TwoJumps.lean](TwoJumps.lean) | Variance, cubic and quintic comparisons, affine mixing and rational margins | Phase constraints, trigonometric bounds, Jensen and corners |
| [Lewis.lean](Lewis.lean) | Hyperbolic and tight-frame estimates, two-sided comparison under scalar sum hypotheses | Geometric trace conversion, ellipsoid optimization and the uniformity criterion |
| [ArcParity.lean](ArcParity.lean) | Scalar inequalities, parity, separation, reflected walk and finite cancellation | Entire functions, numerical inputs, convolution and dual recovery |
| [ArcSupport.lean](ArcSupport.lean) | Sine estimate, finite weighted sum and scalar bounds | Infinite dual, localization, bounded frequency gaps and uniqueness test |
| [Drift.lean](Drift.lean) | Finite certificate implication, including shared-threshold rounding | Integer computation, connecting its outputs to the hypotheses, and the full moment region |
| [UniqueLaw.lean](UniqueLaw.lean) | Six scalar steps excluding a pair of small dual frequencies under the stated estimates | Contact argument, sampling, transport and numerical inputs |
| [LocalLaw.lean](LocalLaw.lean) | Residuals, row identities, finite sums and scalar bounds | Short-arc recovery with variable mass, transport and edge count |
| [Mixing.lean](Mixing.lean) | Stochastic lifting and exact power identity given the factors | Clock, polynomial norm estimate and convergence |
| [MedianFilter.lean](MedianFilter.lean) | Scalar median, ellipse and circular-target estimates | Fourier estimates and lifting rate |
| [Gap.lean](Gap.lean) | Translation algebra, scalar inequalities and dimension estimate under stated hypotheses | Existence of the dual, integration, density argument and matrix reduction |

The decimal interval is a computer-assisted hand proof. The Lean results do not certify its digits end to end.

### Optional search for new certificates

For the optional search, in an isolated environment use NumPy 2.2.5 and SciPy 1.15.3. The regenerated proposals can vary across platforms. The integer checkers evaluate them independently.

```sh
python3 disk_generate.py new-witness.txt
python3 drift_mini.py --generate mini-new.txt
python3 drift_relax.py relax-new.txt
python3 -S drift_second.py relax-new.txt
python3 drift_generate.py regenerated.txt.gz
python3 -S drift_verify.py regenerated.txt.gz
```

The two tracks share an interest in sharp inequalities for linear maps. Neither proof depends on the other.
