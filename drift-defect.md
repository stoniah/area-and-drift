# Can rough support boundaries change the high-frequency identity?

The uniqueness argument used an inequality between two constants $M$ and $K$. Here is a more precise conclusion. **Their difference is the mass of an atomless positive measure carried by a common boundary.** If the maximizing density has bounded variation, or if there are only countably many common boundary points, the two constants coincide. Even without those assumptions we get an exact limiting equality in uniform mean square.

This applies to the [directed network problem](drift-proof.md). A strict discrepancy would certify a complicated optimizer and would rule out even a countable boundary. Equality alone does not establish connected support.

## 1. The measure

Use [the uniqueness proof, sections 1–2](drift-unique.md) including its normalization $dm=dt/(2\pi)$. Write $g$ for the continuous even extension of half the maximizing density on the upper semicircle. Its Fourier coefficients $c_j$ are nonnegative and summable, with $G=g(0)$. For any optimal summable dual let $E(t)=R(|t|)$ be its reflected nonnegative slack. We have $gE=0$ and $e_n=\widehat{E''}(n)$ bounded by a constant $B$. Indeed
$$
 e_n=\lambda_n-C-J(-1)^n-\widehat r(n),\qquad C=u_1/\pi,\quad r\in L^2,
$$
where $J$ is the other seam coefficient in [the parity proof](drift-parity.md), $\lambda_0=0$ and $\lambda_j=j^2a_{|j|}u_{|j|}/2$ otherwise. Set
$$
 L_n=\sum_j c_j\lambda_{n-j},\qquad
 M=\Gamma-\sum_{j\ge1}j^2a_jc_j,\qquad K=CG.
$$

**Claim.** There is an even positive finite measure $\tau$ with
$$
 \widehat\tau(n)=\sum_j c_j e_{n-j}= L_n-K-\widehat{gr}(n),
 \qquad \tau(\mathbb T)=M-K .
$$
It is supported in $Z=\partial\{g>0\}\cap\partial\{E>0\}$.

Indeed define $\Delta_h E=(E(\cdot+h)-2E+E(\cdot-h))/h^2$. The measures $g\Delta_h E\,dm$ are nonnegative. Their Fourier coefficients converge to the indicated convolution by dominated convergence, since the multiplier relative to $E''$ is $\operatorname{sinc}^2(nh/2)$ and $\sum c_j<\infty$. The seam at $\pi$ disappears since $g(\pi)=0$. The calculation at $n=0$ in the uniqueness proof gives exactly $M-K$. Thus the masses are bounded as $h\to0$, and convergence on trigonometric polynomials gives weak convergence to a positive measure. On every neighborhood where either function vanishes identically, the measures vanish on compact subsets for sufficiently small $h$. The remaining points are in both closures, and continuity and $gE=0$ put them in both boundaries. This argument avoids multiplication of an arbitrary distribution by a continuous function.

## 2. Why no atoms survive

At any $x\in Z$ we have $\sum_j c_j e^{ijx}=0$. Average $\widehat\tau(n)e^{inx}$ over $0\le n<N$. In the summand indexed by $j$ the change of index $k=n-j$ shifts the averaging interval by $-j$. Replacing that interval by the original one costs at most $2B\min(1,|j|/N)$. The resulting common average is multiplied by $g(x)=0$. Thus
$$
 \left|\frac1N\sum_{n=0}^{N-1}\widehat\tau(n)e^{inx}\right|
 \le 2B\sum_j c_j\min(1,|j|/N)\ \longrightarrow\ 0 .
$$
The left side tends to $\tau(\{x\})$ by bounded convergence of the normalized geometric sums. Hence $\tau$ has no atoms. In particular a countable common boundary forces $\tau=0$. An analogous bound for mass within $1/N$ of $x$ follows by averaging over differences of two independent uniform indices in the same interval. The same shift cost applies conditionally on the second index. The resulting kernel is the squared modulus of a normalized geometric sum and is at least $\cos^2(1)$ there.

**Unconditional consequence.** We have
$$
 \lim_{N\to\infty}\ \sup_{m\in\mathbb Z}
 \frac1N\sum_{n=m}^{m+N-1}|L_n-K|^2=0 .
$$
The measure $\eta=\tau+gr\,dm$ is finite and atomless. Write $|\widehat\eta(n)|^2$ as a double integral, average, and take absolute values. The bound is the integral against $|\eta|\otimes|\eta|$ of $|N^{-1}\sum_{k=0}^{N-1}e^{ik(x-y)}|$, independent of $m$. It tends to zero by dominated convergence since the diagonal has measure zero. This is the classical Wiener argument. It controls arbitrarily placed long intervals. It does not imply pointwise convergence for an arbitrary atomless measure.

## 3. Sufficient conditions for exact equality

Parseval and bounded $e_n$ give $\|\Delta_hE\|_2=O(|h|^{-1/2})$. Indeed sum $\min(1,16/(nh)^4)$ over nonzero integers. Let $U_h$ consist of points with $g(t)>0$ for which either $E(t+h)$ or $E(t-h)$ is positive. Only these points contribute. Thus
$$
 0\le M-K\le C_0\liminf_{h\downarrow0}
 h^{-1/2}\|g\,\mathbf1_{U_h}\|_2 .
$$
Every point in $U_h$ has $g(t+h)=0$ or $g(t-h)=0$. The indicators tend pointwise to zero by continuity of $g$ on its positive set. Each of the following is sufficient for $M=K$ and hence $L_n\to K$ as $|n|\to\infty$.

* **Bounded variation of $g$.** Each signed translation difference has $L^1$ norm $O(h)$ by integration of its variation measure and supremum norm $o(1)$ by uniform continuity. Its squared $L^2$ norm is $o(h)$. On $U_h$ at least one of the two differences has magnitude $g(t)$.
* **Half a derivative in mean square.** If $\sum |n|c_n^2<\infty$ then the same translation estimate follows by dominated convergence using $|e^{inh}-1|^2/h\le 2|n|$.
* **Square-root growth at the zeros.** If $g(t)\le A\,\operatorname{dist}(t,\{g=0\})^{1/2}$, then the restricted squared norm is at most $A^2 h\,m(U_h)=o(h)$. Even a bound $O(h^\alpha)$ on $U_h$ suffices when $m(U_h)=O(h^{1-d})$ and $2\alpha>d$.

These estimates are related to the [Beurling–Pollard synthesis criterion, Shulman and Turowska, section 4](https://arxiv.org/pdf/math/0508165#page=9). The proof here uses the actual crossing sets. No general spectral synthesis theorem is needed. The assumptions above have not been proved for this optimizer. The [analytic singularities](drift-knots.md) are compatible with all three regularity conditions.

This is a hand proof. The defect measures are defined for each summable optimal dual separately. It remains open here whether a positive defect is possible.

[BoundaryDefect.lean](BoundaryDefect.lean) checks finite complex cancellation, the uniform shift bound including truncation at the interval length, and the finite square estimate behind the bounded-variation implication. The measure limit, translations on the circle and regularity implications are hand arguments.
