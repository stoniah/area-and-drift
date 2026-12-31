# The lower threshold is locally sharp for every direction

> **Later result.** The [complete power classification](power-signs.md) addresses the remaining trace question in four dimensions. Statements of open cases below describe this earlier stage.


For two very close planes in four dimensions, how much information about the difference between them survives the scalar atomic test? Throughout the undecided lower interval of powers, **every sufficiently close pair passes**. At the endpoint the usual quadratic bound fails. There is a sharp quartic bound instead, and only finitely many planes can lose the quadratic bound. This includes pairs unrelated by a diagonal stretch.

## 1. Statement

Use the area given by the $\ell_p$ norm of the six coordinate minors. Let $P_p(T)$ be the normalized first-variation projection onto the two-plane $T$, and
$$
 G_p(T,U)=2-\operatorname{tr}(P_p(T)P_p(U)).
$$
The [trace formula](power-trace.md) expresses this as $1-AB+DQ$ for unit Plücker vectors in signed complementary pairs $(12,34),(13,-24),(14,23)$. Write $\rho$ for the Euclidean matrix distance between orthogonal projections. Set $p_0$ by $2^{1-p_0/2}=2p_0-1$, with $p_0=1.167278434\ldots$.

Let $\mathcal E$ be the finite set of planes whose three complementary products are proportional to $(1/2,1/2,-1)$ up to permutation, with equal absolute entries within each pair. A common negative factor is allowed. Distance to this set is denoted by $e(T)$.

**Theorem.** There are constants $\epsilon,c>0$ such that for $p_0\le p\le7/5$ and $\rho(T,U)<\epsilon$,
$$
 G_p(T,U)\ge c\,\rho(T,U)^2\left[p-p_0+e(T)^2+e(U)^2\right]. \tag{1}
$$
In particular at $p_0$ this gives a uniform lower bound by a positive constant times $\rho^4$ locally, since sufficiently near a common exceptional plane the two distances sum to at least $\rho$, and away from these planes the bound is quadratic. The fourth power cannot be improved. For every $1<p<p_0$ there are arbitrarily close pairs with **negative** gap. Those examples follow from the same computation in section 4.

This is a hand proof for the local test. A nonpositive gap for a separated pair in the lower interval is still possible on present evidence.

## 2. Tangent form and the exceptional set

Use smooth local charts for the Grassmannian, and choose a local sign for the $p$-unit representative $t$. Let $J$ swap partners, $g_i=|t_i|^{p-2}t_i$, $\lambda=g^\top Jg/2$, $a=p-1$, $b=p/2$, $k=2^{1-b}$. At a point with all coordinates nonzero the coefficient of order two for a one-sided variation with velocity $v$ of the unit representative is
$$
 H_t(v)=a\sum_i |t_i|^{p-2}v_i^2-\lambda v^\top Jv . \tag{2}
$$
Indeed, for two nearby unit representatives write $d=t-u$ and let $g,h$ be their gradients. Then $D=-d^\top Jd/2$, $Q\to2\lambda$ and
$$
 1-AB=d^\top(g-h)-(1-A)(1-B).
$$
Both $1-A$ and $1-B$ have zero first derivative by unit normalization. This proves (2). For symmetric chart endpoints $w\pm r l$, where $|l|=1$, the order-two coefficient is $4H_t(v)$ with $v$ the derivative at $w$ in direction $l$.

Write the absolute products in pairs as $xz,(1-x)z,z$, $0<x\le1/2$. Simple vectors have this form up to ordering and signs. The two-by-two arithmetic-geometric mean bound in (2) gives
$$
 H_t(v)\ge (a-|\lambda|z^{1-b})\sum_i |t_i|^{p-2}v_i^2 .
$$
Here $z$ is the largest product and the exponent $1-b$ is positive. Write the two absolute entries in pair $i$ as $\sqrt{z w_i}\exp(\pm c_i)$ with $w=(x,1-x,1)$. Then
$$
 |\lambda|z^{1-b}=
 \frac{x^a+(1-x)^a-1}{2\sum_i w_i^b\cosh(pc_i)}
 \le \frac{k-1}{2}.
$$
For the last inequality put $D(x)=1+x^b+(1-x)^b$. The function
$$
 R(x)=x^a+(1-x)^a-1-(k-1)D(x)
$$
vanishes at $1/2$ and has derivative
$$
 [x^{b-1}-(1-x)^{b-1}]
 [a(x^{b-1}+(1-x)^{b-1})-(k-1)b].
$$
The second bracket is bounded below by $2a(1-b)>0$ since $k-1\le 2a$ and each power is at least one. Thus $R$ is strictly increasing on $(0,1/2)$ and has strictly negative second derivative at $1/2$. In particular the loss in the ratio from its maximum controls $(x-1/2)^2$ locally and uniformly in $p$. Adding the cosh terms controls $\sum_i c_i^2$ locally because the numerator is strictly positive near $x=1/2$.

Since $a-(k-1)/2\ge p-p_0$, the quadratic coefficient for the symmetric chart is bounded below near each exceptional point by
$$
 \kappa(p-p_0+e(T(w))^2) . \tag{3}
$$
Here $\kappa>0$ is uniform, and $(x-1/2,c_1,c_2,c_3)$, keeping the two smaller pairs in fixed order rather than sorting them, are smooth chart coordinates with smooth inverse in a neighborhood of each exceptional point. The estimates extend by symmetry to $x>1/2$. Coordinate distances and the projection distance are locally comparable, and the immersion into unit representatives has a uniformly positive minimum stretch in compact subcharts. These facts also show strict positivity in every direction off this finite set or above $p_0$.

At an exceptional point at $p_0$, equality for a nonzero vector in (2) requires the two smaller pairs of components of $v$ to vanish, since they have strictly smaller products. In the largest pair the diagonal weights coincide. Equality selects the one-dimensional direction of *opposite logarithmic changes* in that pair, because its product has sign opposite to $\lambda$. This direction is tangent to the normalized simple cone. Choose the log chart just described, so the two null directions on the chart unit sphere are exactly the two choices of sign on the last coordinate.

## 3. Zero coordinates

Near a plane with a zero coordinate, $\lambda=0$ at the plane because the other two products cancel. This case does not require differentiating the singular power. Take nearby representatives with matching orientations and put $L=d^\top(g-h)$. Then
$$
 L\ge a|d|^2,\quad 1-AB\ge L(1-L/4),\quad |D|\le |d|^2/2.
$$
The first estimate follows by the scalar secant bound on $[-1,1]$ including zero. The second follows from $A+B=2-L$. As both planes approach the original plane, $L,Q\to0$, uniformly for the compact interval of powers by continuity. The gap therefore has a quadratic lower bound. The map from unit representatives to orthogonal projections is Lipschitz here by first normalizing to Euclidean length and using the skew matrix formula for the orthogonal projection. This proves (1) near these diagonal points.

## 4. The fourth-order term on the null line

At each exceptional point use the two unnormalized representatives with the smaller four absolute entries fixed at $1/\sqrt2$ and change the largest pair from $(1,-1)$ to $(e^{\pm r},-e^{\mp r})$. Coordinate sign changes and a simultaneous change of all product signs preserve the gap. These are precisely the symmetric chart endpoints in the null direction. Multiplying $G$ by the product of the two $p$-norms to power $p$ gives, by direct substitution,
$$
 16\sinh r\sinh(ar)[\cosh r\cosh(ar)+k]
 -8\sinh^2r[k^2-\cosh(2ar)] .
$$
The normalizing denominator is $4(k+\cosh(pr))^2$. The quadratic coefficient of the numerator is $16a(1+k)-8(k^2-1)$, negative exactly below $p_0$ in the range $1<p<2$. At $p_0$, substituting $k=1+2a$ gives the quartic coefficient
$$
 \frac{8a}{3}\,[2-k+6a+a^2(4+k)]>0. \tag{4}
$$
The endpoints have distance comparable to $r$. This proves sharpness.

## 5. Why other directions cannot spoil the quartic bound

The gap for symmetric endpoints is smooth in $(w,l,r,p)$ near these finitely many configurations and even in $r$ by the trace identity. Its Taylor expansion is
$$
 A(w,l,p)r^2+B(w,l,p)r^4+O(r^6)
$$
with a locally uniform remainder. Near the exceptional null directions at $p_0$, the coefficient $B$ stays strictly positive by (4) and continuity. In combination with (3), the gap dominates a positive constant times
$$
 r^2\big[p-p_0+e(T(w))^2+r^2\big].
$$
Each endpoint has distance to the exceptional set at most $e(T(w))+O(r)$. This gives (1). At every other nonzero-coordinate configuration at $r=0$ the coefficient $A$ is strictly positive, giving a local quadratic estimate. For uniformity, any sequence contradicting (1) at distances tending to zero has a subsequence converging to a common plane and a limiting power. Use section 3 if a coordinate vanishes there. Otherwise work in one chart and extract a limiting unit direction. The two preceding alternatives both give a contradiction. This completes the proof.

## 6. Consequences and limits

* **Narrow distributions of planes satisfy the rank test.** Uniformly in the stated interval, any nonpoint probability supported in a sufficiently small ball has average first variation of rank greater than two. To see this, weight by area and normalize, giving an average $B$ of the first-variation projections. If the support shrinks to a single plane in a sequence of putative exceptions, compactness and continuity make $B$ tend along a subsequence to a rank-two projection. Eventually the rank is at least two. If it is two, its image $V$ tends to the same plane, for instance by following two independent columns. Then $\operatorname{tr}(P_p(V)B)=\operatorname{tr}B=2$, contradicting the integral of (1). This is AC for measures with sufficiently small support diameter.
* **A first obstruction below $7/5$ must be a separated pair.** In fact the global USAC interval extends some positive distance below $7/5$. Use (1) on close pairs and compactness plus the [strict global result at $7/5$](power-trace.md) on the rest. No numerical improvement is asserted. If global strictness holds at $p_0$, the quartic bound there is automatically global after adjusting its constant.
* The argument does not prove a global rank condition for arbitrary mixtures throughout the lower interval. The local fourth-order computation alone would miss nonsymmetric variations. The estimates for moving midpoints in sections 2 and 5 address this issue.

## 7. Context and checks

Compare the global question about integrands satisfying AC in [Geometry of the Atomic Condition](https://arxiv.org/abs/2607.22782), and the quadratic quantitative test in [De Rosa, Firester and Tsiamis, v2](https://arxiv.org/abs/2609.20459v2). A local fourth-power estimate does not give their uniform quadratic estimate or a regularity theorem for varifolds. The [projection calculation](power-window.md) already identifies the critical exponent and exceptional tangent line. The extra steps here are the positive fourth-order term and control as the midpoint, direction and exponent vary together. Priority remains unresolved.

[PowerLocal.lean](PowerLocal.lean) checks the derivative factorization and sign, the critical coefficient, the zero-coordinate lower bound from the secant estimates and the midpoint implication from a uniform Taylor remainder. Run **python3 -W error -B power_local.py** with mpmath 1.3.0. The [script](power_local.py) independently evaluates the six-coordinate gap with 95 decimal digits, checks the predicted coefficient and the sign below threshold, and stresses 600 moving configurations. The results are numerical diagnostics. Compactness, the expansion and the Grassmannian argument are hand proofs.
