# Exactly which powers admit area-decreasing projections in four dimensions?

> **Later result.** The [complete power classification](power-signs.md) addresses the remaining trace question in four dimensions. Statements of open cases below describe this earlier stage.


Take the six signed coordinate areas of a parallelogram in $\mathbb R^4$ and measure their $\ell_p$ norm. For which $1<p<\infty$ can one project onto **each** two-plane by a linear map without increasing this area?

**Answer.** Precisely
$$
 \boxed{p_0\le p\le4},\qquad 2^{1-p_0/2}=2p_0-1,\qquad 1<p_0<3/2 .
$$
Throughout this interval the projection is unique at each plane and strictly decreases area on every other plane. The lower endpoint is included. Outside the interval some plane has no such projection. Two distinct planes then have the same first-variation kernel, which violates the atomic condition AC. In particular **every $p>4$ already fails AC in the smallest nontrivial dimension**. This strengthens the [earlier example at $p=12$](plucker.md). It does not assert a rank drop below two, which is impossible here.

The result gives an exact range for the projection question and for kernel injectivity. Within the window these are necessary conditions for AC. At $p=2$ and [at $p=4$](quartic-atomic.md) we have the full scalar atomic condition. The [trace theorem](power-trace.md) gives SAC throughout $[7/5,4]$. The remaining lower portion of the projection window is unresolved here. See section 8 for the earlier counterexample of De Rosa, Firester and Tsiamis above four.

## 1. Simple support and the three products

Use coordinates in the pairs $(12,34)$, $(13,-24)$, $(14,23)$. The minus sign is part of the coordinate convention. Let $J$ swap the entries of each pair. A nonzero vector $t$ in these six coordinates represents a parallelogram exactly when $t^\top Jt=0$, the Plücker equation. Write $w_1,w_2,w_3$ for the three products within pairs. Thus $\sum w_i=0$. The same condition tests a simple covector.

Normalize $\|t\|_p=1$. Put $g_i=\operatorname{sgn}(t_i)|t_i|^{p-1}$, interpreted as zero at zero. The only possible normalized supporting **simple** covector is
$$
 s=g-\lambda Jt,\qquad
 \lambda=\tfrac12 g^\top Jg
        =\sum_{j=1}^3\operatorname{sgn}(w_j)|w_j|^{p-1}. \tag{1}
$$
Indeed first variation forces agreement with $g$ on the tangent hyperplane to the simple cone, so the difference is a multiple of $Jt$. The simplicity equation for $s$ then gives (1) since $g^\top t=1$. Conversely $s^\top t=1$ and $s$ is simple. It defines projection onto the plane of $t$ along its annihilator. The induced map on exterior squares is $u\mapsto t(s^\top u)$. Therefore the precise test is $|s^\top u|\le\|u\|_p$ on simple inputs, with strictness off the target plane. This is the same first-variation argument as for [quadratic areas](area.md). If a pair product vanishes, the other two cancel so $\lambda=0$ and strictness follows directly from Hölder.

Hereafter assume all entries nonzero. After changing every product sign together if needed and permuting the pairs, their magnitudes are $x,y,z$ with $0<x\le y$, $z=x+y$ and the largest sign opposite the other two. Thus
$$
 1=\sum |t_i|^p\ge 2(x^{p/2}+y^{p/2}+z^{p/2}),\qquad
 |\lambda|=|z^{p-1}-x^{p-1}-y^{p-1}|. \tag{2}
$$
Equality in the first estimate requires equal absolute entries within each pair.

## 2. A local test that detects both failures

On the slice $s^\top u=1$ of the simple cone, $t$ is a critical point of $\sum_i |u_i|^p/p$. For a tangent vector $v$ with $v^\top Jt=g^\top v=0$ the second derivative on the slice is
$$
 (p-1)\sum_i |t_i|^{p-2}v_i^2-\lambda v^\top Jv . \tag{3}
$$
This follows by differentiating the two constraints twice along a curve. The two constraint gradients are independent since their pairings with $t$ are zero and one, so every tangent direction is realized. A negative value yields a strict projection failure. Positivity on every nonzero vector follows, pair by pair, if
$$
 |\lambda| < (p-1)\min_j |w_j|^{(p-2)/2}. \tag{4}
$$
For the examples below we can start with **unnormalized** products $x,y,-z$, using signed square roots with equal magnitudes within each pair. Put $D=2(x^{p/2}+y^{p/2}+z^{p/2})$. After rescaling the vector to unit norm, comparison with the contribution in (3) from a pair of raw product magnitude $m$ amounts to comparing
$$
 |z^{p-1}-x^{p-1}-y^{p-1}|
 \quad\text{with}\quad (p-1)D m^{(p-2)/2}. \tag{5}
$$
In a positive pair choose the two entries of $v$ to be $1,-1$, and in a negative pair choose $1,1$, using zero elsewhere. With the positive entries of $t$ first, these directions meet both tangent conditions. Select the positive pair for $\lambda<0$ and the negative one for $\lambda>0$. Then a larger left side in (5) makes (3) negative.

* If $p>4$, take $x=\epsilon$, $y=1-\epsilon$, $z=1$ and use the smallest positive pair. The left side divided by $\epsilon$ tends to $p-1$, while the right side divided by $\epsilon$ tends to zero since $(p-2)/2>1$. Thus every such power fails.
* If $1<p<p_0$, take $x=y=1/2$, $z=1$ and use the negative pair. The failure inequality is $2^{2-p}-1>2(p-1)(1+2^{1-p/2})$. Factoring the left side gives exactly $2^{1-p/2}>2p-1$. The decreasing exponential crosses the increasing line once, at about $1.16728$. The previous [rotation example](plucker.md) gives a weaker threshold of about $1.13014$. Here the path changes the two largest entries. For instance replace $1,-1$ by $e^v,-e^{-v}$, preserving simplicity. The raw supporting value is $D+2(1+\lambda_{\rm raw})(\cosh v-1)$ where $\lambda_{\rm raw}=(2^{2-p}-1)/D$, while the raw area to the power $p$ is $D+2(\cosh(pv)-1)$. Their normalized comparison gives the same threshold.

A strict failure gives a second stationary plane with the same kernel by maximizing the projection ratio over planes. Their averaged first variation is a rank-two projection, so AC fails. By adding common coordinate axes and unused rows as in [the earlier construction](plucker.md), failure holds for every $2\le k\le n-2$ at the indicated powers. The [collision lift](collision-lift.md) also gives actual rank loss in larger dimensions from these strict failures.

## 3. Direct strict support for $2\le p\le4$

For $p>2$ the mean value theorem gives
$$
 |\lambda|\le(p-1)x z^{p-2}\le 3x^{(p-2)/2}z^{p/2}.
$$
The second step uses $x\le z$ and $p\le4$. Also $x^{p/2}+y^{p/2}\ge z^{p/2}/2$ by convexity, so $3z^{p/2}\le1$ by (2). In fact $|\lambda|<x^{(p-2)/2}$ since the first inequality is strict. The matrix
$$
 H=\operatorname{diag}(|t_i|^{p-2})-\lambda J
$$
is positive definite by its two-by-two blocks. It has $Ht=s$ and $t^\top Ht=1$. For simple $u$, Cauchy in this metric gives
$$
 |s^\top u|^2\le u^\top Hu=\sum |t_i|^{p-2}u_i^2\le\|u\|_p^2
$$
by Hölder. Equality in the first inequality requires proportional vectors. At $p=2$ take $H=I$.

## 4. A sharp reduction at smaller powers

For $1<p<2$ let $a=p-1$, $b=p/2$, and $h=x/z\in(0,1/2]$. Here the minimum in (4) occurs at $z$. By (2) it suffices to show
$$
 h^a+(1-h)^a-1 < 2a\left(1+h^b+(1-h)^b\right). \tag{6}
$$
Indeed multiplying by $z^{p-1}$ and using (2) gives the desired bound for $|\lambda|$. The difference of the two sides increases strictly up to $1/2$. Its derivative is
$$
 a\left[h^{b-1}-(1-h)^{b-1}\right]
   \left[h^{b-1}+(1-h)^{b-1}-2b\right]>0
$$
in the interior because $a-1=2(b-1)$ and $b<1$. At $1/2$, (6) reduces to the strict reverse of the lower-endpoint failure in section 2. Thus for $p_0<p<2$ every critical point with all coordinates nonzero is a nondegenerate local minimum. At $p=p_0$ degeneracy is possible only for $x=y$ and equality in (2). Up to unit normalization there are only finitely many such vectors, by the pair magnitudes and signs.

## 5. From local to global, including the endpoint

Fix any nonzero simple covector $s$ and consider the slice of simple vectors with $s^\top u=1$. In a basis adapted to the two factors of $s$ this is the graph chart over a fixed two-plane. Each vector is the wedge of the columns of a frame with identity top block and arbitrary real two-by-two bottom block. The function $\|u\|_p^p/p$ is $C^1$ and proper on these four graph coordinates since the mixed coordinates contain every graph entry. At a critical point, normalize the bivector to unit norm. The fixed covector after positive rescaling is exactly (1) by the tangent condition. The local analysis above therefore applies to **all** critical points. Those with a zero entry are strict global minimizers by Hölder, with at most one such point per slice. To see the scaling explicitly, if $F(t)=1$ in the unit normalization and $s_0$ is the fixed slice covector, the normalized objective is $s_0/(s_0^\top t)$. The slice and its unit-normalized version differ by dilation, which preserves the type of the critical point.

For $p_0<p<2$, all critical points are strict local minima. There can be only one. For clarity, if two exist, join them by continuous paths and take the infimum of the maximum value along the path. This level is finite and strictly above both endpoint values by the positive barriers on small spheres. The critical points at that level form a compact set of isolated strict minima, hence are finite. Enclose them in disjoint small balls with boundary values strictly above the level, missing both endpoints. Near-optimal paths cannot enter these balls. A small closed band about the level outside the balls is compact and has no critical point after reducing the bandwidth. It admits a bounded locally Lipschitz descending vector field with derivative of the function at most $-1$ there. For instance choose constant descent directions on small neighborhoods and a smooth partition of unity, cutting off in a slightly larger regular band away from the endpoints and balls. Flow for a short time to lower a near-optimal path below the infimum, a contradiction. This argument uses only $C^1$ regularity, including at a zero coordinate.

At $p_0$ weak projection contractivity follows by continuity from larger powers at each fixed pair of planes, using (1) for the normalized covector. Thus **every** critical point is a global minimum on its slice. Section 4 makes all but finitely many potential exceptions isolated. Any critical point with a zero coordinate already rules out another. Otherwise the compact minimum set consists of isolated regular points and finitely many other points. If two minima exist and one is isolated use a small sphere at that one in the preceding path argument. The resulting level is strictly above the common minimum, so no critical points occur there and the same deformation contradicts its definition. If there are no isolated minima, the set is finite and nonempty, an impossibility. This proves strictness at the endpoint.

## 6. Which area test is answered?

The proof decides projection on **actual parallelograms**. Contracting the given norm on the entire exterior space is stronger. At a simple input any norm-one simple support of the given differentiable norm must be its gradient $g$. Equation (1) shows this fails whenever $\lambda\ne0$, for instance for products $1/2,1/2,-1$ with $p\ne2$. Thus the all-plane test on the full prescribed exterior norm holds only at two. Within the projection window, [the extension argument](strict-support.md) instead gives some strictly convex, totally convex extension agreeing on simple vectors.

This is a hand proof. The equivalence of simple supports and projections is classical, see [Álvarez Paiva and Thompson 4.26–27](https://library.slmath.org/books/Book50/files/02AT.pdf#page=28). The failure for every $p>4$ gives a range of counterexamples to the numerical suggestion in [De Rosa and Tione, Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26). The distinction between total convexity and the exposed condition is relevant to [Jakimiuk, Kolasiński and Leśniak, §§8 and 11](https://arxiv.org/pdf/2607.22782#page=34). Priority of the exact window is unverified.

## 7. A two-projection witness

In fact at every power outside the window two of the canonical projections can be alternated to **increase** area after one round trip. In a negative direction of (3) use a smooth simple curve through the plane with that initial tangent, staying away from zero coordinates. Normalize each representative $t(a)$ to unit area, and let $s(a)$ be (1). The function $f(a,b)=s(a)^\top t(b)$ equals one on the diagonal, with $\partial_b f(a,a)=0$. Negativity of (3) gives $\partial_b^2 f(0,0)>0$ because before normalization we could take the curve in the slice of constant projected value. Continuity gives a neighborhood of positive second derivative. Hence $f(0,b)>1$ and $f(b,0)>1$ for small nonzero $b$. Their product is the eigenvalue of the induced round trip on the exterior line of the initial plane.

At $p=6$ there is an exact rational example with unnormalized paired coordinates
$$
 t=(5,5,12,12,13,-13),\qquad u=(11/2,50/11,12,12,13,-13).
$$
For an input $v$ write $Z=\sum v_i^6$, $g_i=v_i^5$ and $s_v=(g-(g^\top Jg)/(2Z)\,Jv)/Z$. This covector has $s_v^\top v=1$. The product $(s_t^\top u)(s_u^\top t)>1+1/25000$. It is independent of the two normalization scales. See also [the spectral interpretation](atomic-switching.md).

[PowerWindow.lean](PowerWindow.lean) checks simple completion in paired coordinates, positivity and strict support from the two-by-two inequalities, the algebraic sign of the derivative in (6), the threshold factorization and the rational two-letter example. The geometric reduction, real-power inequalities, second variation and endpoint argument are hand proofs. Run **python3 -W error -B power_window.py** with NumPy 2.2.5 and mpmath 1.3.0. The [script](power_window.py) tests six explicit violations, including $p=1.15$ and $p=4.1$, and 55,000 random comparisons inside the window. Floating-point comparisons are diagnostics. The example at $p=4.1$ has a relative increase of order $10^{-39}$, illustrating how easily a finite search can miss this obstruction.

A second exact check in [window_audit.py](window_audit.py) constructs two actual four-by-two frames with those minors and computes their left inverses from row cofactors, independently of the simple-completion formula. The determinant gain is greater than $1/25000$ and the scalar atomic trace gap is strictly negative. Run **python3 -S -W error -B window_audit.py** with the standard library.

## 8. Prior counterexample and what it already implies

[De Rosa, Firester and Tsiamis, Remark 2, v2](https://arxiv.org/pdf/2609.20459v2#page=30) already refute SAC for **every** $p>4$ using two nearby graphs. Their result predates this note. Although failure of SAC alone need not show failure of AC, their actual pair also yields the latter by the following short argument.

In our order of coordinates their unit-determinant graphs have unnormalized vectors
$$
 t=(1,1,r,-2r,d,-d),\qquad u=(1,1,2r,-r,d,-d),\qquad d=\sqrt{1-2r^2}.
$$
Write $Z=\sum|t_i|^p=\sum|u_i|^p$ and $g_i=|t_i|^{p-2}t_i$. Then $t^\top Ju=-r^2$ and
$$
 g^\top u-Z=-(2^{p-1}-1)r^p,\qquad
 \frac{g^\top Jg}{2Z}
 =\frac{1-(1-2r^2)^{p-1}-(2r^2)^{p-1}}{Z}
 =\frac{p-1}{2}r^2+o(r^2).
$$
Hence $(g-(g^\top Jg)/(2Z)\,Jt)^\top u>Z$ for all sufficiently small $r>0$ when $p>4$. This is a strict projection failure by (1), so maximization gives the kernel collision. The two displayed graphs themselves need not have identical kernels. Thus the upper-side obstruction follows directly from their construction and the projection argument. The exact lower threshold and the positive projection interval require further work. See the [trace estimate](power-trace.md) for a positive result on part of the interval.
