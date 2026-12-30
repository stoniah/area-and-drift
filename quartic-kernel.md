# Every two-plane admits a strict projection for the fourth power

Measure a parallelogram by taking all its signed coordinate areas, raising them to the fourth power, summing and taking the fourth root. **Every two-plane, in any ambient dimension, admits a linear projection that strictly decreases this area on every other two-plane.** The same holds for codimension two and the fourth powers of the corresponding maximal minors.

The issue is genuine. [At the twelfth power](plucker.md) this already fails in four dimensions. Here the proof needs only the first and third angular harmonics of a cubic, a two-dimensional least squares bound, and an argument turning critical points into global minima. The result gives kernel injectivity, a necessary test for the atomic condition. A [separate proof by Gram matrices](quartic-atomic.md) now gives the full scalar atomic condition in this setting. It also gives a positive example for the question of simple supporting covectors in the spirit of [Busemann and Straus](https://msp.org/pjm/1960/10-1/pjm-v10-n1-p03-p.pdf) and [Álvarez Paiva and Thompson, 4.26–27](https://library.slmath.org/books/Book50/files/02AT.pdf#page=28).

## 1. Statement and critical points

For a full-rank real $n$ by $k$ matrix $X$, put
$$
 F(X)=\left(\sum_{|I|=k}|\det X_I|^4\right)^{1/4},
 \qquad L_X=(\nabla_X\log F)^\top,\qquad P_T=XL_X,\quad T=\operatorname{im} X .
$$
By [first variation](plucker.md), $L_X X=I$ and $P_T$ is independent of basis. For $k=2$ or $n-k=2$ we claim
$$
 F(P_T Y)<F(Y)\quad\text{for every frame }Y\text{ on a plane different from }T . \tag{1}
$$
In the two-plane case one may also replace $F(X)$ by $F(AX)$ for any fixed injective linear measurement map $A$ into any finite-dimensional coordinate space. Indeed the projection onto $AT$ has image in $\operatorname{im}A$, so one can restrict it and pull it back. A contractive projection is necessarily the first variation projection by differentiating at equality.

Fix any $(n-2)$-plane $K$ and parametrize complements by graphs over one fixed complement with identity top block. The function $F^4$ on these graphs is smooth and proper. Indeed it dominates a positive multiple of the fourth power of ordinary Euclidean area in the adapted coordinates by finite-dimensional norm equivalence, and these minors include every graph entry. Critical points are precisely the planes $T$ with $\ker P_T=K$, by varying the two columns independently in $K$.

We show that every such critical point is a **strict local minimum**. This implies uniqueness. For detail, a proper smooth function bounded below on Euclidean space, all of whose critical points are isolated strict local minima, has only one critical point. Follow its negative gradient. Trajectories are trapped in compact sublevels and exist for all positive times. Every accumulation point is critical, since the function decreases to a limit and the forward trajectory of any accumulation point must keep that value by continuity of the flow. Choose a small ball about such a point whose boundary has values strictly higher than its minimum. Once the trajectory comes sufficiently close it cannot leave that ball. Applying this to arbitrarily small balls gives convergence. The basin of each minimum is open **provided the point is isolated among critical points**. In the proof here isolation follows separately as explained in Section 4. Then take the ball small enough to contain no other critical point. The disjoint open basins cover the connected domain, proving uniqueness.

If the plane of $Y$ is transverse to $K=\ker P_T$, right-normalize its frame to the graph coordinates. Projection along $K$ then sends it exactly to the graph frame for $T$. Uniqueness of the minimum gives (1). Failure of transversality makes the projected area zero.

## 2. First and third harmonics

Rechoose the basis of $T$ so the nonzero rows of the two-column frame are $l_i X_i$ with $l_i>0$ and $X_i=(\cos\theta_i,\sin\theta_i)^\top$. With probabilities $w_i=l_i^4$ we can arrange
$$
 \sum_i w_i=1,\qquad \mathbb E e^{2i\theta}=0,\qquad
 \mathbb E e^{4i\theta}=z\in[0,1].
$$
Use [Lewis position](lewis.md) at power four, rescale both columns together and rotate. The area used throughout is the ordinary fourth power of the minors. A change of column basis just scales the objective by a positive constant and sends the allowed variations bijectively to the new ones.

Write $X$ for a random unit row and $Z$ for the variation of that row divided by $l_i$. Ignore zero rows for the moment. Let $(Y,V)$ be an independent copy of $(X,Z)$. Write $D=X\wedge Y$ for the planar determinant. Apart from a fixed factor of two, the objective at displacement $h$ is
$$
 \mathbb E\big[D+h(Z\wedge Y+X\wedge V)+h^2 Z\wedge V\big]^4 .
$$
At a critical graph consider **any** variation whose two columns lie in $K$. Postmultiplication of this variation by any two by two matrix is allowed as well. Hence
$$
 \mathbb E\, Z(3X+z\,JX_3)^\top=0,
 \qquad X_3=(\cos3\theta,\sin3\theta)^\top,\qquad J=\operatorname{diag}(1,-1).
$$
Indeed, condition on the first observation. Expanding $\sin^3(\phi-\theta)$ into first and third harmonics yields
$\mathbb E_Y[D^3(Z\wedge Y)]=Z^\top(3X+z JX_3)/8$.
Apply this also with any linear transform of $Z$. Terms involving zero rows have zero first derivative and cannot affect the identity.

Put
$$
 M=\mathbb E Z X^\top,\qquad
 N=\mathbb E Z X_3^\top=\begin{pmatrix}t+a&b-s\\b+s&t-a\end{pmatrix}.
$$
Thus $M=-(z/3)NJ$.

## 3. Second variation

Consider the second derivative of the displayed expectation divided by eight. It equals
$$
 H=\tfrac12\mathbb E\left[3D^2(Z\wedge Y+X\wedge V)^2+2D^3(Z\wedge V)\right].
$$
Write $A=\mathbb E D^2(Z\wedge Y)^2$. The determinant relation
$$
 (Z\wedge Y)(X\wedge V)=D(Z\wedge V)-(Z\wedge X)(V\wedge Y)
$$
gives
$$
 H=3A+4\mathbb E D^3(Z\wedge V)-3\mathbb E D^2(Z\wedge X)(V\wedge Y).
$$
The cubic expectation equals $(3\det M-\det N)/2$. This uses the identity $\mathbb E[(U\wedge U')(Z\wedge Z')]=2\det\mathbb E ZU^\top$ for independent copies, with $U=X$ or $X_3$. For the last term put $W=Z\wedge X$. Since $2D^2=1-\cos(2\phi-2\theta)$, twice the last expectation is
$$
 (\mathbb E W)^2-(\mathbb E W\cos2\theta)^2-(\mathbb E W\sin2\theta)^2
 =(2zb/3)^2-(1-z/3)^2s^2-(1+z/3)^2t^2.
$$
The three moments follow by product-to-sum and the formula for $M$. Substituting gives the exact expression
$$
 H=3A-\tfrac12(1-z)^2t^2-\tfrac12(1+z)^2s^2+
   (2+2z^2/3)a^2+2b^2 . \tag{2}
$$

There is enough positive curvature in $A$ to cover both negative terms. Set $R=X\cdot Z$. By conditioning on $(X,Z)$ and using the second and fourth moments of $Y$,
$$
 4A=\mathbb E\left[R^2+
 \tfrac{1+z}{2}(X_1Z_1-X_2Z_2)^2+
 \tfrac{1-z}{2}(X_2Z_1+X_1Z_2)^2\right].
$$
For example expand $2D(Z\wedge Y)$ in $1,\cos2\phi,\sin2\phi$. These functions are orthogonal with squared norms $1,(1+z)/2,(1-z)/2$. Also
$$
 \mathbb E R\cos2\theta=(1-z/3)t,\qquad
 \mathbb E R\sin2\theta=-(1+z/3)s .
$$
When $z<1$, the squared norm of the orthogonal projection of $R$ onto those last two harmonics gives
$$
 4A\ge\mathbb E R^2\ge
 \frac{2(1-z/3)^2}{1+z}t^2+
 \frac{2(1+z/3)^2}{1-z}s^2
 \ge (1-z)^2 t^2+(1+z)^2 s^2 .
$$
The scalar inequality is $(1+u)(1-u)^2\le2(1-u/3)^2$ for $-1\le u\le1$. The difference is $1-u/3+u^2(11/9-u)>0$.

Thus $H\ge A+2a^2+2b^2$, and $4A\ge (1-z)\mathbb E|Z|^2/2$. This proves positive definiteness on all nonzero variations of the active rows when $z<1$.

## 4. Degeneracies and uniqueness

At any critical point an index is inactive exactly when its coordinate vector belongs to $K$. In fact the diagonal entry of $P_T$ is the fraction of fourth-power minor mass including that index. A nonzero row belongs to some basis, and a zero row has identically zero derivative column in $L_X$. Consequently every critical point for this $K$ has the **same inactive indices**. On the graph slice where those rows remain zero the Hessian is positive definite when $z<1$, proving isolation among critical points. For a variation in $K$, zeroing its inactive rows keeps its columns in $K$. The omitted minors contribute only nonnegative terms to the perturbed area and zero at the original frame. If just the inactive rows are changed nontrivially, some minor with an active row becomes nonzero since the active rows span the plane. This proves strict local minimality on the full graph space.

If $z=1$, all active directions are along one of the two axes. The two columns $u,v$ have disjoint supports $I,J$ and the kernel conditions are separate. The top block of the left inverse has rows given by $u_i^3/\sum u_i^4$ and $v_j^3/\sum v_j^4$ on their respective supports, and zero elsewhere. For any competitor, the determinant of its two by two projection coordinates is the sum of its cross minors weighted by these products. Hölder gives (1) at this target. Equality requires the cross minors proportional to $u_i v_j$ and all other minors zero, hence proportional exterior vectors and the same plane. Therefore an axis-type critical point is a strict global minimum. For fixed $K$ there are only finitely many such candidates. For each of the finitely many partitions, the two lines in $K^\perp$ supported on the two blocks determine the column directions by real cube roots. In fact (1) at either such target rules out any second axis-type critical point with the same kernel.

For isolation at an axis-type point we also have to exclude accumulation by non-axis critical points. The critical set in graph coordinates is real algebraic because $F^4$ is polynomial. It has finitely many connected components and is locally path connected by semialgebraic triangulation. Each non-axis critical point is isolated as proved above. Together with the finite number of axis candidates this makes the critical set finite. Alternatively the polynomial is constant on each piecewise smooth path in the critical set, and every critical point is a strict local minimum. This finishes the gradient argument of Section 1.

## 5. Codimension two, exterior norms and scope

For coordinate powers the Hodge star is a signed permutation on exterior coordinates and the complementary projection satisfies $P_{T^\perp}=I-P_T^\top$ by [differentiation of the complementary action](rank-window.md). Thus $\ker P_{T^\perp}=(\ker P_T)^\perp$. Kernel injectivity passes to complementary planes. A projection failing (1) would yield another plane with the same kernel by maximizing the ratio of projected to original area, as in [the projection test](plucker.md). This proves the codimension-two assertion.

In particular the [extension criterion](strict-support.md) gives a strictly convex norm, differentiable off zero, agreeing on simple vectors and with simple gradients there. The **given** fourth-power norm need not have simple gradients. For example take a two-frame with rows $(1,0),(0,1),(1,1),(1,2)$. Its ordered minors are $(1,1,2,-1,-1,1)$. Their cubes violate the Plücker relation since $1+1-8\ne0$. At an equality point the gradient of a differentiable norm is the unique supporting covector, so the canonical projection cannot contract the prescribed exterior norm on every bivector at this plane.

This separates a necessary projection test from the full AC question in [De Rosa–Tione, Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26) and [Jakimiuk, Kolasiński and Leśniak, §§8 and 11](https://arxiv.org/pdf/2607.22782#page=34). The argument does not prove AC or the scalar atomic condition. Whether rank loss occurs at this power in higher plane dimension and codimension remains open here. Priority of the strict projection result is unverified.

## 6. Reproduction

[QuarticKernel.lean](QuarticKernel.lean) checks the determinant identity, substitution of the harmonic moments, scalar inequality, least squares estimate and resulting curvature bound. The harmonic formulas, frame argument, isolation and global proof are hand arguments. Run **python3 -W error -B quartic_kernel.py** with NumPy 2.2.5. The [diagnostic](quartic_kernel.py) compares (2) with the second derivative computed directly from planar determinants, using 621 choices of normalized directions, probabilities and variations, including axis and near-axis configurations. The numerical tests are independent checks of algebra and signs. They do not prove the theorem.
