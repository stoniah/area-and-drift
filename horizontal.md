# A second derivative test for area-decreasing projections

Given an area of $k$-dimensional parallelepipeds, one can ask whether each $k$-plane admits a linear projection that decreases area weakly. This normally involves comparing every pair of planes. Here is a proposed test that only uses derivatives **at one plane at a time**, in arbitrary dimension and codimension. Even zero eigenvalues of the test matrix are allowed. The degeneracies have a geometric description. For a fixed projection kernel the planes sharing that kernel form a convex set in the corresponding graph coordinates.

The point that requires proof is sufficiency. A nonnegative second derivative at a stationary point of an arbitrary function need not imply even a local minimum. Here the projection kernel changes with the base plane and the second derivative is tested at **every** plane. A matrix differential identity controls that change.

## 1. Statement

Let $0<k<n$. On the open set of full-rank real $n$ by $k$ frames let $F$ be positive, locally $C^{1,1}$ and satisfy
$$
 F(XA)=|\det A| F(X)\qquad(A\in GL(k)).
$$
Thus the gradient is locally Lipschitz. Equivalently this is an unoriented degree-one area on simple exterior vectors with the stated regularity off zero. Set $f=\log F$, $df_X(Y)=\operatorname{tr}(L_X Y)$, and $P_T=X L_X$ at $T=\operatorname{im} X$. Then $L_X X=I$, $L_{XA}=A^{-1}L_X$ and $P_T$ is a projection onto $T$. A variation $H$ is called horizontal at $X$ here if $L_X H=0$. Define the scalar gap $G(S,T)=\operatorname{tr}(P_S(I-P_T))$.

**Proposed theorem.** The following conditions are equivalent.

1. For Lebesgue almost every full-rank frame $X$, at which the derivative of $L$ exists,
   $$
   d^2 f_X[H,H]\ge0\qquad\text{for every }H\text{ with }L_XH=0. \tag{1}
   $$
   For a $C^2$ area one may equivalently test all frames.
2. There is a uniform neighborhood of the diagonal of the Grassmannian on which $G(S,T)\ge0$.
3. At every plane there is a projection onto it decreasing $F$ weakly on **all frames**. This projection must be $P_T$. Equivalently,
   $$
   |\det(L_X Y)| F(X)\le F(Y)\qquad\text{for all full-rank }X,Y .
   $$
4. For each $(n-k)$-plane $K$, write complements as graphs over any fixed complement with values in $K$. Those with $\ker P_T=K$ form a nonempty compact convex set in this affine space.
5. The area extends to **some** norm on the whole exterior space, locally $C^{1,1}$ away from zero, whose derivatives on nonzero simple vectors are simple covectors.

Moreover in a uniform neighborhood of the diagonal under these conditions,
$$
 G(S,T)=0\quad\Longleftrightarrow\quad\ker P_S=\ker P_T.
$$
Thus strict positivity for close distinct planes is equivalent to strict decrease on every other plane by every canonical projection. For real analytic areas satisfying (1) strictness follows automatically. None of these assertions replaces the local gap by the global scalar atomic condition.

## 2. From an infinitesimal test to a sign on nearby pairs

Use Frobenius norms. At a differentiability point of $L$ the Hessian is symmetric by the second derivative theorem. Differentiate the two frame identities to obtain
$$
 dL_X[H]X=-L_X H,\qquad dL_X[XB]=-B L_X .
$$
For horizontal $H$, $dL_X[H]$ therefore annihilates $X$. Uniformly on compact subsets of the frame domain, (1) implies
$$
 |dL_X[H]|^2\le C\,\operatorname{tr}(dL_X[H]H). \tag{2}
$$
In fact in the dual pairing with any test matrix $Z$ of norm one we may replace $Z$ by $(I-P_T)Z$, which is horizontal and uniformly bounded. Cauchy–Schwarz for the positive semidefinite horizontal Hessian bounds the square of the pairing by the right side, since $dL$ is essentially bounded. Taking a supremum proves (2).

Now follow $X(t)=X+tY$ where $X$ starts at an orthonormal frame and $|Y|\le1$. Work for $0\le t\le t_0$ with $t_0$ small enough to stay on a fixed compact subset of full-rank frames, allowing also nearby initial frames. Write
$$
 D(t)=L_{X(t)}Y,\quad H(t)=Y-X(t)D(t),\quad
 \phi(t)=\operatorname{tr}(dL_{X(t)}[H(t)]H(t)).
$$
First take an initial frame for which the differentiability and semidefiniteness assertions hold almost everywhere on the segment. Then $\phi\ge0$ almost everywhere, and absolute continuity gives
$$
 L'=dL[H]-D L,\qquad D'=dL[H]H-D^2,\qquad
 (\operatorname{tr}D)'=\phi-\operatorname{tr}(D^2). \tag{3}
$$
The second term in the last expression need not have a favorable sign. By (2), boundedness and $|Y|\le1$, we have $|L'|+|D'|\le C(\sqrt\phi+|D|)$. Integration, Gronwall and Cauchy–Schwarz yield
$$
 \sup_{0\le u\le t}|D(u)|^2
 \le C_1\left(|D(0)|^2+tE(t)\right),\quad
 E(t)=\operatorname{tr}(D(t)-D(0))+\int_0^t\operatorname{tr}(D(u)^2)\,du
     =\int_0^t\phi(u)\,du\ge0. \tag{4}
$$
All constants here are independent of the direction and starting point. For **each fixed** $Y$, Fubini applied to translations of the null exceptional set gives these good segments for almost all starting frames in the open neighborhood. Approximate the desired starting frame by them. Every quantity in (4), using the middle definition of $E$, passes to the limit by continuity of $L$. This avoids assuming that an arbitrarily chosen horizontal line meets a null set only on a null subset.

For a horizontal start $D(0)=0$, (4) and $|\operatorname{tr}D^2|\le |D|^2$ imply
$$
 \operatorname{tr}D(t)\ge(1-C_1t^2)E(t).
$$
Shorten $t_0$ so the factor exceeds $1/2$. With $T=\operatorname{im} X$ and $S=\operatorname{im}X(t)$ the exact identities are
$$
 G(S,T)=t\operatorname{tr}D(t),\qquad
 \frac{d}{dt} f(X(t))=\operatorname{tr}D(t).
$$
Here $(I-P_T)X(t)=tY$. Every sufficiently close pair has such a representation by normalizing the second frame to have $L_X X(t)=I$, then taking $t$ equal to the norm of the resulting displacement. The neighborhood is uniform by compactness.

This proves item 2. If the gap vanishes at $t>0$, then $E(t)=0$, and $D(u)=0$ throughout the segment by (4). In fact $L$ is constant there. On the approximating segments integrate $|L'|\le C(\sqrt\phi+|D|)$ and use (4) before passing to the limit. Conversely projections with a common kernel have $P_S(I-P_T)=0$.

## 3. From local signs to every competitor

Fix a complement $X$ to a proposed kernel $K$ and use the graph chart $X+Y$ where $\operatorname{im}Y\subset K$. The function $g(Y)=f(X+Y)$ on this whole Euclidean space is proper and bounded below. Indeed the exterior vector has a fixed component of degree zero and an injective linear component of degree one in the direct sum splitting by the number of factors in $K$. Thus its norm grows at least linearly for large $|Y|$, and area is uniformly comparable with that norm on simple inputs.

Critical points of $g$ are exactly the frames with $L_{X+Y}$ annihilating $K$. At such a point every direction in the chart is horizontal. The identity $G=t\operatorname{tr}D$ and item 2 imply that $g$ is nondecreasing along short rays starting there. Hence every critical point is a local minimum.

Here is the finite-dimensional fact needed even for non-strict minima. **If a proper bounded-below $C^1$ function on Euclidean space has only local minima as critical points, all critical points are global minima and their set is connected.** At any critical level $c$ the critical set $K_c$ at that level is compact and relatively open in the sublevel $\{g\le c\}$. In fact near each such point values are at least $c$, and equality gives another local minimum there. A compact neighborhood of $K_c$ in that open region can therefore be chosen with minimum boundary value strictly greater than $c$, using a small closed distance neighborhood. To exclude a nonglobal local minimum take it and a lower point. Any path between them crosses such a boundary, so the infimum of the path maxima is strictly above both endpoints. To exclude disconnected global minima, split their compact set into two disjoint nonempty compact pieces and use the same boundary argument around one piece.

In either case denote the path minimax value by $d$. A sufficiently small closed neighborhood of $K_d$ as just described has boundary strictly above $d$. Its interior has values at least $d$ and hence contains neither endpoint. Paths with maxima sufficiently near $d$ must avoid it. If $K_d$ is empty just use the whole domain. Outside the neighborhood a sufficiently small compact band of levels around $d$ has no critical point by compactness. Finitely many constant descent directions, a smooth partition of unity and a cutoff in a slightly larger regular band give a bounded smooth field with derivative of $g$ at most $-1$ on the band and nonpositive everywhere, fixing the endpoints. Flowing such a path for twice its small excess tolerance lowers its maximum below $d$, a contradiction.

Thus every critical graph minimizes the area over the chart. This proves item 3 since one may use $K=\ker L_X$ and normalize any competitor with nonzero projected determinant to lie in the chart. Zero determinant is automatic. Any weakly decreasing projection is canonical by differentiating its graph inequality at the target. Conversely item 3 makes each horizontal ray have a local minimum at zero, implying (1) wherever the second derivative exists.

## 4. Convexity of the kernel fibers

In each graph chart of section 3 the minimizing set is compact and connected. At two sufficiently close minimizers the kernels coincide. By section 2 the connecting segment consists of minimizers. For this application the common change of frame that makes the first graph orthonormal preserves the straight segment, and the change is uniformly bounded locally. Thus the set is locally convex and hence convex by the [Tietze–Nakajima theorem](https://arxiv.org/abs/math/0701745). This proves item 4. Conversely if item 4 holds, a graph minimizer exists by properness and belongs to the critical fiber. Every point of the fiber joins it by a critical segment and has the same value. This gives item 3.

A nontrivial fiber contains arbitrarily close distinct planes. The local equality assertion therefore gives the stated strict version, using the [kernel criterion](strict-support.md). In the analytic case a segment of minimizing graphs would make the area constant on the entire affine line by analyticity, contrary to properness.

## 5. A direct extension with Lipschitz gradient

Assume item 3. Let $\mathcal C$ be the compact set of **oriented** simple vectors of area one. For each $x\in\mathcal C$ let $g_x$ be its canonical simple supporting covector normalized by $g_x(x)=1$, given by the determinant of $L_X$ on a frame representing $x$. Thus $g_x(y)\le1$ on $\mathcal C$, and $g_{-x}=-g_x$. Identify covectors with vectors in a Euclidean exterior metric and write $n_x=g_x/|g_x|$.

We claim the uniform estimate
$$
 |n_y-n_x|^2\le C(1-g_x(y)).\tag{5}
$$
Only $g_x(y)>1/2$ needs attention. In finitely many compactly contained local charts on $\mathcal C$, the nonnegative functions $1-g_x(\cdot)$ have uniformly Lipschitz first derivatives. Their squared derivatives at $y$ are bounded by a constant times their value. Indeed take a small fixed multiple of the negative gradient as a step and use the quadratic Taylor bound. Derivatives are uniformly bounded, so the step can be chosen to stay in the larger chart.

For detail on why these derivatives control the **whole** covector, the logarithmic derivative on the frame space of $g_x$ at a frame $Y$ for $y$ is that of $\det(L_X Y)$, with coefficient $(L_X Y)^{-1}L_X$. Subtracting $df_Y$ gives the derivative of the logarithm of $g_x$ on normalized simple inputs pulled back by $Y\mapsto (\bigwedge Y)/F(Y)$. This map has bounded derivative on a compact selection of representing frames, for instance scaled orthonormal ones. Since $g_x(y)>1/2$, the difference $(L_X Y)^{-1}L_X-L_Y$ thus has norm at most a constant times $\sqrt{1-g_x(y)}$. Taking exterior determinants gives the same estimate for $g_x/g_x(y)-g_y$, since both coefficient matrices are uniformly bounded. Normalization preserves the bound as both covectors take value one at $y$. This proves (5).

For small fixed $\rho>0$ form the convex body
$$
 B=\operatorname{conv}\{x-\rho n_x:x\in\mathcal C\}+\rho B_2
$$
with $B_2$ the Euclidean unit ball. It is compact, symmetric and contains $\rho B_2$. Each $x$ belongs to $B$ and supports it with covector $g_x$. Indeed the maximum on the ball centered at $y-\rho n_y$ is
$$
 g_x(y)+\rho |g_x|\,|n_x-n_y|^2/2\le1
$$
by (5). The boundary is the level at distance $\rho$ from the convex hull of centers. Squared distance to a closed convex set is $C^{1,1}$ by the nonexpanding metric projection formula. Its gradient has length $2\rho$ there and its radial derivative is strictly positive by the interior ball. Hence the gauge of $B$ is a norm locally $C^{1,1}$ off zero by implicit differentiation. It equals the prescribed area on simple inputs and has derivative $g_x$ at $x$. This gives item 5. Conversely simple norming covectors give weakly decreasing projections by their determinants, proving item 3.

## 6. Scope and prior work

The distinction between an area on simple inputs and a given norm on the entire exterior space is essential. [Jakimiuk, Kolasiński and Leśniak, sections 8.24–8.25](https://arxiv.org/pdf/2607.22782v1#page=34) identify total convexity of a **given norm** with contractivity on the full exterior space. Item 5 constructs one such norm. A different norm with the same simple values can fail that test. The [earlier extension argument](atomic-total.md) uses convex interpolation for $C^1$ data. The local second derivative test and the straightness of the contact families are the main proposed additions here. The proof uses standard compactness, deformation, and convex body arguments. Priority is unresolved.

In particular, nonnegative horizontal Hessian is weaker than positive definite horizontal Hessian. Neither assumption here is a proof of global SAC or of general AC. Without an essentially bounded Hessian the estimate in section 2 needs a different argument. This note is a hand proof pending adversarial checks.

## 7. A local rank consequence

Say that the atomic rank test holds locally if some $\delta>0$ works as follows. Every probability on planes of support diameter less than $\delta$ has an average of the $P_T$ of rank at least $k$, with equality only at point masses. Under the hypotheses of the theorem this is equivalent to global strict decrease by the canonical projections.

Indeed under strict decrease, the theorem gives strict trace positivity for close distinct planes. Were the local rank test false, along some sequence of nonpoint distributions with shrinking support the normalized averages would have rank at most $k$. By compactness and continuity a subsequence tends to a rank-$k$ projection. Eventually the rank is exactly $k$ and the image planes $S$ tend to the limiting plane, as seen by following $k$ independent columns. For an average $B$ we have $P_S B=B$ and $\operatorname{tr} B=k$. Thus the integral of $G(T,S)$ vanishes, contradicting strict local positivity.

Conversely, local rank rigidity prohibits two sufficiently close distinct planes with the same kernel, since a positive average of their projections is another projection with that kernel. Hence $T\mapsto(\ker P_T)^\perp$ is locally injective. By invariance of domain it is a local homeomorphism of the Grassmannian, and by compactness a covering of this connected manifold. It is homotopic to the identity by interpolating between each $P_T$ and the orthogonal projection onto $T$, since all intermediate maps are projections onto $T$. The induced map on the fundamental group is thus onto up to basepoint change, so the connected covering has one sheet. Global injectivity gives strict decrease by [the kernel criterion](strict-support.md). This reverse implication uses only $C^1$ regularity.

[Horizontal.lean](Horizontal.lean) checks the finite-dimensional horizontal decomposition, the matrix identity for $D'$ under the differentiated frame identities, the exact trace identity for arbitrary rectangular sizes, semidefinite Cauchy, and scalar steps in the short-segment and ball estimates. The analytic, topological and geometric implications are hand proofs.
