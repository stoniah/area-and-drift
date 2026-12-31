# Three planes suffice, even after small perturbations

**Sharp size of a witness.** For the smooth strongly convex totally convex norm of [the four-plane construction](strict-four.md) there is a probability on **three distinct planes** whose normalized matrix average has rank two. Its induced area thus fails part (b) of the [atomic condition](https://arxiv.org/pdf/2607.22782v1#page=14). The failure with three planes persists throughout a $C^1$ neighborhood of the area, allowing the planes and weights to vary. In particular there is a $C^2$-open set of smooth areas with smooth strongly convex totally convex extensions that fail AC. The neighborhood is on the space of area integrands on the Grassmannian.

No probability on just two distinct planes can do this under strict area-decreasing projections, even in general dimension. The number three is therefore sharp for testing failure by a single example of this type. We do not claim that every failure has a three-point witness.

## 1. Why two cannot work

Let $S,T$ be distinct $k$-planes in $\mathbb R^n$ with projection operators from a positive $C^1$ area. Suppose each projection strictly decreases the area of every frame spanning another plane, with zero allowed when the image degenerates. Write $D=S\cap T$ and quotient the ambient space by $D$. Both projections fix $D$ pointwise, and descend to projections with disjoint ranges $S/D,T/D$ of dimension $m=k-\dim D>0$.

For any strictly positive mixing weights summing to one, the average fixes $D$. On the quotient its kernel is exactly the intersection of the two quotient kernels, by disjointness of ranges. Hence rank at most $k$ before quotienting would force identical quotient kernels. This is impossible. Indeed the induced projections would be inverse isomorphisms between $S/D$ and $T/D$ on restriction, since the changes are by elements of a common kernel. Choose a basis of $D$ and complete it to a basis of $S$. First project onto $T$, then back onto $S$. The two projections strictly decrease area, yet the final basis differs only by adding combinations from $D$ to the complementary vectors. This preserves area, a contradiction.

## 2. A three-plane witness

Use $t=\tau=10^{-8}$, $a=t^6$, $\delta=t^{10}$, $y=0$ and the function $g$ of [equation (2)](strict-four.md). Let $0\le v\le t^3$ and $u=(a+t^4)v+v^3$. Average the two graphs with entries $(t,u,0)$ and $(t,-u,0)$ equally. In block form write the result as
$$
 A_1=\begin{pmatrix}(1-z)I&bI\\ l I&zI\end{pmatrix}.
$$
Indeed swapping the two diagonal entries makes every block scalar. With $B$ as in the construction, $b$ is half its trace, $z$ is half the trace of $XB$ and $l$ is half the trace of $X-XBX$. Thus
$$
 b=\frac{t(\delta-t^2 v^2)}g,\qquad
 z=\frac{2\delta t^2+(a-t^4)v^2+v^4}{2g},
 \qquad l=t(1-z)-u\left(\frac{tv}{2g}+ub\right).
$$
Here $t/2<l<2t$ throughout. For instance $|u|\le3t^7$, $|b|\le2t^9$, $|z|\le 3t^{10}$ suffice.

The third graph is $X_0=-tI$, with projection
$$
 A_0=\begin{pmatrix}(1-z_0)I&b_0 I\\-l_0 I&z_0 I\end{pmatrix},
 \qquad (b_0,l_0,z_0)=\frac{1}{1+\delta t^2}(-\delta t,t,\delta t^2).
$$
Average $A_1,A_0$ with weights $l_0/(l+l_0),l/(l+l_0)$ to make the lower left block zero. The lower right vanishes if
$$
 z+\delta t l=0 . \tag{1}
$$
This continuous expression is positive at zero and negative at $v=t^3$, where $z=(4t^{12}-t^{10})/(2g)$ and $\delta t l\le 2t^{12}$. At an intermediate root all three graphs are distinct. Their average is
$$
 A=\begin{pmatrix} I&\bar b I\\0&0\end{pmatrix},\qquad
 \bar b=\frac{l_0 b+l b_0}{l+l_0}.
$$
This proves failure of AC. The four-plane construction additionally made the average equal to the canonical projection at the horizontal plane.

## 3. Persistence under perturbations

Fix any such root. First check the strict inequality between the upper right entries using (1). It gives
$$
 t^4 v^2=2\delta t^2+av^2+v^4+2g\delta t l>3\delta t^2 .
$$
Thus $b<-2\delta t/g<b_0$ as $g<2$. In particular $b<\bar b<b_0<0$.

For a nearby average with blocks $U,V,L,Z$, the top left $U$ is invertible. Rank two is equivalent to zero of the four entries of the Schur complement $Z-LU^{-1}V$. At $A$ its derivative is $dZ-\bar b\,dL$. Use as parameters the weight of the third graph, keeping the other two equal, and three traceless graph displacements $H$ of that third graph. The weight derivative is a nonzero scalar matrix. In fact it is a positive multiple of
$$
 (z_0+\bar b l_0)I=(\bar b-b_0)l_0 I.
$$
This follows by subtracting the first pair's contribution, since the full lower row is zero.

For $H$ traceless at $X_0$, the individual derivative before multiplying by the positive weight is
$$
 dZ-\bar b\,dL=(b_0-\bar b-2t b_0\bar b) H-t(1-t\bar b)\,dB[H].
$$
Indeed $Z=XB$ and $L=X-ZX$, with $z_0=-t b_0$. In the $u,c,d$ directions the derivative of $B$ is diagonal in this basis, with eigenvalues
$$
 \frac1{2(1+\delta t^2)}\left(\frac1{a+t^4},\ 1+2t^2,\ -(1+2t^2)\right).
$$
These follow by differentiating $u=(a+t^4)v+v^3$ at $v=0$ and using the first derivatives in the construction. All have magnitude at least $1/4$. Since $|b_0-\bar b-2t b_0\bar b|<4t^9$ by $|\bar b|\le2t^9$, and $1-t\bar b>1$, the displayed derivative is invertible on the traceless space. This proves an invertible four-dimensional derivative in the four parameters.

The inverse function theorem gives a coordinate neighborhood of this zero in which the unperturbed Schur complement itself is the parameter. Restrict its image to a small closed ball about zero with distinct graphs, positive weights and invertible $U$ throughout its preimage. Any $C^1$-small perturbation of the area gives a uniformly small continuous perturbation of this map on the ball, since the projections use only first derivatives. Writing the new map as $x+E(x)$ with $\sup|E|$ less than the radius, Brouwer's fixed point theorem for $-E$ gives a zero. This argument needs no differentiability of the perturbed map.

Finally the positive horizontal Hessian on the compact Grassmannian is an open $C^2$ condition by uniformity on unit horizontal tangent directions. Intersecting this open neighborhood with the previous one gives the assertion about smooth strongly convex extensions by the [smooth extension theorem](horizontal-smooth.md).

These are hand proofs. They concern failure at rank exactly $k$, distinct from the question about rank below $k$ in [JKL 11.8](https://arxiv.org/pdf/2607.22782v1#page=46). No priority claim is made.

## 4. Every intermediate dimension

The existence of a smooth strongly convex totally convex counterexample with three planes extends to **all $k\ge2$ and $n-k\ge2$**. We claim persistence in section 3 only for the four-dimensional model. Here is a local construction for the higher dimensions, where extending a norm from a coordinate exterior subspace arbitrarily would not justify total convexity.

Write a graph as an $(n-k)$ by $k$ matrix, keep the same leading two by two block and let $E$ contain all the other entries. Add these entries to $y$ with their Euclidean metric, using $|X|^2=t^2+u^2+|y|^2$. Use (2) of [the model](strict-four.md) with the enlarged $y$ and a variable radius $0<r\le10^{-6}$. Take $\tau=r/100$, $a=\tau^6$, $\delta=\tau^{10}$. Shrink $r$ as needed for the fixed dimensions. With $G$ defined by $dg(H)=\operatorname{tr}(GH)$ the Hessian to test is now
$$
 d^2g[H,H]-\frac{\operatorname{tr}(GH)^2-\operatorname{tr}((GH)^2)}{g}.
$$
This follows by expanding $g\det(I+GH/g)$ through second order as before.

Write $H=sJ+K$ with $J$ the leading identity block, zero elsewhere, and $K$ having zero $t$ component. First retain only the leading two by two blocks of $G,H$ in the trace correction. The proof of (4) there gives at least
$$
 \tfrac18 D s^2+\tfrac14|K|^2,\qquad
 D=\delta+|y|^2+v^2 ,
$$
since the full $d^2g$ still has formula (3) and the additional $y$ components only enter the favorable mixed-term estimate. The difference in the two trace corrections has **zero coefficient of $s^2$**. Indeed $GJ$ has zero columns after the first two, so both traces on that direction see only the leading block. For the other coefficients the absolute error is at most
$$
 C |G|^2 (|s||K|+|K|^2)\le C' D (|s||K|+|K|^2)
$$
by bilinearity, $g\ge1$ and the gradient formulas, for constants independent of $r$. Bound the mixed term by $D s^2/16+4(C')^2 D|K|^2$. Since $\sup D\le\tau^{10}+r^2+r^{2/3}\to0$, strict positivity follows.

For the patch multiply the vertical space by $\sqrt{2/r}$ and use the scaled Euclidean area
$$
 e=(1-r/2)\sqrt{\det(I+2X^\top X/r)} .
$$
On the radius-$r$ sphere $\|X\|_F^2\ge r^2$, hence the determinant is at least $1+2r$. Then $e-g>r/4$ on the boundary as before. On $|X|\le r/10$ one has $e\le (1-r/2)\exp(2r/100)$, so the patch leaves the witness unchanged. On the full ball $|\nabla e|=O(1)$ and $d^2e\ge I/r$ for small $r$. For example put $X=rW$ and expand the square root in $r$ as $1+r\|W\|_F^2+O(r^2)$ in $C^2$ on the fixed unit ball in $W$. Apply the same smooth maximum as in section 3 of the model. The change in the trace correction relative to $(1-\lambda)$ times the original correction is $O(\lambda)|H|^2$ by the bounded gradients, $|f-g|\le2\lambda$ and the quadratic formula. The added $\lambda d^2e$ absorbs it.

The global smooth extension theorem applies in these dimensions. On the selected three graphs all extra entries vanish, as do the corresponding derivatives. The projection matrices split into the four-dimensional matrices, an identity on the remaining $k-2$ horizontal directions and zero on the remaining vertical ones. The same choice of weights gives rank $k$. The sign estimates in section 2 hold unchanged for every $0<t=\tau\le10^{-8}$. This proves the claimed extension.
