# Arbitrary weights can collapse the mean response to a line

Measure a $k$-dimensional parallelepiped by its signed shadows on all coordinate $k$-planes. Multiply each shadow by a positive constant, then take the $\ell_p$ norm. How much does freedom in those constants matter?

* **Maximal rank loss.** In every dimension and codimension at least two, a single choice of multipliers works for every $1<p<\infty$. Some mixture of planes has mean response of rank **one**. Each individual response has rank $k$. The rank-one matrix is even an interior point relative to the hyperplane of matrices of trace $k$. The mixture may depend on $p$. At $p=2$ the area comes from a diagonal positive definite quadratic form.
* **Rigidity near equal weights.** For $p>2$ even a tiny change of a single weight from one destroys the atomic condition. More precisely, the only weights that can possibly preserve it are separate rescalings of the coordinate axes. Every other choice gives three different planes whose responses have the same kernel. For two-planes and for codimension two this gives a classification when combined with the [upper power theorem](gram-power.md).

These are different effects. The first uses large ratios. The second can occur with ratios arbitrarily close to one and gives rank $k$ for a nontrivial mixture. Neither conclusion requires nonconvexity of the underlying norm.

## 1. Definitions

Fix $2\le k\le n-2$. For a full-rank real $n$ by $k$ matrix $X$ spanning a plane $T$, set
$$
 F(X)=\left(\sum_{|I|=k} |w_I\det X_I|^p\right)^{1/p},
 \qquad W_I=w_I^p,\qquad P_T=X(\nabla_X\log F)^\top .
$$
Here $X_I$ takes the rows in $I$, and $w_I>0$. This is a strictly convex norm on the exterior space evaluated on the wedge of the columns, continuously differentiable off zero. At $p=2$ it is an inner-product norm. Under a basis change $X\mapsto XR$ the area is multiplied by $|\det R|$. As [explained here](plucker.md), $P_T$ is independent of basis and projects onto $T$. The derivative of log area under $X\mapsto (I+sD)X$ is $\operatorname{tr}(P_TD)$. A global transpose convention is immaterial.

The rank part AC1 of the atomic condition requires every probability average of responses to have rank at least $k$. The full condition AC also requires rank $k$ only for a single plane. Rescaling each response by its area changes neither property, since one can reweight the probability and renormalize.

## 2. Making any one off-diagonal entry large

Take $t\ge2$ and require that, for every ordered pair $i\ne j$, some $(k-1)$-set $S$ avoiding both satisfies
$$
 w_{S+i}\ \ge\ t\,w_{S+j}. \tag{1}
$$
Write $S+i=S\cup\{i\}$. This is possible simultaneously.

* For $n=4$ set the weights of the opposite pairs $(12,34),(13,24),(14,23)$ equal respectively to $1,t,t^2$. Comparing rows $i,j$ on the two remaining indices gives two different weights in reverse order.
* For $n\ge5$ place the indices around a cycle and put $w_I=t^{c(I)}$, where $c(I)$ counts cycle edges with both ends in $I$. On removing $i,j$, the difference of their neighbor indicators has sum zero and is nonzero. Adjacent vertices have different other neighbors and nonadjacent ones cannot have the same two neighbors in a cycle of length greater than four. The sum of the largest $k-1$ differences is positive, since $1\le k-1<n-2$. It equals $c(S+i)-c(S+j)$ for the corresponding $S$.

Use the plane consisting of the coordinate axes in $S$ together with the vector $e_i\pm t e_j$. Its response is the identity on $S$, zero on unused coordinates and has block on $i,j$
$$
 \frac{1}{1+u}
 \begin{pmatrix}
  1 & \pm u/t\\
  \pm t & u
 \end{pmatrix},
 \qquad u=(t w_{S+j}/w_{S+i})^p\le1. \tag{2}
$$
Indeed only two minors are nonzero. All zero minors have zero contribution to the derivative for $p>1$. The two surviving minors give exactly the derivative of the weighted two-coordinate vector norm in the last column. Varying an axis column in its own coordinate gives one, all its other variations give zero. In (2) we can therefore make the $ji$ entry at least $t/2$ in either sign while the reverse entry has magnitude at most $1/t$.

## 3. Interior of the convex hull

Write $M_{\rm off}$ for a matrix with the diagonal removed and $\|M_{\rm off}\|_1$ for the sum of absolute entries. For the weights above, the convex hull of the responses contains **every** trace-$k$ matrix $M$ satisfying
$$
 \frac{4\|M_{\rm off}\|_1}{t}<\min_i\{M_{ii},1-M_{ii}\}. \tag{3}
$$

To see this, project the finitely many matrices (2) onto the off-diagonal entries. Their convex hull contains the ball of radius $t/4$ in that $\ell_1$ norm. Indeed against any linear functional with largest coefficient of magnitude one, choose the corresponding ordered pair and sign. Its value is at least $t/2-1/t\ge t/4$. Separation proves the inclusion.

Use total mass $m=4\|M_{\rm off}\|_1/t$ on these planes to obtain exactly the desired off-diagonal entries. The contribution $d_i$ to each diagonal lies between zero and $m$. The remaining vector with entries $(M_{ii}-d_i)/(1-m)$ lies strictly in the unit cube and sums to $k$. It is a convex combination of the zero-one vectors summing to $k$. Indeed a vertex of the sliced cube cannot have two fractional coordinates, as one can increase one and decrease the other. The integer sum excludes a single fractional coordinate. Coordinate planes thus supply the rest.

**Choose $t=4n^3$ and $M=(k/n)\mathbf1\mathbf1^\top$.** Its off-diagonal sum is $k(n-1)$, so the left side in (3) is less than $1/n$. This is a rank-one interior point. Trace excludes rank zero. Carathéodory gives at most $n^2$ planes for a representation. The same rank-one point remains in the convex hull after sufficiently small $C^1$ changes of the area on planes. In fact the finite hull contains a ball about $M$ in the trace hyperplane. Each support value on that hyperplane decreases by at most the largest displacement of the finitely many responses, which depend continuously on the area and its first derivatives. This stability assertion is for each fixed $p$.

The argument realizes any prescribed bounded set of trace-$k$ matrices with diagonals bounded away from zero and one by taking $t$ large enough. The choice of weights makes no reference to $p$. For the unweighted two-plane case there is a [rank lower bound of two](plucker.md). Its Hölder estimate pairs minors with different row labels, which need no longer have comparable weights here.

## 4. Exactly which changes of weights force a kernel collision?

Call the weights product weights if $W_I=\prod_{i\in I}d_i$ for some $d_i>0$. An overall factor can be absorbed in all $d_i$. In this case $F$ is the ordinary coordinate power area after rescaling coordinate $i$ by $d_i^{1/p}$. The normalized responses are conjugated by the same invertible map. Ranks of means, exposure and trace tests are invariant.

For each fixed $(k-2)$-set $D$ and each four distinct remaining indices, temporarily label the latter $1,2,3,4$ and write $W_{ij}=W_{D\cup\{i,j\}}$. The product test is
$$
 W_{12} W_{34}= W_{13} W_{24}= W_{14} W_{23} \tag{4}
$$
on every such choice. Necessity is direct. For sufficiency let $l_I=\log W_I$. The difference $l_{S+i}-l_{S+j}$ is independent of $S$ avoiding $i,j$ since (4) preserves it when one element of $S$ changes, and all contexts are linked by these changes. Write this difference as $b_{ij}$. A single context avoiding three given indices exists since $k-1\le n-3$, hence $b_{ij}+b_{jh}=b_{ih}$. It follows that $b_{ij}=a_i-a_j$, and $l_I-\sum_{i\in I}a_i$ is constant by connectivity. This elementary log-linear argument is related to the classical symmetric exchange relations in [matroid toric ideals](https://arxiv.org/abs/1302.5236).

Suppose (4) fails. Restrict to planes containing the axes in $D$ and an additional two-plane in the four remaining coordinates. We may work in four dimensions. In fact the only nonzero minors use $D$ and two of the four rows. Their derivatives give the identity block on $D$, the four-dimensional response on the four rows and zero elsewhere, with no cross terms by block diagonality of the nonzero minors. All other minors contribute zero to the first variation.

By rescaling the four axes, equalize opposite weights to their geometric means. In log weights this adds to each $l_{ij}$ the two vertex terms for $i,j$, each given by
$$
 h_i=\tfrac14\sum_{r<s} l_{rs}-\tfrac12\sum_{r\ne i}l_{ir}.
$$
The new log weight is $(l_{ij}+l_{rs})/2$ for the complementary pair $r,s$. Permute indices so that
$$
 W_{13}=W_{24}=a,\qquad W_{14}=W_{23}=b,\qquad W_{12}=W_{34}=c,\qquad a>b.
$$

Put $x=(1,1,0,0)$ and $y=(0,0,1,1)$, and let $x',y'$ replace their second nonzero components by $-1$. Consider the two columns
$$
 x+d x'+v y',\qquad y+e y'+u x'.
$$
The four graph variables are $d,e,u,v$. Up to a fixed orientation the internal minors are $-2u,2v$. The four cross minors are
$$
 (1+s d)(1+q e)-s q u v,\qquad s,q\in\{1,-1\},
$$
weighted by $a$ when $sq=1$ and $b$ otherwise. At $d=e=0$ opposite signs cancel the $d,e$ derivatives. On setting $u=v=r$ the power of area is
$$
 H(r)=2a|1-r^2|^p+2b|1+r^2|^p+2c|2r|^p .
$$
By symmetry the $u,v$ derivatives are equal. When $p>2$, zero is stationary and $H(r)-H(0)=-2p(a-b)r^2+o(r^2)$. There are two further stationary points $\pm r$ with $0<r<1$. For the positive one the equation after division by $4pr$ is
$$
 a(1-r^2)^{p-1}-b(1+r^2)^{p-1}=2^{p-1} c\,r^{p-2}.
$$
The left side strictly decreases from $a-b$ to a negative number, the right side increases from zero. These points are stationary in all four graph variables.

Thus the three frames have responses killing $x',y'$ and hence with common kernel $\operatorname{span}(x',y')$ in the four-space. They are distinct since the graphs have different coefficients over the same base. Any average of projections with a common kernel is a projection with the same kernel, as they all act as the identity on the quotient. This violates AC. The projection from the positive-root graph onto the base graph along this kernel strictly increases area because $H(r)<H(0)$. At the base the canonical projection is forced by first variation, so even contractivity on simple vectors fails there.

## 5. Scope

For $p>2$ and every intermediate dimension the AC, EC and SAC questions for arbitrary positive coordinate weights reduce exactly to their unweighted versions plus test (4). A failed test excludes all three because SAC implies EC implies AC. For planes of dimension or codimension two, [the upper power result](gram-power.md) and [the obstruction above four](power-window.md) give the answer explicitly. **Each of AC, EC and SAC holds exactly for product weights and $2<p\le4$**, within the stated range $p>2$. At four, changing just one weight gives failures arbitrarily close in every fixed smooth norm on the Grassmannian to an area satisfying SAC. The negative quadratic term in $H$ relies on $p>2$. We make no such classification for smaller powers.

This contributes to [Jakimiuk, Kolasiński and Leśniak, Questions 11.6 and 11.8](https://arxiv.org/pdf/2607.22782v1#page=46). Section 3 gives an alternative negative answer to 11.8 and strengthens the [earlier small examples](atomic-three.md) in rank and in restriction to diagonal coefficients. It generally uses more planes. It does not answer Question 11.4 about totally convex norms. Compare [De Rosa and Tione, §6](https://arxiv.org/pdf/2011.09922#page=26) for ordinary coordinate powers and [De Rosa, Firester and Tsiamis](https://arxiv.org/abs/2609.20459) for the unweighted power range. All priority claims remain unresolved.

**Checks.** These are hand proofs. [WeightedFaces.lean](WeightedFaces.lean) checks 17 algebraic steps including the graph variations, signs at both roots, reweighting, block idempotence and the bounds for the convex hull. The combinatorics, real-power calculus, geometry and separation argument remain informal. Run **python3 -S -B -W error weighted_faces.py** with Python 3.11 or later. [The exact script](weighted_faces.py) recomputes responses directly by row replacements. It verifies the three kernels and the area drop at $p=4$, $a=253/27$, $b=c=1$, $r=1/2$. For every $4\le n\le8$, $2\le k\le n-2$ and $p=2,3,7$ it constructs rational probabilities and checks every entry of the rank-one average.
