# Exactly how far can three or four planes collapse?

A first-variation matrix records the response of area to each linear velocity. For a $k$-plane its rank is $k$. We ask how far this rank can drop when averaging a few different planes with positive probabilities. Fix dimension $k\ge2$ and codimension $d\ge2$, and write $n=k+d$.

* **Three planes.** The least possible rank is $\max(k-d,\lceil k/2\rceil)$. In particular three can lose half the directions but cannot leave just one if $k>2$.
* **Four planes.** For $k\ge3$, rank one is attainable precisely when
$$
 \boxed{(\max(k-d,0))^2\le k+d.} \tag{1}
$$
In dimension $2k$ or higher the jump from three to four permits **any** number of directions to collapse to one. In smaller dimensions there is a sharp boundary. For example $k=6,d=3$ permits rank one, $k=7,d=3$ does not.
* **Any number $m$.** For rank one a necessary condition when $d\le k$ is $mkd\ge n(n-1)$. This strengthens the [earlier support obstruction](rank-one-size.md) in some regimes.

The lower bounds hold for arbitrary projections, even oblique ones, with arbitrary positive probabilities. The constructions have equal weights and use **one positive definite quadratic form** on the full exterior space. The area is its square root. No total convexity hypothesis is imposed. These results address the extent of the failure in [Jakimiuk, Kolasiński and Leśniak, Question 11.8](https://arxiv.org/pdf/2607.22782v1#page=46) and in larger codimensions. They are proposed hand proofs.

## 1. Three projections

Use [the normalized response convention](atomic.md). Let $M=aP+bQ+cR$, where $a,b,c>0$ sum to one and $P,Q,R$ are rank-$k$ projections. Then
$$
 x\mapsto (Mx,MPx)\quad\text{is injective on }\operatorname{im}R .
$$
Indeed, suppose both entries vanish and $Rx=x$. Put $H=aP+bQ$. Then $Hx=-cx$, and applying $Q$ gives $aQPx=-(b+c)Qx$. Substitute $bQx=-cx-aPx$ to get
$$
 HPx=Px+\frac{c(b+c)}a x .
$$
Consequently $y=a(1+c)Px+c(b+c)x$ satisfies $Hy=y$ and $My=0$. This forces $(I+cR)y=0$, hence $y=0$. Since a positive multiple of the identity plus a positive multiple of $P$ is invertible, $x=0$. This proves $k\le2\operatorname{rank} M$.

For the other bound, factor the complementary projections through $d$-spaces as in [the earlier proof, §1](rank-one-size.md), so $M=I-UJ$. On a $3d$-space $I-JU$ has a diagonal block $(1-a)I_d$, and its kernel contains $J(\ker M)$ with $J$ injective on $\ker M$. Thus $n-\operatorname{rank} M\le 2d$, as claimed.

The first argument uses the eigenvalue symmetry of combinations of two idempotents. Compare [de Seguins Pazzis, Theorems 3 and 7](https://arxiv.org/pdf/0907.4436#page=3). The direct proof also covers equal probabilities.

## 2. A dimension obstruction for any number of projections

Suppose $M=\sum w_i P_i$ has rank one and all $w_i>0$. As its trace is $k$, $M/k$ is a rank-one projection. First restrict to the span of all images and quotient by the common kernel there. The ranks $k$ and one survive because each projection fixes its image and $M$ acts by $k$ on its image. Write $N=k+D$ for this reduced dimension. Necessarily $D\ge1$.

The only operators commuting with all the reduced $P_i$ are scalars. Indeed the smallest common invariant subspace containing $\operatorname{im}M$ must be the whole space. On the quotient by that subspace the mean vanishes, and taking traces gives a positive combination of nonnegative ranks equal to zero. Hence all induced projections vanish, impossible on a nonzero quotient since their images span. A commuting operator acts as a scalar on the line $\operatorname{im}M$, and its corresponding eigenspace is invariant and thus the whole space.

Write $[X,P]=XP-PX$. The space of these commutators as $X$ varies has dimension $2kD$ for each projection by using coordinates adapted to its image and kernel. The map
$$
 (H_i)_i\longmapsto\sum_i w_i H_i,\qquad H_i\in\{[X,P_i]: X\in\mathbb R^{N\times N}\}
$$
has rank $N^2-1$. Indeed under the nondegenerate pairing $\operatorname{tr}(XY)$ the annihilator of its image is the common commutant. Its kernel contains all $([X,P_i])_i$ for $X$ commuting with $M$. This family has dimension $(N-1)^2$, since commuting with $M$ permits a scalar and an arbitrary $(N-1)$ by $(N-1)$ block, and only scalars are lost. Therefore
$$
 2mkD\ge N^2-1+(N-1)^2=2N(N-1).
$$
For $1\le D\le d\le k$, the ratio $(k+D)(k+D-1)/D$ is nonincreasing at integer $D$ because its consecutive difference is $1-k(k-1)/(D(D+1))$. This proves the claimed obstruction in the original dimension. At $m=4$ it becomes exactly the necessary part of (1). For $d>k$ that necessity is vacuous.

This dimension count is the familiar constraint on prescribed conjugacy classes with a fixed sum. Compare [Crawley-Boevey on the additive Deligne–Simpson problem](https://arxiv.org/abs/math/0103101). The reduction to a scalar commutant here uses positivity of the probabilities and the rank-one target.

## 3. Fitting one quadratic area to several projections

We use a consequence of the [exterior interpolation argument](rank-one-size.md). Given projections $P_i=F_i L_i$ onto planes $T_i$ with $L_i F_i=I_k$, let $\xi_i$ be the wedge of the columns of $F_i$, and $\ell_i^0$ the wedge of the rows of $L_i$. Suppose that for each $i\ne j$ there is a functional $\eta_{ij}$ on $k$-vectors taking value one on $\xi_j$, zero on every other $\xi_l$, and killing all first-order changes of $\xi_i$. Put
$$
 \ell_i=\ell_i^0-\sum_{j\ne i}\ell_i^0(\xi_j)\eta_{ij},\qquad
 G(t,t)=\sum_i\ell_i(t)^2+\left\|t-\sum_i\xi_i\ell_i(t)\right\|^2 .
$$
This is positive definite since vanishing of the first sum makes the remaining term $\|t\|^2$. The pairings are $\ell_i(\xi_j)=\delta_{ij}$, hence $G(\xi_i,t)=\ell_i(t)$ by polarization. The log derivative of $\sqrt G$ at $T_i$ under an ambient velocity $D$ is the derivative of $\det(L_i(I+sD)F_i)$ at zero, equal to $\operatorname{tr}(P_iD)$. A wedge of covectors with two factors killing $T_i$ kills all first-order changes because each term changes just one column.

Padding examples by fixed coordinate axes or unused coordinates preserves the projections with added common identity or zero blocks. Give the exterior summand carrying the original example its given form and all other coordinate summands orthogonal positive definite forms. Wedge differentiation shows directly that cross blocks are zero.

## 4. Attaining the triple bound

Set $l=\min(d,\lfloor k/2\rfloor)$. When $l=1$ pad [the three-plane example in dimension four](atomic-three.md). Otherwise use $l$ copies of the following three projections on $\mathbb R^3$, with $\mathbf1$ the column of ones:
$$
 P_i=I-e_i(3e_i^\top-2\mathbf1^\top),\qquad i=1,2,3.
$$
Each has rank two because the row paired with $e_i$ gives one. Their mean is $(2/3)\mathbf1\mathbf1^\top$ of rank one. On the $l$ copies together, projection $i$ uses the same index on every copy. The three rows in the formula are independent, since $3I-2\mathbf1\mathbf1^\top$ has eigenvalues $3,3,-3$. Use these rows as coordinates on each copy. Each image plane now omits one coordinate per copy. The three coordinate wedges differ pairwise in $l\ge2$ positions. Taking the coordinate functional for wedge $j$ therefore kills all first-order changes of wedge $i$, exactly the hypothesis of section 3. Add $k-2l$ common identity and $d-l$ common zero dimensions. The resulting rank is $k-l$.

## 5. Four planes with a rank-one average

Assume (1) with $k\ge3$. When $d>k$ it suffices to construct the example for $d=k$ and pad. For $k=3$ use the [four planes for codimension two](rank-one-size.md) and pad. For $d=2$ condition (1) permits only $k=3,4$ in this range, both already constructed. We may therefore take $k\ge4$ and $3\le d\le k$.

### A diagonal matrix and a change of basis

Write $h=k-d$ and $q=(n-h^2)/2$. The latter is a nonnegative integer since $n$ and $h$ have the same parity. Form a diagonal matrix $A$ with the following entries.

* Include $h$ single entries equal to 2.
* For each $1\le j<h$ include $h-j$ copies of the pair $(2j+2,-2j)$.
* Include $q$ more pairs $(s,2-s)$ with distinct first entries strictly between zero and one.

There are $d=h(h-1)/2+q$ pairs. On each pair $(s,2-s)$ write its diagonal block as the sum of two projections
$$
 \binom{1}{t}\begin{pmatrix}s/2&(2-s)/(2t)\end{pmatrix},
 \qquad
 \binom{1}{-t}\begin{pmatrix}s/2&-(2-s)/(2t)\end{pmatrix},
$$
where $t>0$. Use the identity for both projections on every single entry. This gives $A=P_1+P_2$ with both ranks equal to $k$. The identity of each row on its column proves idempotence even on pairs with negative entries.

For each negative coordinate of $A$ choose a distinct positive coordinate of opposite value. There is exactly one unused positive entry of each value $2,4,\dots,2h$, in addition to the $2q$ ordinary entries. Let $C$ swap the matched coordinates. On the other coordinates, with distinct positive values $a_i$, use the symmetric matrix
$$
 C_{ij}=\frac1{a_i+a_j}.
$$
Every square submatrix of this latter block is nonsingular. A vanishing linear combination of $r$ columns on $r$ rows would give a rational function with $r$ distinct zeros and denominator of degree $r$ but numerator of degree at most $r-1$. Its residues must then be zero. In particular $C$ is invertible. Now $AC+CA$ is zero on the swapped blocks and is the all-ones matrix on the remaining nonempty block. Therefore taking $P_3=CP_1 C^{-1}$ and $P_4=CP_2 C^{-1}$ gives
$$
 \operatorname{rank}\sum_{i=1}^4 P_i
 =\operatorname{rank}\big((AC+CA)C^{-1}\big)=1 .
$$

### Compatibility with a single area

For small enough $t>0$ the sum of **every two** image spaces is the ambient space. For $T_1,T_2$ this follows from the two differing slopes and for $T_3,T_4$ by conjugation. For a cross pair let $t$ tend to zero in the spanning columns. The first pair tends to the space $W$ containing the single entries and the first coordinate in each pair. The other pair tends to $CW$. The swaps take selected positive coordinates to every negative coordinate. On the remaining block, the $q$ second coordinates of the ordinary pairs are covered modulo $W$ by the images of their $q$ first coordinates, by the square submatrix property. This proves $W+CW=\mathbb R^n$, so full rank persists for small positive $t$. No limit of the projections themselves is needed.

Fix $i\ne j$. Each of the three other planes $T_l$ with $l\ne j$ supplies a subspace $H_l\subset T_j^*$ of restrictions of covectors killing $T_l$. Each has dimension $d$ by the pairwise span property. Together they span $T_j^*$ because their simultaneous annihilator equals the common intersection of all four planes. Any vector there would be fixed by the mean, impossible for a rank-one operator of trace $k>1$.

We need two independent restrictions from $H_i$ and one each from the remaining $H_b,H_r$, all four independent. For $d\ge4$ choose greedily. For $d=3$ at least one of $H_b,H_r$ differs from $H_i$, since the total span has dimension $k\ge4$. Label it $H_r$. Choose one vector of $H_i$ outside $H_r$, a second independent one from $H_i$, then a third independent one from $H_b$. Their three-space is different from $H_r$, so take a fourth outside it from $H_r$.

Extend to a basis of $T_j^*$, lifting the four chosen covectors with the prescribed vanishings. Their wedge with the remaining lifts evaluates nontrivially on $\xi_j$ and vanishes on all other $\xi_l$. Two factors kill $T_i$, so after rescaling it is the required $\eta_{ij}$. Section 3 concludes the proof.

## 6. Scope and checks

This settles precisely when four can suffice for rank one with $k\ge3$, and gives the minimum rank for three. Together these close the general sufficiency question about the earlier lower bound in the negative. For example $k=d=3$ passes the earlier bound for three but needs four. We have no general sufficiency theorem here for five or more. The dimension argument and two-idempotent symmetry have classical antecedents. The matching constructions with a common area are proposed results with no priority claim.

[SmallMixtures.lean](SmallMixtures.lean) checks the rank inequality $k\le2\operatorname{rank}M$ from the three idempotent identities and mixing assumptions, including the injection and dimension comparison. It also checks the two scalar splitting identities. The remaining arguments are hand proofs.

Run **python3 -B -W error small_mixtures.py** with SymPy 1.14.0. [The exact script](small_mixtures.py) verifies the triple block and seven rational four-plane sums up through $k=15,d=10$. For $k=4,d=3$ it solves for the correcting functionals directly using the tangent spaces and constructs the entire 35 by 35 quadratic form. A left inverse of its Gram factor certifies positive definiteness.
