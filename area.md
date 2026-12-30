# Quadratic area, stationary planes and contractive projections

**Question.** Measure a parallelogram spanned by $x,y$ by $F(x\wedge y)=\sqrt{Q(x\wedge y)}$, with $Q(t)=G(t,t)$ positive definite on $\Lambda^2\mathbb R^n$. For each plane can one project the entire space linearly onto it without increasing the area of any parallelogram?

A bivector is **simple** if it is $x\wedge y$. It records an oriented parallelogram up to changes of basis of determinant one. A simple covector is a wedge of two linear functionals. We use $n\ge4$. For $n\le3$ every bivector and every two-form is simple.

**Answer.** The following properties are equivalent.

1. Every two-plane admits such a projection, testing simple inputs.
2. For every nonzero simple covector $A$, each positive stationary value of $A(t)^2/Q(t)$ on planes is globally maximal.
3. For each such $A$ there is exactly one positive stationary plane.
4. Every four-dimensional restriction passes the eigenvalue test below.

The projection, if available, is unique at each plane. When the test passes it decreases area strictly on every other plane. The result uses only the values of $Q$ on simple inputs, even though its formula uses a full positive definite extension.

The equivalence of a simple supporting covector with an area-decreasing projection is classical. See [Álvarez Paiva and Thompson, Definition 4.26 and Theorem 4.27](https://library.slmath.org/books/Book50/files/02AT.pdf#page=28) and [Busemann and Straus, *Area and normality*](https://msp.org/pjm/1960/10-1/pjm-v10-n1-p03-p.pdf). The point of the calculation here is to decide exactly when these supports work for quadratic areas. A second question about a prescribed norm on *all* exterior vectors has a different answer in Section 4.

## 1. Why stationary points decide the question

Represent the target by $t=e_1\wedge e_2$ in an adapted orthonormal basis. Write $d=Q(t)$. A linear projection $P$ onto its plane is the identity there, and $\Lambda^2 P(s)=A(s)t/d$ for a simple covector $A$ with $A(t)=d$. Conversely every such $A$ arises this way. In a wedge factorization the restrictions of the two factors to the plane form a basis, and normalizing that basis to the dual of $e_1,e_2$ uniquely determines the two rows of $P$. The area inequality is exactly $A(s)^2\le d Q(s)$ on simple $s$.

At any positive stationary point rescale the objective covector so $A(t)=d$. First variation of the quotient gives $A(h)=G(t,h)$ on the cone tangent space, spanned by $e_{12}$ and the mixed directions $e_{1j},e_{2j}$ with $j>2$. These directions follow by varying the two factors separately. Write the mixed coefficients as $b_j,c_j$. The unique simple completion is
$$
 A=d\left(e^1-\sum_{j>2}(c_j/d)e^j\right)\wedge
       \left(e^2+\sum_{j>2}(b_j/d)e^j\right).
$$
Indeed $d A_{ij}=b_i c_j-b_j c_i$ for $i,j>2$ by the Plücker relations. Thus at every plane there exists exactly one normalized stationary simple objective. A supporting projection must give that objective, and the objective gives the projection precisely when globally maximal there. This proves 1 iff 2, including uniqueness of the possible projection. Compactness supplies a positive maximum for every nonzero simple objective, so 3 implies 2. A single strict failure of 4 will disprove 2, and 4 implies 3.

## 2. The four-dimensional test

For each four-dimensional subspace $E$, restrict $Q$ to its six plane coordinates and denote the resulting positive definite matrix by $D$. Let $*$ be the Hodge star on two-forms in an oriented orthonormal basis of $E$. In the order $12,13,14,23,24,34$ it reverses the order with signs $+,-,+,+,-,+$. Let the eigenvalues of $D^{1/2}* D^{1/2}$ be
$$
 \lambda_1\le\lambda_2\le\lambda_3,\qquad
 -\mu_1,-\mu_2,-\mu_3,\qquad
 0<\lambda_1,\quad 0<\mu_1\le\mu_2\le\mu_3.
$$
The three positive and three negative signs follow from congruence. Reversing orientation just swaps the two lists of magnitudes.

**Necessary and sufficient condition.** On every $E$,
$$
 \boxed{ \max(\lambda_3-\lambda_1,\ \mu_3-\mu_1)\le \lambda_1+\mu_1. }
$$
This is still a continuum of tests for a general cost. It is an exact characterization. An efficient general algorithm remains a separate problem. One strict violation produces a suboptimal stationary plane for an explicitly constructible simple objective.

### Proof on a four-space

A nonzero vector $t$ is simple exactly when $t^T * t=0$. Choose an orthogonal eigenbasis $O$ as above. Write $\Delta=\operatorname{diag}(\lambda_1,\lambda_2,\lambda_3,\mu_1,\mu_2,\mu_3)$, $J_0=\operatorname{diag}(I_3,-I_3)$ and set $T=D^{-1/2}O\Delta^{1/2}$. Then
$$
 T^T D T=\Delta,\qquad T^T * T=J_0.
$$
For the second identity invert the diagonalization of $D^{1/2} * D^{1/2}$ and use $*^{-1}=*$. Inverting again gives $T J_0 T^T=*$. Thus $t=T(u,v)$ is simple iff $\|u\|=\|v\|$, and the transformed linear functional $T^T A$ likewise has two blocks of equal norm. This use of simplicity in the **dual** variables is essential.

Choose a positive stationary point with $\|u\|=\|v\|=1$. Rescale the linear functional so its pairing with the point equals the quadratic cost there. Differentiating the quotient on the nonzero null cone shows that the functional minus $\Delta (u,v)$ annihilates its tangent space. It is therefore a multiple of $(u,-v)$. Write $h=\lambda_1+\mu_1$, $L_i=\lambda_i-\lambda_1$ and $M_i=\mu_i-\mu_1$. The functional has blocks
$$
  ((L_i+t)u_i)_i,\qquad ((M_i+h-t)v_i)_i
$$
for a scalar $t$. Here $t$ denotes the shifted multiplier.

Suppose $0\le L_i,M_i\le h$. For $t<0$ the squared norm of the first block is at most $h^2+t^2$ while that of the second is at least $(h-t)^2>h^2+t^2$. Swapping the blocks rules out $t>h$ as well. Thus the shifted diagonal cost with entries $L_i+t,M_i+h-t$ is positive semidefinite. It agrees with the original cost on the null cone and maps the candidate to the rescaled functional.

Rescale any competitor of positive score to have the same linear response as the candidate. The difference in costs equals the shifted quadratic cost of their difference, hence is nonnegative. At equality the two vectors agree outside the kernel. At $t=0$ equality of the two functional norms forces $u$ supported where $L_i=h$. The kernel belongs to the opposite end $L_i=0$. Adding a nonzero vector there increases the first block length while leaving the second fixed, so equality cannot hold on the cone. The other endpoint is symmetric. This proves uniqueness including equality in the boxed test.

If $W=\lambda_3-\lambda_1>h$, take the unit top direction in the first block and a unit bottom direction in the second, for both the candidate and the functional. This is stationary since each block is an eigenvector and variation of either unit vector has zero first derivative. Its score is $4/(h+W)$. Mix the first direction with a perpendicular bottom eigenvector of its block, giving cosine $z=h/W$ against the top direction. The score becomes $(1+z)^2/(h+Wz^2)$, strictly larger by the inequality $(W+h)^2>4Wh$. Interchange the blocks for a violation on the other side.

### Why checking all four-spaces is exact

Two planes fit inside some four-space. If a candidate is stationary for the full problem then it remains stationary upon restriction to any such space containing it. The restricted objective is simple and nonzero because the candidate has positive score. Applying uniqueness in the span enlarged to dimension four rules out any distinct competitor of equal or better score.

Conversely, an offending restricted objective can always be extended, even when the cost couples $E$ to other directions. Use orthonormal coordinates in which the offending unit plane is $e_{12}$ and write the full first cost column as $(d,b,c,p)$ in the adapted blocks of Section 1. After rescaling, the restricted objective has radial component $d$, mixed components equal to the projections of $b,c$ into $E$, and its normal component is forced by simplicity. Choose the **full** objective $(d,b,c,b\wedge c/d)$. It is simple, agrees on $E$ and makes the plane stationary in every direction. The better competitor in $E$ still wins. Extending by zeros instead would generally fail.

## 3. What the classical example actually proves

[Busemann and Straus, §5, (5.13)–(5.14)](https://msp.org/pjm/1960/10-1/pjm-v10-n1-p03-p.pdf#page=24) consider
$$
 Q_\varepsilon(t)=\varepsilon |t|^2+(t_{12}+t_{34})^2,\qquad \varepsilon>0 .
$$
They already give the failure and the minimum $4\varepsilon/(1+\varepsilon)$ for $0<\varepsilon<1$. For example, the only possible projection at $e_{12}$ is the coordinate projection, by Section 1. For $s=(e_1+\sqrt z\,e_3)\wedge(e_2-\sqrt z\,e_4)$ the excess of input over projected squared area is
$$
 \varepsilon(1+z)^2+(1-z)^2-(1+\varepsilon)
 =z[(1+\varepsilon)z-2(1-\varepsilon)] .
$$
It is negative for small positive $z$ when $\varepsilon<1$.

The converse for **all** target planes follows in one spectral calculation. The perturbing vector is self-dual of squared length two. Hence the positive eigenvalues are $\varepsilon,\varepsilon,\varepsilon+2$, the negative magnitudes all $\varepsilon$. The criterion becomes $2\le2\varepsilon$. This gives the threshold one, including equality.

## 4. Changing the domain changes the theorem

[Jakimiuk, Kolasiński and Leśniak, Definition 8.24 and Lemma 8.25](https://arxiv.org/pdf/2607.22782v1#page=34) require a simple supporting covector for a **specified norm on the entire exterior power**. Here are three distinctions.

* Given projections on simple inputs, take the closed convex hull of all simple $F$-unit vectors. It is the unit ball of a norm, by symmetry and spanning. It lies in the original ellipsoid, so the two norms agree on simple vectors. Every one of the projections contracts this new norm on the whole exterior space. A different construction gives [a differentiable extension](atomic-total.md) by convex interpolation.
* For the original quadratic norm $\sqrt Q$, the unique norming covector at $t$ is $G(t,\cdot)/\sqrt{Q(t)}$. Hence contraction on all inputs at $t$ requires and suffices that $G(t,\cdot)$ be simple. In the classical example the covector at $e_{12}$ is $(1+\varepsilon)e^{12}+e^{34}$, which fails simplicity for every finite $\varepsilon$. Thus even a strict pass in Section 2 does not certify this version.
* In the class of **inner-product norms on bivectors** the stronger requirement for every plane forces the norm to come from a metric on the original vector space. This gives a special case of their Question 11.4 by classical linear preserver reasoning, as detailed below.

### Proof of the metric assertion

Identify vectors and covectors by the auxiliary Euclidean metric. Write $D$ for the symmetric positive definite operator of $G$. Suppose $D$ sends simple bivectors to simple bivectors. For each line $l$, every pair of planes represented by nonzero members of $D(l\wedge\mathbb R^n)$ meets in a line if distinct. Indeed the wedge of their representatives is zero by simplicity of the sum. Such a family either contains a common line or is contained in a three-space. To see this, choose two distinct members. A third missing their common line must be contained in their span by its intersections with them. A plane outside the span would meet the span along the common line and would miss that third plane.

Containment in $\Lambda^2 W$ for a three-space $W$ is impossible. The domain star contains a nonzero bivector orthogonal to $\Lambda^2 W$ by wedging a generator of $l$ with a vector in $W^\perp$. If $W^\perp=l$, wedge instead with any independent vector. This would contradict positive definiteness. Thus by dimensions the image is a full star. For the coordinate lines let their image stars have generating vectors $f_i$. The stars are distinct by invertibility. Their intersections give
$$
 D(e_i\wedge e_j)=c_{ij} f_i\wedge f_j
$$
with symmetric nonzero coefficients. The $f_i$ form a basis since their wedges span. Simplicity of the image of $(e_i+e_j)\wedge(e_k+e_l)$ and relabeling gives equality of the three complementary products $c_{ij}c_{kl}$ on every four indices.

Consequently $c_{ij}=\sigma a_i a_j$ with $\sigma=\pm1$. Take $\sigma$ the sign of $c_{12}c_{13}/c_{23}$, $a_1=\sqrt{|c_{12}c_{13}/c_{23}|}$, and $a_j=c_{1j}/(\sigma a_1)$ for $j>1$. The product relations show $c_{1i}c_{1j}/c_{ij}$ is independent of the pair $i,j>1$. Thus $D=\sigma\Lambda^2 L$, where $Le_i=a_i f_i$. Symmetry gives $\Lambda^2(L^{-1}L^\top)=I$. An operator with identity exterior square preserves every plane and hence every line, so it is $\pm I$. The skew case $L^\top=-L$ is impossible. Choose independent $x,y$ with $y\perp Lx$ to get zero quadratic value on $x\wedge y$. In the symmetric case the pair products of eigenvalues multiplied by $\sigma$ must all be positive. Using three indices forces $\sigma=1$ and a common sign of all eigenvalues. Replace $L$ by $-L$ if needed. This proves $D=\Lambda^2 L$ for positive definite $L$. The converse follows by taking exterior squares. The general preserver problem is classical, see [Westwick, *Linear Transformations on Grassmann Spaces*](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/linear-transformations-on-grassmann-spaces/7627529E16677612B75AC2394FC7CB75).

Write $S=L^{1/2}$. The volume is Euclidean after applying $S$ to the original space. By differentiating that volume as in [the first variation formula](atomic.md), the adjoints of the normalized matrices are $S^{-1}\Pi_{ST}S$. The orthogonal rank-two projections are all exposed in their convex hull since the functional $X\mapsto\operatorname{tr}(\Pi_{ST}X)$ has unique maximum at $\Pi_{ST}$ among them. This is preserved by similarity and transpose. By [§4 of the same preprint](https://arxiv.org/pdf/2607.22782v1#page=13) the exposed condition and hence the atomic condition follow. This reasoning does not cover arbitrary smooth totally convex norms.

**Status.** The spectral criterion and its use for area are hand derivations. [Area.lean](Area.lean) checks only the scalar Plücker uniqueness, multiplier inequalities, competing-score inequality and example arithmetic. See also the [atomic condition classification](atomic-spectrum.md). The separate [rank counterexample](atomic.md) addresses Question 11.8 under different hypotheses. Priority for the spectral formulation is unresolved.
