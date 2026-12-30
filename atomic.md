# A rank-one average for a strictly polyconvex area in four dimensions

**Claim.** For every $k\ge2$ in dimension $k+2$, a norm from an inner product on the full exterior power can induce a strictly polyconvex integrand violating the rank inequality in the atomic condition. Four planes with equal weights suffice. This gives a negative answer to Question 11.8 as posed in [Jakimiuk, Kolasiński and Leśniak, *Geometry of the Atomic Condition*, v1](https://arxiv.org/abs/2607.22782v1). [A separate example](atomic-total.md) addresses their Question 11.4 on totally convex norms.

**Why it matters.** A plane has a two-dimensional first variation response in this example. Averaging four different responses leaves just one direction. Strict convexity of the norm used to measure area cannot rule out this collapse. The cited paper gives examples in codimension at least three, and describes numerical difficulties in codimension two in Remark 10.9(e). Here the norm is explicitly positive definite, with no limiting process.

This is a research note with a hand proof and separate exact coordinate checks. It has not been peer reviewed. Priority relative to other work remains unverified.

## 1. Which matrix is being averaged?

Use the Frobenius pairing $A:L=\operatorname{tr}(A^\top L)$. If $t$ is a nonzero simple $k$-vector spanning $T$, and $\phi(t)=\sqrt{G(t,t)}$ for an inner product $G$, put $F(T)=\phi(t)/|t|$ where $|t|$ denotes Euclidean volume. This is a smooth positive integrand, independent of orientation. It is strictly polyconvex in the sense of [Definition 8.2](https://arxiv.org/pdf/2607.22782v1#page=30) since the unit ball of $\phi$ is strictly convex. For the extension of Definition 3.3, extend the plane values smoothly and evenly on the ambient matrix sphere after the radial identification of the Grassmannian with its image. The positive and negative copies are disjoint, so tubular neighborhoods and a cutoff suffice. Choose the radial normalization to recover the original plane values and extend by $k$-homogeneity, as in JKL Remark 3.4.

Let $K_L$ denote the derivation applying $L$ to one wedge factor at a time and summing. The matrix in [Definitions 3.6 and 4.3](https://arxiv.org/pdf/2607.22782v1#page=10) satisfies
$$
 M(T):L=P_F(T)^*:L=\frac{B_F(T):L}{F(T)}
 =\left.\frac{d}{dh}\right|_{h=0}\log\phi\big(\Lambda^k(I+hL)t\big)
 =\frac{G(t,K_Lt)}{G(t,t)}.
$$
Indeed, the logarithmic derivative of Euclidean volume is $\operatorname{tr}(\Pi_T L)$, as follows by differentiating the Gram determinant in an orthonormal frame. The velocity of the orthogonal projection onto $(I+hL)T$ is $(I-\Pi_T)L\Pi_T$ plus its transpose, by the graph chart over $T$. The product of volume and $F$ therefore has the normalized derivative in Definition 3.6. Differentiating the square root gives the last identity. In particular rescaling $t$ has no effect. This normalization matters for averaging.

Condition 4.3(a) requires $\operatorname{rank}\int M(T)\,d\mu(T)\ge k$ for every probability on planes.

## 2. Four planes

Index the ambient coordinates by $0,1,2,3$ and write a bivector as
$$
 x=(t_{01},t_{02},t_{03}),\qquad y=(t_{23},t_{31},t_{12}).
$$
The order $31$ is intentional. Put $C=\operatorname{diag}(1,1,-1/2)$ and define
$$
 G(t,t)=|x+Cy|^2+\tfrac18|Cy|^2.
$$
It is positive definite because $C$ is invertible. Take the four choices $s=(1,b,c)$ with $b,c\in\{-1,1\}$, and set
$$
 x=3s,\qquad y=-2C^{-1}s=(-2,-2b,4c).
$$
Here $x\cdot y=0$, the simplicity relation. More explicitly
$$
 t=(1,0,-4c/3,-2b/3)\wedge(0,3,3b,3c).
$$
The four projective bivectors are distinct since $t_{01}=3$. They have $G(t,t)=9/2$ and the covector $G(t,\cdot)$ has coordinates
$$
 p=x+Cy=s,\qquad q=C(x+Cy)+C^2y/8=\tfrac34 Cs .
$$

For $L=\operatorname{diag}(\ell_0,\ell_1,\ell_2,\ell_3)$, each $x_i$ changes at rate $(\ell_0+\ell_i)x_i$. The rate for $y_i$ is $(\sum_{j=1}^3\ell_j-\ell_i)y_i$. Since $x_i p_i=3$ and $y_i q_i=-3/2$ for every $i$, we obtain
$$
 G(t,K_Lt)=9\ell_0+\sum_{i=1}^3(3-3/2-3/2)\ell_i=9\ell_0 .
$$
Thus every $M(T)$ has diagonal $(2,0,0,0)$.

To eliminate all off-diagonal entries, use the four orthogonal sign matrices $\operatorname{diag}(1,d_1,d_2,d_3)$ with $d_1d_2d_3=1$. They act by the same componentwise signs on $x$ and $y$, preserving $G$. On unoriented planes they permute the four choices transitively, since an overall minus sign is immaterial. The formula for $M$ is equivariant under conjugation by these matrices. No two coordinate characters agree, so the uniform mean is diagonal. Consequently
$$
 \boxed{\quad\tfrac14\sum_{b,c=\pm1} M(T_{b,c})=\operatorname{diag}(2,0,0,0).\quad}
$$
This has rank one and kernel dimension three. The required upper bound on the kernel is two. All Euclidean lengths $|t|$ also agree, so weighting by the unnormalized $B_F$ instead gives the same rank.

## 3. Lifting

For $k>2$ split the ambient space as $\mathbb R^4\oplus U$, $\dim U=k-2$, and fix a Euclidean unit volume element $\omega$ in $U$. Declare the summands of the exterior power by number of $U$ factors orthogonal. On $\Lambda^2\mathbb R^4\wedge\omega$ use the inner product above via $t\mapsto t\wedge\omega$, and on other summands use Euclidean inner products. Take the four planes represented by $t\wedge\omega$.

Off-block entries of $L$ change the number of $U$ factors or give zero. The $U$ block contributes its trace to the normalized derivative. Thus the mean has blocks $\operatorname{diag}(2,0,0,0)$ and $I_U$, giving rank $k-1$. This lifting argument follows the strategy of Theorem 10.8 in the cited paper. The four-dimensional example is the essential step.

## 4. Limits and checks

This norm fails the total convexity hypothesis in Definition 8.24. At $t=e_{01}$ its unique supporting covector is proportional to $e^{01}+e^{23}$, which is not simple. See the [projection criterion](area.md) for the distinction between contraction on simple vectors and on the whole exterior space. The example rules out strict convexity alone as a sufficient criterion for the exposed condition in Question 11.6 by the implication EC implies AC in Theorem 4.18. [The spectral theorem](atomic-spectrum.md) gives a classification for positive quadratic two-areas.

* [Atomic.lean](Atomic.lean) checks definiteness, the wedge coordinates, the energy and the average normalized bilinear expression for an arbitrary real four-by-four test matrix. The last identity uses all sixteen entries without the symmetry shortcut.
* [atomic_check.py](atomic_check.py) tests the wedge directly, computes all sixteen derivatives for each plane by elementary matrices, checks idempotence and trace, and checks the mean with exact rational arithmetic.
* The link from these identities to the definitions, the lifting argument and the literature comparison are by hand.
