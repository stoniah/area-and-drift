# The smallest mixture that can collapse to one direction

A $k$-plane has a first-variation response of rank $k$. With a suitable way of measuring area, an average of such responses can have rank one. How many different planes does this take?

**In codimension two the exact minimum is $2+\lceil k/2\rceil$ for $k\ge2$.** The lower bound allows arbitrary positive probabilities and arbitrary projections, even if they do not come from any common area. The examples attaining it have equal probabilities and a single inner-product norm on the whole exterior space. For example, four planes suffice for $k=3$ in five dimensions and $k=4$ in six dimensions. Five suffice for $k=5,6$.

The proof has two parts. We first construct the matrices by starting with two coordinates for each plane and removing two or three linear dependencies. We then find one positive definite quadratic form that produces all those matrices by differentiation. This last requirement is important because arbitrary oblique projections need not be compatible with any one area.

## 1. Statement and lower bound in general codimension

Let $n=k+d$ with $k,d\ge2$. For a full-rank $n$ by $k$ frame $F$ let the area be a positive differentiable function of the frame with the absolute determinant change of basis rule. Its normalized response is the projection $P$ onto the span given by $P=F(\nabla_F\log\mathrm{area})^\top$. Under the ambient velocity $D$ the derivative of log area equals $\operatorname{tr}(PD)$. See [the definitions](atomic.md). A global transpose changes no ranks.

**Lower bound.** Suppose $M=\sum_{i=1}^m w_i P_i$ has rank one, with positive $w_i$ summing to one and $P_i$ rank-$k$ projections. Then
$$
 md\ge k+2d. \tag{1}
$$
In particular $m\ge 2+\lceil k/d\rceil$. One or two projections are excluded by [the two-plane argument](atomic-three.md). For two, the kernel of the average would meet the first range nontrivially and give a negative eigenvalue of the second projection.

Let $E=(\mathbb R^d)^m$, with inclusions $I_i$ and coordinate maps $R_i$. Factor $I-P_i=U_i V_i$ with $V_i U_i=I_d$. Stack $U_i$ horizontally as $U$ and $w_iV_i$ vertically as $J$. Then
$$
 M=I-UJ,\qquad A=I_E-JU,\qquad R_i A I_i=(1-w_i)I_d .
$$
The map $J$ takes $\ker M$ injectively into $\ker A$ since $UJ$ fixes $\ker M$. Thus $\operatorname{rank} A\le md-n+1$. If (1) fails, this is at most $d$. Every $R_i$ maps the range of $A$ onto $\mathbb R^d$ by the diagonal blocks. All those restrictions must therefore be injective. For any $y$ in this range, apply $R_i$ to see that $A I_i R_i y=(1-w_i)y$. Summing gives $Ay=(m-1)y$.

On the other hand $\operatorname{tr}M=k$ and $M$ has rank one. There is a nonzero $x$ with $Mx=kx$. We have $Jx\ne0$ as $k\ne1$, and $A Jx=J Mx=kJx$. Hence $Jx$ belongs to the range of $A$ and $k=m-1$. This contradicts $k>(m-2)d\ge m-1$ for $m\ge3,d\ge2$.

## 2. Attainment when $d=2$

For $k=2$ use [the existing three-plane quadratic example](atomic-three.md). For $k\ge3$ put $m=2+\lceil k/2\rceil\ge4$ and $s=2m-k-2$. Then $s=2$ for even $k$ and $s=3$ for odd $k$. Use the space $E=(\mathbb R^2)^m$ and the auxiliary space $\mathbb R\oplus\mathbb R^s$. Set
$$
 c=k/(m-1),\qquad \alpha=(m-1)/m,\qquad
 a=\begin{cases}0&s=2,\\1/(m-1)&s=3.\end{cases}
$$
In the horizontal two-space take the unit vertices $u_i$ of a regular $m$-gon centered at zero and rotate each by a quarter turn to obtain $v_i$. If $s=3$ regard these vectors as horizontal and let $e$ be the third unit vector. For $s=2$ take $e=0$. Define blocks
$$
 X_i=\begin{pmatrix}1&u_i^\top\\0&(v_i+e)^\top\end{pmatrix},
 \qquad
 Y_i=\begin{pmatrix}c&0\\(1-c)u_i&(1-a)v_i+ae\end{pmatrix}.
$$
Stack $X_i$ vertically and $Y_i$ horizontally. Direct multiplication gives
$$
 X_iY_i=I_2,\qquad \alpha YX=\operatorname{diag}(k,I_s). \tag{2}
$$
Indeed the vertices and their rotations separately sum to zero. Each sum of outer squares is $m/2$ times the horizontal identity. The horizontal coefficient in $YX$ is $m(2-c-a)/2=m/(m-1)$, and the vertical coefficient when present is $ma=m/(m-1)$.

Take $B=I_E-\alpha XY$. Its kernel is precisely
$$
 K=X(\{0\}\oplus\mathbb R^s).
$$
In fact every kernel vector belongs to the range of $X$, and (2) makes $X$ injective and gives the asserted kernel there. The quotient $V=E/K$ has dimension $2m-s=k+2$. Use any Euclidean coordinates on it. Let $U:E\to V$ be the quotient and $J:V\to E$ the map with $JU=B$. Since $R_i B I_i=I_2/m$, the maps
$$
 F_i=U I_i,\qquad L_i=mR_i J,\qquad Q_i=F_i L_i
$$
satisfy $L_i F_i=I_2$. Thus $Q_i$ project onto the two-planes $T_i=\operatorname{im} F_i$, and their mean is $UJ$. On $V$ the operator $I-UJ$ is induced by $\alpha XY$ on $E$. Its range is the single line obtained by projecting $X(\mathbb R\oplus\{0\})$ to the quotient. On this line it acts by $k$. Consequently the rank-$k$ projections $I-Q_i^\top$ have a rank-one mean.

## 3. Realizing the projections by one quadratic form

Write $\xi_i$ for the wedge of the two columns of $F_i$. We first show that for each $i$, the bivectors $\xi_j$ with $j\ne i$ are linearly independent modulo $T_i\wedge V$, the space of first-order changes of $\xi_i$. The following construction gives the actual separating functionals.

Fix $i\ne j$ and take two further distinct block indices $b,h$ avoiding $i,j$. Let $H_j$ be the row span in $\mathbb R^s$ of $u_j^\top,(v_j+e)^\top$, and similarly for the other blocks. For $s=2$ these spans are the whole space. For $s=3$ a normal is $e-v_j$. Any three such normals are independent because three distinct points on the horizontal unit circle are affinely independent. Hence one can choose two linearly independent vectors
$$
 z\in H_j\cap H_b,\qquad z'\in H_j\cap H_h .
$$
For $s=3$ the lines are distinct since a common nonzero vector would be perpendicular to three independent normals.

Choose a covector on $E$ supported on blocks $j,b$ whose restrictions to the parametrization $X(0,\cdot)$ on those two blocks give $z,-z$. This is possible by the definition of the row spans. It vanishes on $K$, so descends to a covector on $V$. Similarly use $z',-z'$ on $j,h$. The two descended covectors both annihilate $T_i$. Their wedge is zero on every $\xi_l$ except $\xi_j$ by disjointness of the remaining supports. It is nonzero there since the two rows on block $j$ are independent. Rescale it to a functional $\eta_{ij}$ taking value one on $\xi_j$. It vanishes on $T_i\wedge V$ as required.

The wedge $\ell_i^0$ of the two rows of $L_i$ takes value one on $\xi_i$ and has the desired first variation by the determinant derivative at the identity. Define
$$
 \ell_i=\ell_i^0-\sum_{j\ne i}\ell_i^0(\xi_j)\eta_{ij},
 \qquad
 G(t,t)=\sum_i \ell_i(t)^2+\left\|t-\sum_i \xi_i\ell_i(t)\right\|^2 .
$$
The correction changes no first variation at $\xi_i$. We have $\ell_i(\xi_j)=\delta_{ij}$, and $G$ is positive definite since vanishing of every term forces $t=0$. Its polarization satisfies $G(\xi_i,t)=\ell_i(t)$. In particular $G(\xi_i,\xi_i)=1$ and the logarithmic derivative of $\sqrt G$ at the plane $T_i$ under an ambient velocity $D$ is
$$
 \left.\frac{d}{dh}\det(L_i(I+hD)F_i)\right|_{h=0}
 =\operatorname{tr}(Q_i D).
$$

Finally on $k$-vectors use the norm $t\mapsto\sqrt{G(*t,*t)}$ with Euclidean Hodge star. For an ambient map $R$ near the identity, the star converts its $k$th exterior action into $\det R$ times the second exterior action of $R^{-\top}$. The normalized response at $T_i^\perp$ therefore equals $I-Q_i^\top$. These are distinct planes by the separating functionals. This proves attainment with one inner product and equal weights.

## 4. Scope and verification

This gives the exact support requirement for maximal rank loss in the codimension of [Jakimiuk, Kolasiński and Leśniak, Question 11.8](https://arxiv.org/pdf/2607.22782v1#page=46). Compare [the diagonal construction](weighted-faces.md) which works in all intermediate dimensions and codimensions with more planes. The interpolation here generally introduces cross terms. Total convexity is not asserted. The [three- and four-plane classification](small-mixtures.md) shows that the bound (1) can be insufficient in higher codimension, already for three-planes in six dimensions.

The projection sum belongs to a much broader subject of sums of matrices with prescribed conjugacy classes. Compare [Crawley-Boevey](https://arxiv.org/abs/math/0103101), which studies an irreducibility condition. The real construction here directly arranges the exterior interpolation as well. Priority is undetermined. This is a proposed hand proof.

[RankOneSize.lean](RankOneSize.lean) checks the general lower bound from the block factorization, dimension hypotheses, rank and eigenvalue, including nullity transfer and scalar action on the range. It also checks four identities in the construction. The geometric factorization, existence of the trace eigenvector, quotient construction and exterior interpolation are not fully formalized.

Run **OPENBLAS_NUM_THREADS=1 python3 -B -W error rank_one_size.py** with NumPy 2.2.5 and SymPy 1.14.0. [The script](rank_one_size.py) constructs exact rational Gram matrices for $k=3,4$ by solving directly for annihilating corrections. It checks positive definiteness and differentiates complementary minors independently. The determinants are 126353 and 9764533152 in the script's coordinates. The additional 58 floating-point checks through $k=60$ concern the projection sum alone.
