# Atomic rigidity for two-planes throughout the upper power interval

Measure a parallelogram by taking the $p$-norm of all its signed shadows on coordinate planes. If we mix the area responses of several different planes, can we get the rank of the response of just one? For $2\le p\le4$ **no, regardless of the dimension of the surrounding space**. This determines the whole upper side of the power problem for two-planes. Every $p>4$ already fails in four dimensions. When the exponent is below two the answer can [depend on dimension](angular.md).

The new step concerns $2<p<4$. The previous mixed-area argument controlled determinants. Rigidity follows here from a stronger trace inequality. We use a matrix of inner products between rows of a frame and a series of integer tensor powers. The diagonal terms of each high power can have the wrong sign individually. Their sum has the right sign after the frame is balanced.

This is a proposed hand proof. The central result needs no interval computations or numerical optimization.

## 1. Statement

Let $B$ be a real $n$ by two matrix of rank two. Its image is a two-plane $T$. Initially let $A$ be any injective $m$ by $n$ measurement matrix and let $x_i$ be the rows of $X=AB$. Set
$$
 E(X)=\sum_{i,j}|[x_i,x_j]|^p,\quad F(B)=(E(X)/2)^{1/p},
 \qquad L_B=(\nabla_B\log F)^\top,\quad P_T=B L_B ,
$$
where brackets denote the plane determinant. Differentiating $F(BR)=|\det R|F(B)$ gives $L_B B=I$ and invariance of $P_T$ under a change of basis. The response of log area to a linear velocity $D$ is $\operatorname{tr}(P_T D)$.

**Theorem.** For $2\le p\le4$ there is $c(A,p)>0$ with
$$
 2-\operatorname{tr}(P_TP_S)\ \ge\ c(A,p)\|\Pi_T-\Pi_S\|_F^p \tag{1}
$$
for all two-planes, where $\Pi$ denotes Euclidean orthogonal projection. It also holds for coordinate minors of codimension-two planes, with $2$ on the left replaced by the plane dimension. For ordinary coordinates in dimension $n\ge3$ the order in (1) is sharp.

* This gives the scalar atomic condition SAC. The functional $P\mapsto\operatorname{tr}((I-P_T)P)$ exposes $P_T$ and gives EC. An average with image contained in $T$ would have value zero, forcing all mass to be on $T$. Thus the atomic condition AC holds. Restoring area factors just reweights the distribution by a continuous positive function.
* For $2<p\le4$ in the measured two-plane problem the uniform scalar condition USAC and quadratic exposed condition QEC hold exactly when, at **every** plane, the rows of $A$ nonzero on it span the ambient dual. For $p=2$ the area is Euclidean after a fixed linear embedding, so the quadratic estimate always holds.
* The same conclusions apply to a finite positive measure of measurements with spanning support on the unit sphere of the dual. In that case $E$ is a double integral with product measure. Section 6 gives the details. This is a restriction on the distribution of the measuring two-forms.

## 2. A positive matrix representing the derivative

Assume $2<p\le4$ and put $b=p/2$. As in [the mixed-area proof](angular.md), choose the basis of each plane independently to give
$$
 r_i=|x_i|,\quad x_i=r_i e_i,\quad |e_i|=1,\quad
 W=\sum_i r_i^p,\qquad
 \sum_i r_i^p e_i^\top e_i=\tfrac W2 I,\qquad E(X)=1. \tag{2}
$$
Choose any unit direction at a zero row. The basis change is obtained by maximizing $\log\det R-\sum_i|x_i R|^p/p$ over symmetric positive definite $R$, then applying a common scale. The strict concavity and coercivity give existence and uniqueness before this rescaling. Right orthogonal invariance allows unconstrained variations by polar decomposition. Consequently balanced normalized frames of one plane differ only by a right orthogonal factor. Local choices depend continuously differentiably on the plane, by the implicit function theorem since the Hessian on the symmetric variables is negative definite. This uses $C^2$ of the power at zero.

For $c_{ij}=e_i\cdot e_j$ consider
$$
 k(c)=(1-c^2)^b+b(c^2-1/2)=a_0+\sum_{j\ge2}a_j c^{2j},
 \quad a_0=1-b/2,\quad a_2=b(b-1)/2.
$$
All coefficients are nonnegative, by the binomial series with $a_{j+1}=(j-b)a_j/(j+1)$ for $j\ge2$. The series and its derivative converge absolutely and uniformly on $[-1,1]$. Indeed $k'(c)=p c(1-(1-c^2)^{b-1})$ has finite limit at one, so monotone convergence gives $\sum 2j a_j<\infty$.

The sum $\sum_{i,l}(r_i r_l)^p k(c_{il})$ agrees with $E(X)$ **to first order** at (2). Their difference is
$$
 b\left\|\sum_i r_i^p e_i^\top e_i-\tfrac W2 I\right\|_F^2.
$$
Define $h=k'/p$, $d(c)=k(c)-c h(c)$ and the symmetric matrix
$$
 G_{il}=(r_i r_l)^{p-1}h(c_{il})
       +\mathbf1_{i=l}\,r_i^{p-2}\sum_j r_j^p d(c_{ij}).
 \tag{3}
$$
Differentiating the modified sum divided by $p$ gives $2GX$, using the two appearances of a row. A zero row has derivative zero by homogeneity. Since $E(X)=1$, this proves
$$
 L_B=2X^\top G A,\qquad X^\top G X=I/2 .
$$
**Both terms in (3) are positive semidefinite as matrices.** The first, including its diagonal, is a nonnegative sum of Gram matrices of the vectors $r_i^{p-1}e_i^{\otimes(2j-1)}$. For the diagonal correction
$$
 d(c)=(1-c^2)^{b-1}+(b-1)c^2-b/2.
$$
The weighted sum in a row is nonnegative since $(1-c^2)^{b-1}\ge1-c^2$ and $\sum_j r_j^p c_{ij}^2=W/2$ by (2). No individual sign is required of $d(c)$.

## 3. Bounding the matrix against another plane

Take a second normalized frame $C$ of $S$ with rows $y_i=s_i f_i$ of $Y=AC$. Write $H$ for its version of $G$. Set
$$
 M_X(Y)=\operatorname{tr}(Y^\top GY),\qquad
 J(X)_{il}=(r_i r_l)^b c_{il}|c_{il}|.
$$
We will prove
$$
 M_X(Y)\le1,\qquad
 2-M_X(Y)-M_Y(X)\ge \tfrac{a_2}{2}\|J(X)-J(Y)\|_F^2. \tag{4}
$$
Write $m_j$ for the contribution of the monomial $c^{2j}$ to $M_X(Y)$ before multiplying by $a_j$. For $j=0$ it is $W_X\sum_i r_i^{p-2}s_i^2$. The scalar tangent inequality $bt^2\le b-1+t^p$ gives
$$
 b m_0\le (b-1)W_X^2+W_X W_Y .
$$

For $j\ge2$ work on one ordered pair $i,l$. Write $c=e_i\cdot e_l$, $z=f_i\cdot f_l$, $u=s_i/r_i$, $v=s_l/r_l$, $\gamma=j/b\ge1$. The contribution on that pair, after symmetrizing the diagonal correction, is
$$
 m=(r_i r_l)^p\left[(1-\gamma)c^{2j}\frac{u^2+v^2}{2}
                      +\gamma c^{2j-1}zuv\right].
$$
The contribution is zero if either original length is zero, by (3). Let
$$
 x=(r_i r_l)^b |c|^j,\qquad y=(s_i s_l)^b |z|^j .
$$
If $cz\le0$, then $m\le0$. Otherwise divide by $x^2$. Since $1-\gamma\le0$, the arithmetic-geometric mean bound and two tangents yield
$$
 \frac m{x^2}\le uv[1+\gamma(z/c-1)]\le uv(z/c)^\gamma,\qquad
 b m\le (b-1)x^2+xy .
$$
For the last inequality use $bt\le b-1+t^b$ and $\gamma b=j$. This final bound holds also in the nonpositive case. Summing with weights, the self terms are $E(X)=E(Y)=1$ by the balancing identity, and Cauchy bounds the sum of the $xy$ terms by one, including the term $W_XW_Y$. This proves the first inequality in (4).

Write $n'$ for the reversed contribution of this pair. Then $x^2+y^2-m-n'\ge (x-y)^2/b$. For $cz\le0$ the stronger bound $x^2+y^2\ge(x+y)^2/2$ applies to this difference. At $j=2$ this gives one half the squared difference **with signs retained** in $J$. The constant term gives a nonnegative difference by the bound on $m_0$. Summation proves (4).

## 4. Trace, strictness and the sharp order

Let $U=L_B C$, $V=L_C B$. Least squares in the positive semidefinite form $G$ gives
$$
 \|U\|_F^2=4\|X^\top GY\|_F^2\le 2 M_X(Y)
$$
by $X^\top GX=I/2$, and the reversed bound holds for $V$. Hence
$$
 2-\operatorname{tr}(P_T P_S)=2-\operatorname{tr}(UV)
 \ \ge\ 2-M_X(Y)-M_Y(X)
 \ \ge\ \frac{b(b-1)}4\|J(X)-J(Y)\|_F^2 . \tag{5}
$$
The diagonal of $J$ gives every row length. Its remaining entries recover every inner product. Equality in the trace test therefore forces $XX^\top=YY^\top$, hence $T=S$ by injectivity of $A$.

For $p=4$, $J(X)$ has entries $h|h|$ for $h=(XX^\top)_{il}$. The scalar inequality $2\big\lvert h\lvert h\rvert-k\lvert k\rvert\big\rvert\ge(h-k)^2$, with outer bars around the difference, gives order four as in [the quartic proof](quartic-atomic.md). In detail the Frobenius distance between $XX^\top$ and $YY^\top$ controls that between $BB^\top$ and $CC^\top$ by a fixed left inverse of $A$. The latter controls the plane distance by applying $I-\Pi_S$ and using the uniform lower bound on the positive eigenvalues of $BB^\top$ from compactness.

For $2<p<4$ we can do better. Near the diagonal choose nearby normalized frames and rotate the second basis so $U$ is symmetric positive definite. The rotation tends to the identity by polar decomposition. The [mixed-area proof, section 2](angular.md) gives
$$
 2-\operatorname{tr}U\ge c\|B-C\|_F^p,\qquad 2-\operatorname{tr}V\ge0 .
$$
Indeed the Clarkson estimate there controls $\sum_{i,j}|[x_i-y_i,x_j]|^p$, which controls the displayed distance by the spanning condition and compactness. Put $D=I-U$ and $Q=I-V$. Then
$$
 D+Q=(L_B-L_C)(B-C)=O(\|B-C\|_F^2)
$$
since $F$ is $C^2$ near full-rank frames. By symmetry of $D$ and completing the square,
$$
 2-\operatorname{tr}(UV)
 =\operatorname{tr}(D+Q)+\|D\|_F^2-\operatorname{tr}(D(D+Q))
 \ge \operatorname{tr}(D+Q)-\tfrac14\|D+Q\|_F^2 .
$$
The fourth-order error is absorbed near the diagonal since $p<4$. The plane distance is bounded by a constant times $\|B-C\|_F$ there. Compactness and (5) handle separated pairs. For $p=2$ apply the Euclidean orthogonal projection formula on the image of $A$. This proves (1).

In ordinary coordinates take $T$ spanned by $e_1,e_2$ and replace $e_2$ by $e_2+t e_3$ to obtain $S$. Direct differentiation gives gap $|t|^p/(1+|t|^p)$. For codimension two the Hodge star is a signed permutation. Differentiating its transformation under an ambient map $R$ by $\det(R)R^{-\top}$ gives $P_{T^\perp}=I-P_T^\top$ for the complementary coordinate area. The gap and plane distance are unchanged by complementation.

## 5. When the quadratic estimate holds

Assume $2<p\le4$. Write $a_i$ for the measurement rows of $A$. Suppose first the active rows $\{a_i:a_i B\ne0\}$ span at every plane. We check that $T\mapsto J(X)$ is a $C^1$ immersion. It is $C^1$ at vanishing rows as well, since $b>1$ and the angular function $c|c|$ is $C^1$. If its derivative vanishes, each active row has fixed length to first order. Its derivative is thus an infinitesimal rotation. For two linearly independent nonperpendicular rows the off-diagonal entry forces equal angular speeds. With at least three projective directions this connects all active rows. Remove the common rotation. Spanning then forces the whole frame derivative to vanish.

With only two directions they must be perpendicular by balance. Rotate them to the axes. For columns $b_1,b_2$ of $B$ the rows not killing $b_1$ span the annihilator of $b_2$. Indeed they all kill $b_2$. If their rank were at most $n-2$, choose a two-plane in their common kernel. Every row active there kills $b_1$, contradicting the global spanning assumption. Thus vanishing length derivatives force $\dot b_1$ parallel to $b_2$ and similarly $\dot b_2$ parallel to $b_1$. This gives zero velocity of the plane.

The injective immersion of this compact manifold controls plane distance from below by a uniform linear factor. Equation (5) now gives USAC and hence QEC.

Conversely, if the active rows at $B$ fail to span, let $v\ne0$ be killed by all of them. Then $v\notin T$ by injectivity of $A$. Put $B_t=B+t v e_1^\top$ and let $S_t$ be its plane. Every minor involving only active rows and its frame gradient remain unchanged. Other minors are $O(|t|)$ with bounded derivative, so $L_{B_t}=L_B+O(|t|^{p-1})$. For every witness $N$ killing $T$,
$$
 \operatorname{tr}(P_{S_t} N)=t e_1^\top L_B N v+O(|t|^p).
$$
A positive quadratic lower bound on both sides forces the linear coefficient to vanish, leaving too small a remainder. This excludes QEC even under the convention requiring only $N B=0$ as the annihilation condition. See [De Rosa, Firester and Tsiamis, Definition 1](https://arxiv.org/pdf/2609.20459v2#page=5) and [Jakimiuk, Kolasiński and Leśniak, Definition 9.3](https://arxiv.org/pdf/2607.22782#page=35), with transposes adjusted for the trace convention. Ordinary coordinate measurements fail the spanning test when $n>2$.

## 6. Continuous measurements

Replace the rows by a finite positive measure $\mu$ on the unit sphere of the dual with spanning support. Use $x(a)=aB$ and replace the ordered sum by integration against $\mu\otimes\mu$. The same proofs apply with the following details.

* The norm $v\mapsto(\int |av|^p\,d\mu)^{1/p}$ is equivalent to Euclidean norm by spanning. This gives coercivity of the balancing problem. All differentiations can be made under the integrals on bounded sets of frames. The series and its differentiated angular series converge uniformly. Interpret (3) as a bilinear form with a double integral for the first term and a single integral for the diagonal multiplier. Tensor squares are still nonnegative by taking squared norms of integrals.
* The mixed-area proof uses the pushforward of $|aB|^p d\mu(a)$ to angles. Its least-gain step uses $\iint |[a(B-C),a' B]|^p\,d\mu(a)d\mu(a')$. As a function of $B-C$ with $B$ fixed, its $p$-th root is a norm by spanning and continuity on the support. The lower bound is uniform by compactness. At four, the map $D\mapsto((a,a')\mapsto aD(a')^\top)$ embeds symmetric matrices linearly into $L^2(\mu\otimes\mu)$ by the same reasoning. Use Cauchy to pass from the fourth to the second moment.
* In (5) use the $L^2(\mu\otimes\mu)$ norm. Equality of the kernels, or vanishing of their derivative, holds everywhere on the product of the supports by continuity. In particular one may test the diagonal even for an atomless measure. The active-row test uses all active points of the support. The preceding immersion argument works into this Hilbert space, by uniform first-order approximation in charts and compactness. The converse uses the same uniform bounds on the minors.

## 7. Scope, comparison and checks

This addresses a class of norms in [Question 11.6 of Geometry of the Atomic Condition](https://arxiv.org/pdf/2607.22782v1#page=46). For example the measured norm of a bivector $\xi$ is given by the $L^p$ norm of $\langle a\wedge a',\xi\rangle$ under product measure, up to scale. This is a norm by spanning. The argument does not assume that the given norm contracts on the entire exterior space under the induced projections. It makes no claim for arbitrary distributions of pairs, nor for all intermediate plane dimensions.

[De Rosa and Tione, Theorem 6.1 and Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26) give a rank bound in four dimensions. [De Rosa, Firester and Tsiamis, v2](https://arxiv.org/abs/2609.20459) give USAC on the range $2-7/(10\min(m,N-m))\le p\le2$ for $m$-planes in dimension $N$ and show failure of SAC above four when both dimension and codimension are at least two. Their latter example yields AC failure by [a further observation](power-window.md), also [checked by a kernel collision](recovery.md). Thus for ordinary two-planes in each dimension $n\ge4$ and $p\ge2$ the upper endpoint four is exact for AC, EC and SAC. This also applies in codimension two. Extending an equal-kernel example by zero rows adds the same directions to both kernels. Under complementation the kernels become their orthogonal complements because $\ker(I-P^\top)=\operatorname{im}P^\top$. The arbitrary-dimensional lower side is still unresolved here. The proof of (1) gives the [inverse estimates](recovery.md) with exponent $p$ in place of its four-dimensional gap exponent. No priority claim or regularity theorem is intended.

[GramPower.lean](GramPower.lean) checks ten parts of the reasoning, including both real-power tangents, finite tensor positivity for arbitrary integer order, the diagonal test, pair gaps, trace comparison and absorption identity. Frame balancing, the infinite series, assembly of the matrix representation and the geometric steps remain hand proofs. Run **python3 -B -W error gram_power.py** with NumPy 2.2.5, SciPy 1.15.3 and SymPy 1.14.0. The [script](gram_power.py) imports the [balancing routines](angular.py), tests direct derivatives on 1,536 pairs and 48 pullbacks and differentiates complementary minors directly in 15 cases. Floating-point diagnostics can detect mistakes but cannot prove (1).
