# Lewis position gives a class of areas satisfying the atomic condition

**The result in plain terms.** Choose finitely many linear measurements of vectors. On a $k$-plane fit the largest ellipsoid whose measured radii have prescribed $p$-mean. Its reciprocal volume defines a way of measuring $k$-dimensional area. For every $1<p<\infty$ the area satisfies the scalar atomic condition. Its first variation separates any two distinct planes. The amount of separation is comparable, with constants depending only on $p$, to ordinary squared distance between two explicitly transformed planes. There is also an exact criterion for uniform quadratic separation in the **original** coordinates.

The optimization is classical Lewis position. See [Cohen and Peng, Sections 2–4](https://arxiv.org/pdf/1412.0588#page=6) and [Lee's notes, Section 1](https://homes.cs.washington.edu/~jrl/cse599au23/notes/lewis_weights.pdf). The trace comparison and its application to [Jakimiuk, Kolasiński and Leśniak (JKL), Questions 11.4 and 11.6](https://arxiv.org/pdf/2607.22782v1#page=46) are proposed results. This gives a sufficient class for Question 11.6 in every dimension and a positive class for the strengthened version of 11.4 with strict convexity. It does not settle either general classification. This is a hand proof. Priority remains unresolved.

## 1. Definition, statement and examples

Let $a_1,\ldots,a_m$ span $(\mathbb R^n)^*$ and let $L$ be the matrix with these rows. Assume $1\le k<n$. For any frame $X\in\mathbb R^{n\times k}$ of rank $k$ define
$$
 \mathcal A_p(X)^{-1}
 =\max\left\{|\det G|:\ \sum_i |a_i XG|^p\le k,\quad G\in\mathbb R^{k\times k}\right\}.
$$
Here and below row lengths are Euclidean. Right multiplication of $X$ by a basis change multiplies the area by the absolute determinant. Thus $\mathcal A_p$ is an unoriented density on simple $k$-vectors. Write $F_p(T)$ for its value on any orthonormal frame of the plane $T$. Write $P_T$ for the projection onto $T$ characterized by the first variation
$$
 \left.\frac d{dh}\log\mathcal A_p((I+hM)X)\right|_{h=0}=\operatorname{tr}(P_T M).
$$
For $k=1$ the result concerns the ordinary norm $\|Lx\|_p$. For $p=2$ the area is $\sqrt{\det(X^\top L^\top L X)}$. With $L=I$ and $k>1$ this construction generally differs from taking an $\ell_p$ norm of the minors. For instance, for $k=2$ use three unit row directions $120^\circ$ apart, each of length $(2/3)^{1/p}$. This frame is already balanced as in Section 2, so the area is one. The sum of the $p$th powers of its absolute minors is $(4/3)(\sqrt3/2)^p$, which equals one only at $p=2$.

**Theorem.** Choose an optimizing $G$ and let $U=LXG$. Replace each nonzero row $u_i$ by $w_i=|u_i|^{p/2-1}u_i$, keeping zero rows zero. The resulting matrix $W$ has orthonormal columns and the projection $H_T=WW^\top$ depends only on $T$. With $\theta=2/p-1$, for every pair of planes,
$$
 (1-\theta^2)\frac{\|H_T-H_S\|_F^2}{2}
 \ \le\ k-\operatorname{tr}(P_TP_S)\ \le\
 (1+\theta^2)\frac{\|H_T-H_S\|_F^2}{2}. \tag{1}
$$
The middle expression is strictly positive for distinct planes. Thus $F_p$ satisfies SAC, EC and AC. It admits a strictly convex, totally convex extension norm of class $C^1$ off zero on $\Lambda^k\mathbb R^n$.

The following characterize **both** USAC and QEC, with the original Euclidean Grassmannian distance.

* For $1<p\le2$ both always hold.
* For $p>2$ both hold exactly when, for **every** $k$-plane $T$, the forms nonzero on $T$ span the full ambient dual space. Equivalently for every $v\ne0$, the forms with $a_i v\ne0$ have span of dimension greater than $n-k$.

For example with $L=I$ both uniform conditions fail for $p>2$. With $m\ge2n-k$ forms in linear general position both hold for every $p$. At most $n-k$ forms can vanish on a given plane in this case. The bridge to the terminology is [JKL Definitions 4.9, 4.11, 9.3 and Remark 9.4](https://arxiv.org/pdf/2607.22782v1#page=14). The normalization by plane area is included in $P_T$.

## 2. First variation and the normalized frame

By polar decomposition on the right, one can take $G$ positive definite symmetric. It is the unique maximizer on this cone of
$$
 \log\det G-\frac1p\sum_i |a_i XG|^p.
$$
Indeed the expression is strictly concave, tends to minus infinity at singular matrices of bounded norm and is coercive at infinity by injectivity of $LX$. Scaling at a maximum gives $\sum |u_i|^p=k$, which proves equivalence with the constrained problem. The same compactness argument for nearby frames gives continuous dependence. All optimizers differ by right orthogonal multiplication. In particular orthogonal transformations of the columns preserve row lengths.

Write $B=XG$ for the balanced ambient frame. Define $D$ by rows $d_i=|u_i|^{p-2}u_i$ at nonzero rows and zero otherwise. Differentiating the unconstrained objective under $G\mapsto G(I+hR)$ for arbitrary $R$ is legitimate by polar decomposition. It gives
$$
 U^\top D=I=W^\top W.
$$
Differentiation of the optimal value in $X$ is justified by sandwiching the increment with the old and new positive definite optimizers. The derivative in $X$ is continuous jointly, including at a vanishing row since $p>1$. Therefore the area is $C^1$ and
$$
 P_T=B D^\top L .
$$
This fixes $T$ pointwise and has image $T$. If $H_T=H_S$, match the two orthonormal frames by a right orthogonal transformation. The inverse row operation is $u_i=|w_i|^{2/p-1} w_i$ at nonzero rows, with continuous extension by zero. Injectivity of $L$ then gives $T=S$.

## 3. Comparing oblique and orthogonal projections

Use $W,Z$ for the normalized frames of $T,S$, with rows $r_i e_i,s_i f_i$, respectively. Here $r_i,s_i\ge0$ and $e_i,f_i$ are unit vectors in $\mathbb R^k$. Use arbitrary unit directions at zero rows. Write $H=WW^\top$, $K=ZZ^\top$. Then
$$
 \sum_i r_i^2 e_i e_i^\top=\sum_i s_i^2 f_i f_i^\top=I,
 \qquad
 H_{ij}=r_ir_j(e_i\cdot e_j),\quad K_{ij}=s_is_j(f_i\cdot f_j),
$$
viewing directions as columns in the sums. By cyclicity the trace of $P_TP_S$ is the trace of the product of the two projections $UD^\top$ in measurement space. Their entries have the form $r_i^{1+\theta}r_j^{1-\theta}(e_i\cdot e_j)$ and the corresponding $s,f$ expression. Products vanish unless both indices belong to $J=\{i:r_i s_i>0\}$. For $i,j\in J$ put $t_{ij}=\log(r_i/s_i)-\log(r_j/s_j)$. Pairing ordered terms with their transposes gives
$$
 \operatorname{tr}(P_TP_S)=\sum_{i,j\in J}H_{ij}K_{ij}\cosh(\theta t_{ij}).
$$
The even power series yields $0\le\cosh(\theta t)-1\le\theta^2(\cosh t-1)$ for $|\theta|\le1$. The crucial endpoint bound is
$$
 \begin{aligned}
 \sum_{i,j\in J}|H_{ij}K_{ij}|\cosh t_{ij}
 &=\sum_{i,j\in J} r_i^2 s_j^2 |e_i\cdot e_j|\,|f_i\cdot f_j|\\
 &\le k.
 \end{aligned} \tag{2}
$$
Indeed the first equality again pairs transposed terms. Apply $2|uv|\le u^2+v^2$. The full sum for $(e_i\cdot e_j)^2$ is $k$ by summing first over $i$ and using the first frame identity. The other full sum is $k$ by summing first over $j$. Omitting indices only decreases these sums.

Thus the absolute difference of the two traces is at most
$$
 \theta^2\left(k-\sum_{i,j\in J}|H_{ij}K_{ij}|\right)
 \le\theta^2\big(k-\operatorname{tr}(HK)\big).
$$
This proves (1), since $2(k-\operatorname{tr}(HK))=\|H-K\|_F^2$. The lower constant is sharp already for lines. Use $W=(\cos t,\sin t)^\top$ and $Z=(\sin t,\cos t)^\top$ as $t\to\pi/4$. The orthogonal gap is $\cos^2(2t)$. The excess trace is $2\cos^2 t\sin^2 t[\cosh(2\theta\log\cot t)-1]$, whose ratio to the gap tends to $\theta^2$. These frames are realized by the inverse row operation with $L=I$.

Strict positivity gives SAC. The implications to EC and AC use JKL 4.13 and 4.18. By [the strict extension argument](strict-support.md) there is a strictly convex totally convex extension. Here $H_T$ acts in measurement space. It is generally distinct from the ordinary orthogonal projection $\Pi_T$ in the domain.

## 4. Uniform separation and its exact obstruction

Two orthonormal frames can be aligned by a right orthogonal transformation so that $\|W-Z\|_F\le\|H-K\|_F$. Indeed the squared distances are $2\sum(1-\cos\gamma_j)$ and $2\sum(1-\cos^2\gamma_j)$ in terms of principal angles. Each row has length at most one.

When $p\le2$ the inverse row operation $w\mapsto |w|^{2/p-1}w$ is Lipschitz on the unit ball by its bounded derivative. Recover $B$ by a fixed left inverse of $L$. The balanced frames have uniformly positive smallest singular value by compactness, continuity and full rank. Thus $\|\Pi_T-\Pi_S\|_F\le C\|H-K\|_F$. For instance bound $(I-\Pi_S)\Pi_T$ by applying the pseudoinverse of $B$ to the frame difference and use the equal ranks. This proves USAC via (1).

For $p>2$ with the spanning condition, at any fixed plane choose $n$ active rows forming a basis of the dual space. Their lengths in the normalized frame stay bounded away from zero in a neighborhood. On these rows the inverse operation is Lipschitz, including for varying directions, by subtracting the radial coefficients and using the reverse triangle inequality. These rows alone recover $B$. The same argument gives the local estimate. A finite cover controls all nearby pairs, and compactness plus injectivity of $T\mapsto H_T$ controls the pairs bounded away from the diagonal. This again proves USAC and hence QEC.

Suppose the condition fails. At a balanced frame $B$ for $T$ choose $v\ne0$ annihilated by every active row. Then $P_Tv=0$ so $v\notin T$. Let $B_t=B+t v e_1^\top$ with $e_1$ the first coordinate vector of the frame domain. Its plane $S_t$ moves to first order, so $\|\Pi_{S_t}-\Pi_T\|_F$ is comparable to $|t|$. The maximizing positive definite correction $G_t$ for $B_t$ is $I+O(|t|^p)$. Indeed at every positive definite $G$ the objective changes from the one for $B$ by precisely
$$
 -|t|^p \sum_{i:\,a_iB=0}|a_i v|^p |e_1^\top G|^p/p.
$$
Its gradient change is $O(|t|^p)$ near $I$. Strong concavity there follows from the Hessian of $\log\det$ and convexity of the penalty. Continuity places the optimizers in this neighborhood, proving the estimate by the first-order equations.

Consequently $D_t-D=O(|t|^{p-1})$. On active rows the difference is $O(|t|^p)$, while new rows have length $O(|t|)$ before applying the power in $D_t$. For any QEC candidate $N(T)$ in [JKL 9.3](https://arxiv.org/pdf/2607.22782v1#page=35), put $M=N(T)^\top$. The two annihilation conditions imply $M B=0$ and $D^\top L M=0$. Hence
$$
 P_{S_t}:N(T)=\operatorname{tr}\big((D_t-D)^\top L M (B_t-B)G_t\big)
 =O(|t|^p)=o(t^2).
$$
This contradicts QEC for every such candidate, proving necessity also for USAC. The equivalent dimension condition is immediate by asking whether the common kernel of the forms nonzero on $v$ contains a $k$-plane.

**Limits.** This result concerns a particular fitted ellipsoid density for a fixed family of measurements. Different embeddings into $\ell_p$ can induce different densities. It does not give a decision test for arbitrary exterior norms, nor a regularity theorem for varifolds. For $p<2$ differentiability at zero rows is only asserted to first order.

## 5. Checks and provenance

[Lewis.lean](Lewis.lean) checks the hyperbolic cosine estimate by differentiation, the signed sum inequality and the tight-frame estimate, and combines them into the two-sided comparison under explicit scalar sum hypotheses. In particular the conversion of the weighted endpoint to the paired sum is an input there. The ellipsoid optimization, geometric identities and QEC argument are by hand.

Run **python3 -W error lewis_check.py** with NumPy 2.2.5 and SciPy 1.15.3. The [seeded script](lewis_check.py) tests 4,000 pairs of frames, including zero and tiny rows, checks the transpose relation for conjugate exponents, and approaches the lower constant on lines. It also independently solves 60 pairs of balance problems in embedded subspaces, differentiates the optimal values by finite differences and checks 12 coordinate tilts with exact formula $|t|^p/(1+|t|^p)$. The largest derivative discrepancy in the reference run was about $4.2\cdot10^{-9}$. This evidence is floating point.
