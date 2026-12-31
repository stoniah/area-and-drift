# How close to orthogonal can projections be and still lose rank?

**Proposed sharp order.** Within the class of area-decreasing projections, if every preferred projection is within $\eta$ of orthogonal in operator norm, then the largest possible fraction of dimensions lost by averaging is of order **$\eta^4$** as $\eta\downarrow0$, allowing dimension to vary. This remains sharp even for smooth strongly convex totally convex exterior norms. The order concerns the worst case over dimensions. For a fixed plane dimension $k$ a nonzero loss costs at least one full dimension.

For context, [De Rosa and Tione](https://arxiv.org/pdf/2011.09922#page=2) give the lower rank bound AC1 in a $C^1$ neighborhood of area, and a stronger condition in a $C^2$ neighborhood. See also [Chang, Jian, Martinian and Moubarak](https://www.math.umd.edu/~mariakc/REU2023/Posters/DeRosa1.pdf) on openness. Here we measure only the inclination of the projections, uniformly in dimension, and assume global area decrease. We impose no uniform control on the values of the area or on its second derivatives. This is a hand proof pending independent review. Historical priority is unresolved.

**A second proof.** The [fourth-power budget](rank-stability.md) gives a stronger estimate in terms of individual singular values, and permits approximate rank. It replaces the large-angle threshold with a continuous choice of partial rotation. Sections 4–5 below give the matching lower construction for both arguments.

## 1. Statement

Let $F$ be any positive $C^1$ unoriented area on $k$-frames in real Euclidean $n$-space with $0<k<n$ and the usual absolute determinant change of basis. Write $a(T)$ for its logarithm on orthonormal frames spanning $T$. Denote the canonical projection from the log derivative by $P_T$, as in [the frame convention](horizontal.md), and the orthogonal projection by $Q_T$. Put $E_T=P_T-Q_T$. Thus $E_T=Q_T E_T(I-Q_T)$. Assume for every $T$
$$
 \|E_T\|_{\rm op}\le\eta,\qquad F(P_T X)\le F(X)
$$
where a degenerate frame is assigned zero. We allow equality. Given any probability on planes let $A=\mathbb E P_T$ have rank $r=k-m<k$. Then for $0\le\eta\le1/128$,
$$
 m\ \le\ 700\,\eta^4 r . \tag{1}
$$
In the other direction there is an absolute $c>0$ such that for every sufficiently small $\eta>0$ there are examples with $m/r\ge c\eta^4$, and examples with $m=1$ and $k=O(\eta^{-4})$. In both cases the whole exterior norm can be smooth off zero, with positive definite Hessian of its square and simple gradients at simple inputs. The constants are incidental.

The estimate is invariant under transposing all the projections. Positive factors depending on $T$ are absorbed by changing the probability. This applies in particular to unnormalized stresses in the atomic condition.

## 2. Two elementary bounds and the range of the mean

A frame varying by a single unit-speed principal rotation has log-area derivative of modulus at most $\eta$. Indeed only the moving column contributes to the trace pairing with the logarithmic derivative, and its velocity is normal to the current plane. Integrating one principal angle at a time gives
$$
 |a(S)-a(T)|\le\eta\sum_j \theta_j(S,T). \tag{2}
$$
A second bound follows by projecting an orthonormal frame of $S$ onto $T$. If the matrix of the projection in the two orthonormal bases is $D$, then
$$
 a(S)\ge a(T)+\log|\det D| . \tag{3}
$$

Fix $U=\operatorname{im}A$, and use $Q$ for its orthogonal projection. For each $T$ use principal vectors $u_i$ in $U$ and $t_i$ in $T$, $1\le i\le r$. Write
$$
 t_i=c_i u_i+s_i v_i,\qquad n_i=-s_i u_i+c_i v_i,\qquad
 c_i=\cos\theta_i,\quad s_i=\sin\theta_i .
$$
For positive angles the $v_i$ are orthonormal in $U^\perp$ and the $n_i$ are in $T^\perp$. Complete the $t_i$ to an orthonormal basis of $T$ with an $m$-plane $W\subset U^\perp$ orthogonal to all these $v_i$. When $s_i=0$ omit the unused $v_i,n_i$ and put the corresponding coefficients below equal to zero.

Write $d_i=\langle t_i,E_T n_i\rangle$, $L=\sum s_i^2$ and
$$
 \ell=r-\operatorname{tr}(Q P_T)=\sum_i(s_i^2+s_i c_i d_i).
$$
This uses $u_i=c_i t_i-s_i n_i$. Since $QA=A$ and each $P_T$ has trace $k$,
$$
 \mathbb E\ell=-m,\qquad m+\mathbb E L\le\eta\sqrt{r\,\mathbb E L},
 \qquad \mathbb E L\le r\eta^2. \tag{4}
$$
This alone gives $m\le r\eta^2/4$ by completing the square in $\sqrt{\mathbb E L}$. It is a version of the trace argument behind [De Rosa and Tione, Proposition 3.4](https://arxiv.org/pdf/2011.09922#page=7). We will recover the extra factor $\eta^2$ from (3).

Fix any $m$-plane $W_0\subset U^\perp$. Put $T_0=U\oplus W_0$, $H=Q E_{T_0}(I-Q)$ and
$$
 X=(I-Q)Q_T Q=\sum_i s_i c_i v_i u_i^\top .
$$
The advantage of a **fixed** $H$ is that the mean of $(I-Q)P_TQ$ vanishes. By trace Cauchy–Schwarz and $\|H\|_{\rm op}\le\eta$,
$$
 \begin{aligned}
 |\mathbb E\operatorname{tr}(HX)|
 &\le \eta^2\mathbb E\big[\|(I-Q)Q_T\|_F\,\|(I-Q_T)Q\|_F\big]\\
 &=\eta^2\mathbb E\sqrt{(m+L)L}\le\eta^2(m/2+\mathbb E L). \tag{5}
 \end{aligned}
$$
Here we used $E_T=Q_T E_T(I-Q_T)$. All quantities in expectations can be written without choosing principal vectors.

## 3. Comparing through a common reference plane

The key pointwise inequality is
$$
 \ell \ \ge\ \operatorname{tr}(H X)-592\eta^2 L-6\eta m . \tag{6}
$$
Call angles with $s_i\le16\eta$ small, the rest large. In $T$ replace just the small-angle columns $t_i$ by $u_i$ to obtain $T_b$. Instead replace just the large-angle columns by $u_i$ to obtain $T_s$. Both retain $W$. Choose an orthogonal $J$ fixing $U$, taking $W$ onto $W_0$ and equal to the identity off $W+W_0$. Thus $J-I$ has rank at most $2m$ and norm at most two.

Use (3) to project $T_b$ onto $T$, and $JT_s$ onto $T_0$. Call the two determinants $D_-$ and $D_+$, choosing matched bases on the common columns. Their nontrivial square blocks are
$$
 C-D S,\qquad C+D' S,
$$
where $C,S$ are the diagonal cosines and sines of the small positive angles, $D_{ij}=\langle t_i,E_T n_j\rangle$ and $D'_{ij}=\langle u_i,HJ v_j\rangle$ on these indices. This follows by expanding the unchanged columns first. For the second matrix $Jv_j\perp W_0$ as required. Both coefficient matrices have operator norm at most $\eta$.

From (2), changing the residual $m$-plane at the base costs at most $\pi\eta m/2$. Moving $T_s$ to $JT_s$ costs at most $\pi\eta m$ since they share at least $k-2m$ dimensions. Removing the large angles costs $\eta\sum_{\rm large}\theta_i$ on either side. Consequently
$$
 \begin{aligned}
 a(T)&\le a(T_b)-\log D_- \le a(T_0)+\eta\sum_{\rm large}\theta_i+\pi\eta m/2-\log D_-,\\
 a(T)&\ge a(JT_s)-\eta\sum_{\rm large}\theta_i-\pi\eta m
 \ge a(T_0)+\log D_+-\eta\sum_{\rm large}\theta_i-\pi\eta m.
 \end{aligned} \tag{7}
$$
The determinants are positive in the indicated bases, as follows also from the next estimate.

For $\|B\|_{\rm op}\le1/2$ one has
$$
 |\log\det(I+B)-\operatorname{tr} B|\le 2\|B\|_F^2
$$
by the log series and $|\operatorname{tr}(B^j)|\le\|B\|_F^2\|B\|_{\rm op}^{j-2}$ for $j\ge2$. Here $B=-DSC^{-1}$ or $D'SC^{-1}$. Since $s_i\le1/8$ on the small set, each remainder costs at most $8\eta^2 L$. Write $h'_i=D'_{ii}$. With $2\theta_i\le\pi s_i$, (7) gives
$$
 0\le\sum_{\rm small}\left[-\log(1-s_i^2)+(d_i-h'_i)s_i/c_i\right]
 +16\eta^2 L+\pi\eta\sum_{\rm large}s_i+3\pi\eta m/2 .
$$
On the small set the replacement of $-\log(1-s_i^2)$ by $s_i^2$ costs at most $2s_i^4$ per term. The replacement of $s_i/c_i$ by $s_ic_i$ costs at most $4\eta s_i^3$ after the coefficient. Together with the two remainders these errors are at most $(512+64+16)\eta^2 L$.

Replace $h'_i$ by $h_i=\langle u_i,H v_i\rangle$ in the resulting sum. The cost is at most $2m\cdot 2\eta/8$ by the rank and norm bounds for $J-I$, since the small part of $X$ has norm at most $1/8$. The large terms satisfy
$$
 s_i^2+(d_i-h_i)s_ic_i\ge s_i^2-2\eta s_i\ge\pi\eta s_i.
$$
Adding them absorbs the large-angle cost. This proves (6).

Taking expectations in (6) and using (4) and (5) gives
$$
 (1-6\eta-\eta^2/2)m\le593\eta^2\mathbb E L\le593\eta^4 r,
$$
which implies (1). The argument uses the global projection inequality only twice per plane.

## 4. A matching construction in a shrinking chart

We modify the [four-plane area](strict-four.md) so that an inclination of order $R$ produces a negative average eigenvalue of order $R^4$ in a single four-dimensional block. The [block extension](strict-block.md) will then turn this into rank loss. The radius $R$ here is unrelated to the rank $r$ in (1).

Use the same graph coordinates
$$
 X=\begin{pmatrix}t+u&c+d\\c-d&t-u\end{pmatrix},\qquad
 y=(c,d),\qquad |X|^2=t^2+u^2+|y|^2 .
$$
Fix $\lambda=10^{-3}$, $\tau=10^{-2}$, $b=10^{-3}$. Fix a smooth even convex function $K$ on the line, zero for $|x|\le 2b$, with $K'(1/100)>1$. For example take $K''$ to be an even pair of nonnegative smooth bumps supported inside $2b<|x|<1/100$ with integral two on each side, and integrate twice with zero initial data.

For sufficiently small $R>0$ put
$$
 a_*=\lambda\tau^4 R^2/4,\qquad \delta=\lambda\tau^2 b^2 R^2/8,\qquad
 p(t)=a_*+\lambda t^4/R^2 .
$$
On $|X|\le R$ define the graph area by
$$
 g(X)=1+\delta t^2+(1/32+t^2)|y|^2+
 \max_{v\in\mathbb R}
 \left[uv-\tfrac12 p(t)v^2-R^2K(v/R)\right]. \tag{8}
$$
The unique maximizer solves $u=p(t)v+R K'(v/R)$, is smooth and satisfies $|v|<R/100$ by monotonicity. The maximum lies between zero and $|uv|$. Hence
$$
 1\le g\le1+R^2/16,\quad
 g_t=2t(\delta+|y|^2-\lambda t^2v^2/R^2),\quad g_u=v,\quad
 g_y=(1/16+2t^2)y .
$$
In particular $\nabla g=O(R)$ uniformly. These estimates depend only on the fixed construction.

### Curvature in the chart

As in [the four-plane proof](strict-four.md), test $Q_g=d^2g[H,H]-D(g)\det H$ where $H=(s,h,w)$ in these coordinates,
$$
 D(g)=(g_t^2-g_u^2-g_c^2+g_d^2)/(2g),
 \qquad\det H=s^2-h^2-w_1^2+w_2^2 .
$$
Write $Y=|y|^2$, $V=v^2$. For all sufficiently small $R$ we have
$$
 |D(g)|=O(R^2),\qquad D(g)\le\delta/4+Y/4-V/4 .
$$
Indeed $g_t^2\le12R^2(\delta+Y+V)$ by squaring and the small size of all three terms. The $g_y$ coefficient is below $1/4$ and $1\le g\le 3/2$. Differentiation of (8) gives
$$
 d^2g[H,H]=(2\delta+2Y-6\lambda t^2 V/R^2)s^2+
 8ts\,y\cdot w+(1/16+2t^2)|w|^2+
 \frac{(h-p'(t)v s)^2}{p(t)+K''(v/R)} .
$$
The denominator is bounded above by a fixed $M\ge1$ independent of $R$. Bound the square term below by $h^2/(2M)-16\lambda^2 R^2 V s^2/M$, and the mixed term by $-Ys^2/2-32R^2|w|^2$. Since $6\lambda<1/16$, shrinking $R$ if necessary gives
$$
 Q_g\ge(\delta+Y/2+V/8)s^2+h^2/(4M)+|w|^2/32 .
$$
No uniform lower curvature as $R$ decreases is required.

### Patching to Euclidean area

Let $e=(1-R^2/2)\sqrt{1+2|X|^2+(\det X)^2}$ on this chart, the corresponding scaled Euclidean area everywhere else. Then $e-g>R^2/4$ at $|X|=R$ and $e-g<-R^2/8$ for $|X|\le R/10$, by the same square-root bounds as in the four-plane proof. Also $\nabla e=O(R)$ and $d^2 e\ge I$ on this ball for small $R$ by smoothness and the Hessian $2I$ at the limiting origin.

Use $f=g+\phi(e-g)$ with $\phi$ the positive part convolved with an even nonnegative smooth probability density supported in $[-R^2/8,R^2/8]$. Write $\theta=\phi'(e-g)$. Then
$$
 \nabla f=(1-\theta)\nabla g+\theta\nabla e,\quad
 d^2f\ge(1-\theta)d^2g+\theta d^2 e,\quad
 0\le f-g\le C\theta R^2.
$$
The last estimate follows by integrating the nondecreasing derivative. Polarizing the numerator and comparing denominators gives $|D(f)-(1-\theta)D(g)|\le C'\theta R^2$. Thus $Q_f\ge(1-\theta)Q_g+\theta(1-C'R^2)|H|^2>0$ for nonzero $H$. This gives a smooth globally defined area equal to $e$ off the patch.

After dividing by $1-R^2/2$, the log ratio to Euclidean area is a function on two-planes of $C^1$ norm at most $C_0R$. Indeed the ratio is one off the patch, and on it the graph chart has uniformly bounded coordinate derivatives, with both area functions $1+O(R^2)$ and gradients $O(R)$. The positive horizontal test just proved is invariant under constant scaling.

### The negative eigenvalue

Put $t=\tau R$, $y=0$, $0\le v\le bR$, $u=p(t)v$. The penalty and its derivative vanish. These graphs are inside the central region where $f=g$. Taking the four signs of $t,u$ with equal probability gives the normalized average $\operatorname{diag}((1-z)I_2,zI_2)$ by the [sign calculation](strict-four.md), where
$$
 z=\frac{t g_t+u g_u}{2g}
 =\frac{2\delta t^2+(a_*-\lambda t^4/R^2)v^2}{2g}.
$$
At zero it is positive. At $v=bR$ it equals $-\lambda\tau^4 b^2 R^4/(4g)$. Thus every $z$ in $[-c_0 R^4,0]$ is available with $c_0=\lambda\tau^4 b^2/8$.

## 5. Achieving the order

By [the block lemma, sections 2–4 and 8](strict-block.md), the log correction just constructed extends to any number $q$ of four-dimensional blocks with $\sup_T\|P_T-Q_T\|_{\rm op}\le C_1R$, for a fixed $C_1\ge1$ independent of $q$. The lemma needs the small $C^1$ norm on one block. It does not need bounds on higher derivatives. Put $R=\eta/C_1$.

For $1\le m<q$, use $k=2q+m$ and $z=-m/(2(q-m))$. This is available whenever $m/(2(q-m))\le c_0 R^4$. Choose $m$ blocks uniformly to contribute three-planes, with one extra vertical coordinate line chosen uniformly. In the other blocks take the signed graphs. The direct sum rule gives vertical eigenvalues zero and horizontal eigenvalues $1+m/(2q)$ in the mean, so $r=2q$. For instance
$$
 m=1,\qquad q=1+\lceil 1/(2c_0 R^4)\rceil
$$
gives both asserted lower bounds. Taking $m=\lfloor c_0 R^4 q\rfloor$ also gives the order for arbitrarily large $q$. Smooth strong convexity and the projection property for the whole exterior norm follow from the positive horizontal criterion via [the extension argument](horizontal-smooth.md).

In particular the least plane dimension allowing loss of even one dimension under these hypotheses is of order $\eta^{-4}$. The construction uses very large absolute constants. It gives no practical estimate of the smallest example at a specific inclination.

## 6. Reproduction and limitations

[RankOrder.lean](RankOrder.lean) checks nine scalar implications, including the log bound, the final quartic estimate and the negative endpoint calculation. Run **python3 -W error -B rank_order_check.py** with NumPy and SymPy. The [program](rank_order_check.py) differentiates (8) symbolically, evaluates six signed averages exactly and compares the two compressed determinants against the full matrices in 300 seeded angle trials. The trials use ellipsoidal areas and test formulas, without attempting to realize the enormous full-dimensional construction. The geometric proof, uniform estimates and minimax order in dimension are hand arguments.
