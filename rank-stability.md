# Rank and concentration from a fourth-power budget

Suppose the first variation of an area is an average of projections onto different planes. If that average has small rank, **how far apart can the planes be?** When each projection decreases area, a single fourth-power bound controls both the missing dimensions and the spread of the planes. It also works when the average has small singular values instead of exact zeros.

The proof below gives an independent and stronger upper bound than [the operator-norm estimate](rank-order.md). Its key step is to rotate each principal direction through a carefully chosen fraction of its angle. This makes the first-order terms in two determinant comparisons cancel against the average matrix.

## 1. Statement

Use an unoriented positive $C^1$ area $F$ of $k$-frames in real Euclidean $n$-space with $0<k<n$ and the usual absolute determinant change of basis. Write $a(T)$ for the logarithm on orthonormal frames of the plane $T$, $Q_T$ for the orthogonal projection, and $P_T$ for the [canonical projection](horizontal.md) in the convention with **image** $T$. Thus $P_T=Q_T+E_T$ with $E_T=Q_T E_T(I-Q_T)$. Assume that
$$
 F(P_T X)\le F(X)
$$
for every $T$ and every frame $X$, using zero area at rank-deficient frames. This only tests simple vectors.

For a matrix $B$ write $\|B\|_p$ for the Schatten norm, the $\ell_p$ norm of its singular values. Put
$$
 e=\sup_T\|E_T\|_4,\qquad A=\mathbb E P_T
$$
under any probability on the planes. Fix any $r$-plane $U$ with $0\le r\le k$, and put $Q=Q_U$, $m=k-r$. Let $\theta_1,\ldots,\theta_r$ be the principal angles of $U$ and $T$ in $[0,\pi/2]$. Put
$$
 S(T)=\sum_{i=1}^r\sin^4\theta_i,\qquad \delta=\|(I-Q)A\|_1 .
$$
**Proposed estimate.**
$$
 \boxed{\quad (m+\mathbb E S)^{1/4}
       \le 5 e + \big(\sqrt{1+e^2}\,\delta\big)^{1/4} .\quad} \tag{1}
$$
In the factor multiplying $\delta$, one can use $\sup\|E_T\|_{\rm op}$ in place of $e$. We impose no smallness condition. Here $\|Q_T-Q\|_4^4=m+2S$, by the two-dimensional principal-angle blocks.

* If $\operatorname{rank}A=r\le k$, take $U=\operatorname{im}A$. The missing dimensions and the average spread satisfy $m+\mathbb E S\le625 e^4$. Thus $e<1/5$ excludes rank loss in **every dimension**. Equality of rank to $k$ still allows nontrivial mixtures.
* With $\eta=\sup\|E_T\|_{\rm op}$ we have $e^4\le\min(k,n-k)\eta^4$ since $E_T$ maps $T^\perp$ to $T$. In particular the codimension as well as the dimension must be large for rank loss at small inclination. The [examples](rank-order.md) have $n=4q,k=2q+m$ and lose order $q\eta^4$ dimensions. Hence the order $e^4$ is also attained up to constants for large budgets.
* For approximate rank, take $U$ spanned by the leading $r$ left singular vectors. Then $\delta$ is the sum of the singular values after the first $r$. For $r=k$ and $e,\delta$ small the bound controls closeness to a single plane in mean fourth power.
* The statement applies to the transpose convention by transposing the mean first. If individual projections are weighted by positive areas, normalize the weights to a probability before applying (1).

In particular a uniform bound on the Schatten $p$ norm with $p>4$ cannot give a dimension-independent smallness test excluding rank loss. In the $m=1$ examples of [section 5](rank-order.md), $k=O(\eta^{-4})$ and $k^{1/p}\eta\to0$. For $1\le p\le4$ a bound below $1/5$ works by norm monotonicity. This identifies the critical exponent under projection decrease.

## 2. Two comparisons for log area

For any two $k$-planes $V,W$ with angles $\gamma_i$,
$$
 |a(V)-a(W)|\le e\left(\sum_i\gamma_i^{4/3}\right)^{3/4}. \tag{2}
$$
Rotate the corresponding orthonormal columns simultaneously along the principal arcs with angular velocities $\gamma_i$. At each time their velocities are normal to the moving plane and the velocity matrix has singular values $\gamma_i$. The trace derivative of log area pairs this velocity with the oblique part of the current projection in those coordinates. Schatten Hölder and integration give (2). In particular sharing at least $k-p$ dimensions costs at most $(\pi/2)e\,p^{3/4}$.

For $Y:V\to V^\perp$ extended by zero on $V^\perp$, let $G(V,Y)$ be the plane of the graph $v\mapsto v+Yv$. If $\|Y\|_{\rm op}\le1/2$ then
$$
 a(G(V,Y))-a(V)
 \ge \operatorname{tr}(E_V Y)-\tfrac12\|Y\|_2^2
       - e^2\|Y\|_4^2-3e^4 . \tag{3}
$$
Here is a precaution for large individual singular values. In $V^\perp$ project off the right singular vectors of $E_V$ with singular values greater than one. Call the resulting projection $D$ and put $Y'=DY$. At most $p\le e^4$ directions were dropped. The two graph planes share at least $k-p$ dimensions, so replacement costs at most $(\pi/2)e^4$ by (2). Also
$$
 |\operatorname{tr}(E_V(Y-Y'))|\le e\|Y-Y'\|_{4/3}\le e\,p^{3/4}/2\le e^4/2 .
$$
Now $B=E_V Y'$ has operator norm at most $1/2$. Apply projection decrease onto $V$ to the graph frame for $Y'$. Its ordinary Euclidean volume is $\det(I+Y'^\top Y')^{1/2}$ and its projected volume on $V$ is $\det(I+B)>0$. Thus the gain in $a$ is at least
$$
 \log\det(I+B)-\tfrac12\log\det(I+Y'^\top Y').
$$
The second log is at most $\|Y\|_2^2$. The first differs from $\operatorname{tr} B$ by at most $\|B\|_2^2\le e^2\|Y\|_4^2$. Indeed for $j\ge2$,
$|\operatorname{tr}(B^j)|\le\|B\|_2^2\,2^{2-j}$ and $\sum_{j\ge2}2^{2-j}/j\le1$. This proves (3). The term $3e^4$ can be omitted when $\|E_V\|_{\rm op}\le1$.

## 3. Matching the two linear terms

Choose a fixed $m$-plane $W_0$ in $U^\perp$ and let $T_0=U\oplus W_0$. Put $Q_0=Q_{T_0}$ and $H=Q E_{T_0}(I-Q)$, which maps $U^\perp$ to $U$. For each $T$ use
$$
 Y=(I-Q_T)Q Q_T,\qquad X=(I-Q)Q_T Q,\qquad Y_0=(I-Q_0)X.
$$
Write $s_i=\sin\theta_i$, $c_i=\cos\theta_i$, $L=\sum s_i^2$ and $\ell=r-\operatorname{tr}(Q P_T)$. The nonzero singular values of $Y,X$ are the nonzero $s_ic_i$. Hence both $Y,Y_0$ have operator norm at most $1/2$, squared Frobenius norm at most $L-S$ and fourth Schatten power at most $S$. The two linear terms in (3) are
$$
 \operatorname{tr}(E_T Y)=L-\ell,\qquad
 \operatorname{tr}(E_{T_0}Y_0)=\operatorname{tr}(H X).
$$
These are direct trace identities, using $Q_T E_T=E_T$ and $E_{T_0}Q_0=0$.

For detail on the angular comparison take an orthonormal basis $u_i$ of $U$, principal columns $t_i=c_i u_i+s_i v_i$ of $T$, and complete them to $T$ by an $m$-plane $W\subset U^\perp$. Columns $v_i$ at nonzero angles are orthonormal and orthogonal to $U$ and $W$. At zero angles omit the unused $v_i$. The graph $G(T,Y)$ rotates each $t_i$ back towards $u_i$ through
$$
 \phi_i=\arctan(s_i c_i)
$$
and retains $W$. Indeed $Yt_i=-s_i c_i(-s_i u_i+c_i v_i)$. The graph $G(U\oplus W,X)$ rotates $u_i$ forward by the same angle and retains $W$. It shares at least $r$ dimensions with $G(T_0,Y_0)$ since the latter is spanned by $W_0$ and all $u_i+X u_i$, and the former by $W$ and those same columns. No choice of a principal basis measurable in $T$ is needed.

For $0\le\theta\le\pi/2$ with $s=\sin\theta$, $c=\cos\theta$ one has
$$
 0\le\theta-\arctan(sc)\le2s^3 . \tag{4}
$$
In fact the sine subtraction formula gives
$$
 \sin(\theta-\arctan(sc))=\frac{s^3}{\sqrt{1+s^2 c^2}} .
$$
The difference is between $-\pi/2$ and $\pi/2$, so the sine determines its sign and bounds it by the chord inequality $x\le(\pi/2)\sin x$ for $0\le x\le\pi/2$. This gives (4).

Use (2) to compare $G(T,Y)$ with $U\oplus W$, and $G(U\oplus W,X)$ with $T$. Each comparison costs at most $2e S^{3/4}$ by (4). Switching the two residual planes at the base and at the graph costs at most $\pi e m^{3/4}$ altogether. Therefore
$$
 a(G(T,Y))-a(T)+a(G(T_0,Y_0))-a(T_0)
 \le 4e S^{3/4}+\pi e m^{3/4}.
$$
Applying (3) twice now gives
$$
 S-\ell+\operatorname{tr}(H X)
 \le (87/20)e(S+m)^{3/4}+2e^2\sqrt S+6e^4 . \tag{5}
$$
The angular constant uses $(4^4+\pi^4)^{1/4}<87/20$ by two-term Hölder. The cancellation of $L$ in this calculation is the reason for the tangent $s_i c_i$.

## 4. Averaging

Set $x=(m+\mathbb E S)^{1/4}$. Expand the left side of (5) in terms of $P_T$ and $E_T$. The expected value is
$$
 x^4-\operatorname{tr}((I-Q-H)A)
 -\mathbb E\operatorname{tr}\big(H(I-Q)E_T Q\big).
$$
Indeed $\mathbb E\ell=-m+\operatorname{tr}((I-Q)A)$ and $X=(I-Q)(P_T-E_T)Q$. The first trace has magnitude at most $\sqrt{1+e^2}\,\delta$ because $I-Q$ and $H$ have orthogonal images and annihilate $U$. The second integrand has magnitude at most
$$
 \|H\|_4\,\|(I-Q)Q_T\|_4\,\|E_T\|_4\,\|(I-Q_T)Q\|_4
 \le e^2 (m+S)^{1/4} S^{1/4}.
$$
This is Schatten Hölder after inserting $E_T=Q_T E_T(I-Q_T)$. The two geometric factors follow from the same principal-angle decomposition.

By Jensen applied to the powers $1/2$ and $3/4$, with $d=\sqrt{1+e^2}\,\delta$ we obtain
$$
 x^4\le d+(87/20)e x^3+3e^2 x^2+6e^4.
$$
If $x>5e$, the last three terms sum to at most $5e x^3$ since $87/20+3/5+6/125<5$. Hence $(x-5e)^4\le d$. This proves (1).

## 5. Relation to other estimates

The [trace argument of De Rosa and Tione, Proposition 3.4](https://arxiv.org/pdf/2011.09922#page=7) motivates the rank test. [De Rosa, Firester and Tsiamis](https://arxiv.org/pdf/2609.20459#page=3) study quantitative ellipticity and regularity with stronger hypotheses. Here the object is a probability on planes at a single point. This calculation needs projection decrease on simple inputs, with no uniform lower bound on the scalar gap. It gives no regularity statement about actual varifolds. This is a proposed hand proof, and priority has not been established.

## 6. Reproduction

[RankStability.lean](RankStability.lean) checks the angular identity and inequality, the linear trace cancellations, the scalar fourth-power saving and the final polynomial implication. Run **python3 -W error -B rank_stability.py** with NumPy. [The program](rank_stability.py) checks 925 synthetic configurations including intersections, large inclinations, zero-dimensional reference spaces and unequal dimensions. It constructs the actual two graph planes and tests the residual-angle identity on their singular values. It also clips the large singular directions in the log determinant test. The tests use ellipsoidal areas. They illustrate the inequalities and do not certify the universal bounds. The global comparisons, norm inequalities and probability argument are hand proofs.
