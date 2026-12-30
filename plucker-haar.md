# Rank drop for every fixed power above four

**Proposed extension.** Take any real $p>4$. For every sufficiently large integer $d$, there is a mixture of at most $2d$ planes of dimension $d+1$ in $\mathbb R^{2d}$ whose normalized first variation for the ordinary coordinate $\ell_p$ norm has rank at most $d$. This improves the power range of the [explicit Walsh examples](plucker-rank.md). The cost is that this proof gives large-dimensional existence with no small numerical witness. This is a new hand argument awaiting independent audit.

The obstacle in using random orthogonal matrices is that they lack the symmetries used for Walsh averaging. We vary the slope of a graph by a matrix of size $O(1/d)$, which lets us correct every component of the averaged response in the unwanted directions. Keeping the original, unnormalized derivative weights is crucial.

## 1. Small minor moments stable under perturbations

Write $C_j(A)=\Lambda^j A$ for the matrix of all $j$-minors in the coordinate bases, $N_j=\binom dj$, and $\|\cdot\|_{[q]}$ for the entrywise power norm, with $q=2p-2$. All matrix operator norms without brackets are Euclidean. There are orthogonal matrices $R=R_d$ such that uniformly on $\|A-R\|\le3/d$,
$$
 \sum_{j=1}^{d-1} \sqrt{N_j}\,\|C_j(A)\|_{[q]}^{p-1}=o(1). \tag{1}
$$
For derivatives against rank-one directions no factor of $j$ is needed. This matters at the far endpoint $j=d-1$.

To show (1), first take $R$ Haar orthogonal. For $\ell=\min(j,d-j)$ and a fixed $j$-minor $D$, the Gaussian computation in [the projection note](plucker.md) gives
$$
 \mathbb E |D|^q\le (1+\ell)^{C_p} N_j^{-q/2}.
$$
Indeed the product calculation there holds for all positive integer half-powers by taking the corresponding chi-square moments. Each extra factor beyond $\binom{d}{\ell}^{-1}$ costs at most $\binom{\ell+2r}{2r}$ at step $r$, polynomial in $\ell$ for fixed $p$. Interpolate adjacent even moments by Hölder and use the complementary minor identity for $R$. Hence by Jensen
$$
 \mathbb E\sqrt{N_j}\|C_j(R)\|_{[q]}^{p-1}
 \le (1+\ell)^{C_p} N_j^{2-p/2}.
$$

Here is a uniform perturbation bound. For $A=LR$ we have $\|L-I\|\le3/d$. The absolute row and column sums of $L$ are at most $1+3/\sqrt d$, by Euclidean Cauchy–Schwarz. The corresponding sums for $C_j(L)$ are at most $(1+3/\sqrt d)^j$, by expanding determinants into products and then allowing repeated indices. For $d\ge6$ the inverse is within $6/d$ of identity. By complementary minors of the inverse and $|\det L|\le e^3$, both bounds improve to at most
$$
 e^3(1+6/\sqrt d)^\ell.
$$
This bounds the induced $\ell_q$ norm by interpolation, so it also bounds the factor lost in the entrywise norm of $C_j(L)C_j(R)$ by applying it column by column. Multiplying the expectations by this deterministic factor raised to $p-1$ still gives a sum tending to zero. Indeed $N_j\ge2^\ell$, so for large $d$ the exponential decay dominates both the polynomial and $\exp(6(p-1)\ell/\sqrt d)$, and each fixed $\ell\ge1$ has a vanishing bound. Choose $R$ attaining at most the mean of this weighted sum. This proves (1), also for its transpose with transposed perturbations.

For $1\le j<d$ put
$$
 f_j(A)=\sum_{I,J:\ |I|=|J|=j}|\det A_{I,J}|^p,\qquad
 H_j=p^{-1}(\nabla f_j)^\top .
$$
Then uniformly on the same neighborhood
$$
 \sum_{j=1}^{d-1}(f_j(A)+\|H_j(A)\|)=o(1). \tag{2}
$$
For the values, pair the signed $(p-1)$st powers with $C_j(A)$ by Frobenius Cauchy–Schwarz. The first array has Frobenius norm $\|C_j(A)\|_{[q]}^{p-1}$ and the second has norm at most $e^3\sqrt{N_j}$ by the product of singular values. For derivatives pair the first array with $DC_j(A)[uv^\top]$ for arbitrary unit vectors $u,v$. Differentiation at identity in direction $ab^\top$ acts as exterior multiplication by $a$ after contraction with $b$. Its norm is at most $\|a\|\|b\|$, by using coordinates along each vector separately. Factor the perturbation through $A(I+hA^{-1}uv^\top)$, so the derivative has operator norm at most $2e^3$ and Frobenius norm at most $2e^3\sqrt{N_j}$. This proves (2). The missing $j$ factor is the benefit of testing only rank-one derivatives.

## 2. A cancellation between the missing rows

Let $E_r=e_r e_r^\top$, $D_r=I-E_r$, and use the frame
$$
 X_r(A)=\begin{pmatrix}I&0\\D_r A&e_r\end{pmatrix}.
$$
Put $Z_r=F(X_r(A))^p$, $L_r=p^{-1}(\nabla_A Z_r)^\top$, and denote its normalized first variation projection by $P_r$. Then $Z_r$ is one plus the sum of all the proper positive-size minor powers avoiding row $r$. In particular $L_r E_r=0$. Define
$$
 Z=\sum_r Z_r=d+o(d),\qquad
 L=\sum_r L_r=\sum_{j=1}^{d-1}(d-j)H_j=o(d),\qquad
 T=\sum_r E_r(Z_r I-A L_r).
$$
All matrix estimates are in operator norm. We claim $T=I+o(1)$, **without** a factor $d$ loss.

The diagonal part is immediate since $Z_r=1+o(1)$ uniformly and $A L_r$ has zero $r$th column. For $i\ne r$, the entry $(A L_r)_{ri}$ differentiates with row $i$ varied in direction row $r$. Every minor which contains row $r$ contributes zero to this derivative, by repetition or absence of row $i$. Thus on this entry one can restore all the omitted minors, giving
$$
 \sum_r E_r A L_r=\operatorname{offdiag}\left(A\sum_{j=1}^{d-1}H_j\right).
$$
Removing the diagonal costs at most a factor two in operator norm. Now use (2). A separate check gives the exact identity
$$
 T=\left(1+\sum_{j=1}^{d-1}f_j\right)I-A\sum_{j=1}^{d-1} H_j.
$$
Indeed the $r$th diagonal entry of $A\sum H_j$ is the sum of powers of those proper minors including row $r$, by row scaling. The subtraction restores $Z_r$.

## 3. Steering the image into one fixed graph

Set $V=[-R,I]$, $U=A-R$. In pivot coordinates consisting of the top block and bottom row $r$, the graph slopes in the remaining rows are $[D_rA,0]$. The first $d$ rows of the normalized left inverse of $X_r$ are
$$
 [I-Z_r^{-1}L_r A,\ Z_r^{-1}L_r].
$$
Indeed the nonpivot columns of those rows are the transposed derivative of log area in the free slopes. The pivot columns follow from the left inverse identity. The $r$th bottom output row of the projection needs care. Its coefficient in the last frame vector can vary if the last slope column varies. At the zero last column, any selected minor omitting the pivot $r$ is zero and has zero derivative contribution for $p>1$. Minors containing that pivot do not depend on these other last-column entries because the pivot row is $[0,\ldots,0,1]$. Thus the last row of the left inverse is exactly $[0,e_r^\top]$.

Consequently
$$
 \sum_r Z_r V P_r
 = [U(ZI-L A)-T A,\ U L+T]
 = [dU-R,\ I]+o(1) . \tag{3}
$$
For the first equality use $D_r A-R=U-E_r A$. For the second use the uniform bounds above and $\|U\|\le3/d$.

Take a second family interchanging the top and bottom halves and using $B=R^\top+U'$ with $\|U'\|\le3/d$. Since $[I,-R]=-R[-R^\top,I]$, its corresponding two blocks are $[-R,\ I-dR U']+o(1)$. Write $X=dU$, $Y=dR U'$. The two families combined give
$$
 [X-2R,\ 2I-Y]+[e_1(X,Y),e_2(X,Y)]
$$
where the errors are continuous and uniformly $o(1)$ on the product of the closed operator balls of radius three. For large $d$ the map
$$
 (X,Y)\ \longmapsto\ (2R-e_1(X,Y),\ 2I+e_2(X,Y))
$$
maps this compact convex set into itself. Brouwer gives a fixed point. At this point the sum, after multiplication on the left by $V$, vanishes. Normalize all $2d$ positive weights by their total. The resulting average has image in $\ker V$, of dimension $d<d+1$. This violates AC1.

**Open here.** Can one locate a sharp threshold for this family? The moment estimate loses its decay at $p=4$. A different proof might use the full distribution over minor sizes. This note does not prove a converse for any range of powers.

## 4. Checks

[HaarRank.lean](HaarRank.lean) checks the noncommutative single-row identity, combining the two swapped block pairs, cancellation at a fixed point and the radius estimate. [haar_identity.py](haar_identity.py) independently evaluates the full projected left side of (3) by replacing rows in maximal minors, and the right side by differentiating square submatrices of all proper sizes. It passes 27 integer examples in dimensions $d=2,3,4$ at even powers $4,6,12$ using only the Python standard library. These checks cover algebra alone. They do not check the limiting estimates, the differential-geometric definitions or the existence of the fixed point.
