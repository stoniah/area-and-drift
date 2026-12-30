# How small can an exactly optimal directed network be?

The two normalizations give the same supremum, yet a network attaining it may need nearly twice as many vertices with operator norm as with numerical radius. For [the graph-constrained problem](drift-graph.md) the following sizes are exact. Here the allowed support maps to a single edge or to an odd cycle, respectively. All matrices have nonpositive off-diagonals and positive semidefinite symmetric part. We do not require balance.

| Allowed graph | Sharp skew ratio | Least size with operator norm | Least size with numerical radius |
|---|---:|---:|---:|
| Single edge | $1/2$ | 4 | 2 |
| Triangle | $1/\sqrt3$ | 6 | 5 |
| Odd cycle $C_q$, $q\ge5$ | $[2(1+\cos(\pi/q))]^{-1/2}$ | $2q$ | $q+1$ |

The lower bounds also apply to any template with the same vector chromatic number. Attainment in the table uses the specified templates. The small numerical-radius constructions need not be directed Laplacians. This is a hand proof with independent matrix tests. Priority remains unresolved.

## 1. Why the phase labels are forced

Normalize the denominator to one. Choose a complex unit vector $x_i=s_i e^{-i\theta_i}$ attaining the largest imaginary part. Use the proof of [Theorem B](drift-graph.md). For an odd cycle write
$$
 c=\cos(\pi/q),\quad M=(1+c)^{-1},\quad
 \alpha=(\pi-\pi/q)/2.
$$
In the bipartite case take $c=1$, $M=1/2$, $\alpha=\pi/2$. By equality in the second disk, the mass on off-diagonal edges is $m=M$ and their phase increments are $\alpha,\pi-\alpha$, equally weighted if distinct. Indeed the mass off zero in the circle law must be $M$, it is at most $m$, and $m\le M$. The diagonal average $d$ equals $M$ by $m\le d$ and $m\le(t-1)(1-d)$, with $t$ the vector chromatic number.

Put $B=D-A$ with $D$ diagonal and $A\ge0$ of zero diagonal. The real symmetric part $H$ satisfies $0\preceq H\preceq I$. Thus $Hs=0$ from $d=m$. Zero entries of $s$ have no incident edges to its support, by the signs. Work on one connected component of positive entries, normalizing $s$ there. For $v_i=s_i e^{-2i\theta_i}$ the real part of the second disk is one globally, so $Hv=v$ on every component. Taking real parts after cancelling the phases, every neighboring term has cosine $-c$. Consequently $D_{ii}(1+c)s_i=s_i$, or $D=MI$.

In the odd case let $S=(A+A^\top)/(2M)$. It satisfies $Ss=s$. On this component assign each vertex a label $j$ modulo $q$ by
$$
 \theta_i=\theta_*+j\alpha\pmod\pi .
$$
This is possible since edges increment by $\pm\alpha$ modulo $\pi$, and the order of $\alpha$ modulo $\pi$ is exactly $q$. Taking imaginary parts in $Hv=v$ shows that the $S_{ih}s_h$ weights going to either neighboring label are each $s_i/2$. Thus all labels occur and the squared mass $\sum_{i\text{ in label }j}s_i^2$ is the same at each label by symmetry. It equals $1/q$. Each consecutive label pair has total weight $1/(2q)$ in one order using $s_i S_{ih}s_h$.

With one vertex per label, every edge between successive labels has only one allowed orientation, since the increments have positive sine. Hence the two increments cannot have equal mass on an odd cycle. The same applies if a duplicated label has identical phases. To see the lower bound even for a disconnected matrix, a component requires at least $q$ vertices, so below $2q$ there is only one supported component.

## 2. Why the operator norm requires both signs

If $\|B\|_2\le1$, then $Bv=B^\top v=v$ by equality in the unit ball at the second disk. For odd $q$, taking real and imaginary parts separately gives $A$-weights summing to $Ms_i/2$ after multiplication by $s_h$ for **each** outgoing increment. Both increments thus occur from every vertex. They generate the whole group of $2q$ phases since the two grid steps $(q-1)/2,(q+1)/2$ are consecutive. In the bipartite case $Bv=v$ forces a positive outgoing step $\pi/2$ everywhere, giving four phases. The circulants of [the graph theorem](drift-graph.md) attain these lower bounds. For numerical radius in the bipartite case the matrix with both diagonal entries $1/2$, upper off-diagonal $-1$ and lower off-diagonal zero has numerical radius one by $|x_1 x_2|\le1/2$ for a unit vector. Its skew norm is $1/2$.

## 3. Constructions with fewer vertices

For odd $q$, replace each label by one or two vertices, assigning them signs $\sigma_i=\pm1$ and positive within-label probabilities $p_i$ summing to one. Set $s_i=\sqrt{p_i/q}$. Take $\theta_i=j\alpha$ for positive signs, adding $\pi$ for negative signs. Between consecutive labels put
$$
 S_{ih}=\sqrt{p_i p_h}/2
$$
symmetrically, zero elsewhere. Orient each edge in the direction where the phase increment has positive sine. Let $K$ be skew-symmetric, with $K_{ih}=S_{ih}$ in the chosen direction. Set
$$
 B=M(I-S-K).
$$
Then $Ss=s$, and $\operatorname{sym}B$ is positive semidefinite. The vector with the prescribed phases gives imaginary part $M\sin\alpha=\sqrt{M/2}$. It remains to prove $w(B)\le1$.

For an edge traversed in increasing label order let $\epsilon=+1$ if oriented forward and $-1$ otherwise. On consecutive labels it is the product of the signs at the two ends, with the extra factor $\eta=(-1)^{(q-1)/2}$ at wraparound. Thus around a cycle with one vertex chosen in each label the product of the $\epsilon$ is $\eta$. Every sequence with this product is realizable by choosing signs recursively. Flipping the sign at a split label reverses its two adjacent signs.

Write $x=\cos t$, $y=\sin t$, $u=1-x$ and $\lambda=c+u$. The numerical-radius test, for every real $t$, is
$$
 \lambda I + xS+i y K\succeq0. \tag{1}
$$
This follows by taking the Hermitian part of $e^{it}B$. In the increasing label direction, edge entries are $S_{ih} e^{i\epsilon t}$.

## 4. One split for $q\ge5$

Split just the last label with probabilities $3/4,1/4$. Choose the forward signs on the path through the other $q-1$ vertices to sum to $-1$, possible since there are $q-2$ edges. On the two edges through the heavier split vertex take both signs $+1$, on the lighter both $-1$. The cycle sums are $1,-3$ and both sign products are $\eta$.

Conjugate by diagonal unitary phases to remove all phases along the path. Eliminate the two split vertices by the Schur complement of $\lambda I_2$. The remaining path has diagonal $\lambda$, off-diagonals $1/2$, endpoint diagonal corrections $-1/(4\lambda)$ and an extra endpoint coupling $-z(t)/(4\lambda)$ up to complex conjugation, where
$$
 z(t)=\tfrac34e^{it}+\tfrac14e^{-3it}.
$$
Indeed each two-edge product contributes the corresponding within-label probability times the exponential of its total phase after including the path. At $t=0$ this Schur complement is positive semidefinite, since $S$ acts on label-constant vectors in the weighted basis as half the adjacency of $C_q$ and as zero on its complement. The least eigenvalue of $S$ is $-c$.

Increasing $\lambda$ from $c$ adds $uI$ and reduces the positive semidefinite endpoint matrix being subtracted when $z=1$. The cost of changing $z$ is at most $|1-z|/(4\lambda)$. With $w=e^{it}$,
$$
 4w^3(z-1)=(w-1)^2(3w^2+2w+1),\qquad |1-z|\le 3u.
$$
As $c>3/4$ this is absorbed by $uI$. This proves (1).

## 5. The exceptional triangle

With four supported vertices there is only one split. The weights on both sides of each split vertex are forced by the local half-mass conditions. Thus $S$ is exactly of the preceding form. Identical signs at the split cannot work. For opposite signs, the two cycle sums are either identical or differ by four. Since their product of edge signs is $-1$, each sum is $1$ or $-3$. Equal total mass of the two increments forces mean cycle sum zero, hence precisely the preceding mixture. The path now has two vertices. In the Schur complement multiplied by $4\lambda$, the common diagonal is $4\lambda^2-1$ and the real part of the off-diagonal is $2\lambda-\operatorname{Re}z=2\lambda-x^3$. For $0<u\le1/8$ the latter exceeds the former by $u-7u^2+u^3>0$. This violates positivity.

Five vertices suffice. Keep one singleton and split **both** other labels equally into opposite signs. In the basis of the singleton and the two normalized sums and differences within the split labels, $S$ is half the triangle adjacency on the singleton and sums, zero on differences. The matrix $K$ is a skew triangle with edge magnitudes $1/2$ on the singleton and differences, zero on sums, as follows directly by factoring the signs. Eliminate the two sums and two differences. The blocks have eigenvalues $\lambda\pm x/2$ and $\lambda\pm y/2$ respectively. They are positive for $x<1$ since $\lambda=3/2-x$ and $\lambda^2-y^2/4=(5x^2-12x+8)/4>0$. The remaining scalar is
$$
 \lambda-\frac{x^2}{2\lambda+x}-\frac{(1-x^2)\lambda}{2(\lambda^2-(1-x^2)/4)}
 =\frac{u(1+2u+47u^2+4u^3)}{2(3-x)(5x^2-12x+8)}\ge0 .
$$
Continuity includes $x=1$. This completes the proof.

[GraphRegion.lean](GraphRegion.lean) checks the flux bound after multiplication by $4w^3$, the triangle scalar and the strict four-vertex obstruction. The matrix reductions, spectral arguments and dimension lower bounds are by hand. [drift_graph.py](drift_graph.py) constructs the examples and samples the Hermitian family. Sampling cannot certify a uniform bound.
