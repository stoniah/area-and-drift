# One graph parameter determines the entire limiting numerical range

**Question.** Suppose vertices have types and transitions are only allowed between specified pairs of types. Does the shape of the allowed graph change the sharp asymmetry bound?

**Answer.** For arbitrary sizes of the type classes, all that matters is the vector chromatic number $t$ of the allowed graph. The entire closed numerical region is fixed by this one parameter. The sharp skew ratio increases strictly with $t$. It is exactly $1/2$ for every nonempty bipartite template and $1/\sqrt3$ for the three-color problem. Odd cycles give infinitely many intermediate cases with finite optimal examples. The sharp degree and edge budget orders hold with numerical radius as well as operator norm.

The matrix and Fourier proofs below are by hand. They use the [basic circle reduction](drift-proof.md) and [analytic atom bound](drift-nonattainment.md), independently of the numerical value of the universal constant and the uniqueness proof. The graph parameter is classical. Its connection to these extremal problems is a proposed result with unresolved priority.

## 1. What is fixed

Fix a finite simple undirected graph $G$ containing an edge. A real matrix $B$ is allowed if its off-diagonal entries are nonpositive, its symmetric part is positive semidefinite, and its indices can be assigned types in $V(G)$ so that $B_{ij}\ne0$ for $i\ne j$ requires adjacent types. Thus within each type the off-diagonal entries vanish. Class sizes are unrestricted and edges may be omitted or directed. Equivalently the undirected support graph maps homomorphically to $G$. This is a result about all blowups of $G$. A single matrix with one vertex per type need not realize the optimum.

Use the semidefinite program
$$
 t=\max\left\{ {\bf1}^\top X{\bf1}:\ X\succeq0,\ X\ge0\ {\rm entrywise},\
 \operatorname{tr}X=1,\ X_{ij}=0\ {\rm for\ distinct\ nonadjacent}\ i,j\right\}. \tag{1}
$$
This is [Schrijver's $\vartheta'(\overline G)$, equation (23)](https://ir.cwi.nl/pub/9904/9904D.pdf#page=3), the vector chromatic number. See also [Godsil et al., programs (P) and (D)](https://arxiv.org/pdf/1801.08243#page=3). Indeed its dual minimizes $s$ for a Gram matrix with diagonal $s-1$ and entries at most $-1$ on edges, unrestricted on nonedges. To see the dual, keep the off-diagonal edge variables nonnegative and introduce a positive semidefinite multiplier for $X\succeq0$. The coefficient of each free diagonal must vanish, and the coefficient of each nonnegative edge variable must be nonpositive. There is strict feasibility on the support subspace by adding a small positive multiple of adjacency to the identity and normalizing the trace. Equivalently one may rescale the Gram vectors to unit length and use edge inner products at most $-1/(s-1)$. A single edge gives $t\ge2$ and ordinary $d$-colorability gives $t\le d$ by a regular simplex.

Let $w$ denote complex numerical radius. For a circle probability $\rho$ write $\widehat\rho(j)=\int e^{-ijx}d\rho(x)$. Define $\mathcal R_t$ to consist of the numbers
$$
 d-m\widehat\rho(1),\qquad
 0\le m\le d\le1,\qquad m\le(t-1)(1-d),\qquad
 |d-m\widehat\rho(j)|\le1\quad(j\ge1). \tag{2}
$$

**Theorem A.** The closure of the union of complex numerical ranges of allowed matrices with $w(B)\le1$ equals $\mathcal R_t$. The same region results with $\|B\|_2\le1$, even restricting to normal matrices.

**Theorem B.** Put $M=1-1/t$. The best skew norm divided by either denominator is
$$
 \gamma(M)=\max\left\{\int\sin x\,d\nu(x):
 |1-\widehat\nu(j)|\le1\ (j\ge1),\qquad \nu(\{0\})\ge1-M\right\}. \tag{3}
$$
The probabilities here are on the entire circle. The same supremum holds within balanced directed Laplacians. As a function of $M\in[1/2,1]$ this is strictly increasing and concave, with $\gamma(1)=\Gamma$ and
$$
 \Gamma-\gamma(1-1/t)\asymp t^{-2} \qquad(t\to\infty).
$$
There is a sharp elementary upper envelope
$$
 \gamma(M)\le \sqrt{M/2}.
$$
Equality occurs exactly at $M=1/2$ and $M=1/(1+\cos(\pi/q))$ for odd integers $q\ge3$. At the latter values the maximizing law is unique.

## 2. Compressing a matrix to its types

For a complex unit vector $x_i=s_i e^{-i\theta_i}$, put
$$
 C=I-\operatorname{sym}B,\quad
 d=\sum_i B_{ii}s_i^2,\quad m=\sum_{i\ne j}(-B_{ij})s_i s_j .
$$
Here $0\preceq C\preceq I$ and $C$ is entrywise nonnegative. Testing $s$ gives $m\le d$. With $U_{ia}=s_i$ for type $a$ of $i$ and zero otherwise, $X=U^\top C U$ satisfies the support and positivity conditions of (1). Its trace is $1-d$ because a type has no internal edges. Its total sum is $1-d+m$. Thus $m\le(t-1)(1-d)$, including trace zero when $X=0$.

For $m>0$ put the normalized masses $(-B_{ij})s_i s_j/m$ at $\theta_j-\theta_i$. With this $\rho$ the numerical values obtained by multiplying every phase by $j$ are $d-m\widehat\rho(j)$. At $m=0$ take any probability. This proves inclusion in (2), a closed region by compactness.

## 3. Realization using a symmetric weighted adjacency

There is a nonnegative symmetric matrix $A$ supported on edges of $G$, with zero diagonal, top eigenvalue one and all eigenvalues at least $-1/(t-1)$. For a direct proof take a maximizing $X$ in (1). Delete zero diagonal indices, whose rows vanish, and put $D=\operatorname{diag}X$. Then $W=D^{-1/2}XD^{-1/2}-I$ is entrywise nonnegative with zero diagonal, and $W\succeq-I$. On the unit vector with entries $\sqrt{D_{ii}}$ its quadratic form is $t-1$. Conversely, for a nonnegative unit top eigenvector $v$ of $W$, the matrix $\operatorname{diag}(v)(I+W)\operatorname{diag}(v)$ is feasible in (1). Hence $\lambda_{\max}(W)=t-1$. Take $A=W/(t-1)$, adding zero rows back if needed. This is the optimized spectral ratio formulation behind (1).

Round $\rho$ by splitting each point linearly between adjacent nodes on a uniform grid of size $N$. The [hat-function identity](drift-proof.md) makes each new Fourier coefficient a convex combination of old ones, allowing negative frequencies and zero. The test at zero holds since $0\le d-m\le1$. All disk bounds persist and the first coefficient changes by at most $\pi^2/(2N^2)$. Let $Q$ be the circulant stochastic matrix of the rounded law. Form
$$
 B=dI-m A\otimes Q .
$$
It is normal and has the required support. Its eigenvalues are $d-m\lambda\widehat\rho_N(j)$. For $0\le\lambda\le1$ they lie between $d$ and an allowed value on a line segment in the unit disk. For negative $\lambda$ their absolute values are at most $d+m/(t-1)\le1$. All real parts are nonnegative by $d\ge m$, since a symmetric nonnegative matrix with top eigenvalue one has spectral norm one. The eigenvalue at $\lambda=1,j=1$ tends to the requested point. This proves Theorem A.

## 4. Why one atom suffices for the top edge

In (2) replace $d$ by $m$. Every real part stays nonnegative and decreases weakly, while imaginary parts are unchanged. The constraints imply $m\le M$. Therefore $\nu=(1-m)\delta_0+m\rho$ is feasible for (3). Conversely every probability in (3) can be written this way with $m=M$ by removing exactly $1-M$ at zero. This proves (3) for general allowed matrices. The maximum exists by weak compactness and upper semicontinuity of the mass of a closed set. For either normalization the supremum of the skew ratio equals the best positive imaginary part by homogeneity and conjugation.

Here is why balance costs nothing in the limit. Take a connected component of the positive support of $A$ attaining its top eigenvalue one, with positive eigenvector $v$. The symmetric edge weights $f_{ij}=v_iA_{ij}v_j$ have row sums $v_i^2$. Replace the positive weights by positive rational approximations preserving symmetry and zero entries, and scale to positive integers on their support. Write $n_i$ for the new row sums. Replace type $i$ by $n_i$ copies. Between copies of types $i,j$ put the constant symmetric entry $f'_{ij}/(n_i n_j)$. The resulting matrix $\widetilde A$ is symmetric stochastic. On class-constant vectors, in the orthonormal class basis, its entries are $f'_{ij}/\sqrt{n_i n_j}$, converging to $A_{ij}$ on the chosen component. On the orthogonal complement it vanishes. Hence all negative eigenvalues are at least $-1/(t-1)-o(1)$. Now $M(I-\widetilde A\otimes Q)$ is a balanced Laplacian with norm at most $1+o(1)$ and with the desired limiting score. It may be rescaled to a contraction. This proves the balanced assertion **for the skew supremum**.

Concavity of $\gamma$ follows by mixing probabilities. Every feasible probability with a positive atom has strictly positive deficit by [the atom estimate](drift-nonattainment.md), which gives the lower bound $(1-M)^2/4096$. Mixing an optimizer for any $M<1$ with an unrestricted optimizer gives strict increase at every larger $M$, and also proves that the atom constraint must bind. For the reverse order near one a positive tent function suffices. The linear grid interpolation at size $N$ has origin mass at least $1/N$ because its defining periodic tent has nonnegative Fourier coefficients of constant term $1/N$ and all cosine moments of the law are nonnegative. Take $N=\lfloor t\rfloor$. The cost is at most $\pi^2/(2N^2)$. This establishes the claimed order with no numerical input.

## 5. Exact optima for bipartite graphs, three colors and odd cycles

For a feasible $\nu$ put $m=1-\nu(\{0\})$. The real part of disk two gives
$$
 y^2=\left(\int\sin x\,d\nu\right)^2
 \le m\int\sin^2 x\,d\nu
 =\tfrac m2\operatorname{Re}(1-\widehat\nu(2))\le M/2 .
$$
If equality holds at positive score, then $m=M$, the second numerical value is one, and $\sin x=1/\sqrt{2M}$ almost surely away from zero. When $M=1/2$ take half mass at zero and half at $\pi/2$. This gives the directed four-cycle scaled by $1/2$.

Otherwise let $\alpha=\arcsin(1/\sqrt{2M})\in[\pi/4,\pi/2)$. The two possible angles are $\alpha,\pi-\alpha$. Vanishing of the second sine moment forces equal mass. At even orders the tests require $\cos(2j\alpha)\ge\cos(2\alpha)=1-1/M>-1$ for every $j$. Irrational $\alpha/\pi$ is impossible by density. If $\alpha/\pi$ has reduced denominator $q$, an even denominator reaches $-1$ and an odd one has minimum $-\cos(\pi/q)$. So $2\alpha=\pi-\pi/q$ for odd $q\ge3$. Conversely at these values every even order passes and every odd order has modulus at most $\sqrt2 M\le 2\sqrt2/3<1$, since the two opposite cosine contributions cancel. Thus the bound and its equality cases are exact.

The odd cycle $C_q$ has $t=1+1/\cos(\pi/q)$. Indeed averaging (1) under its automorphisms leaves the diagonal fixed at $1/q$ and one common nonnegative edge weight. The smallest adjacency eigenvalue is $-2\cos(\pi/q)$, giving the formula. For $q=3$ this is also the complete three-color template. A finite optimizer on $2q$ vertices uses the equal mixture of the two cyclic shifts by $(q-1)/2$ and $(q+1)/2$ and the factor $M$ in $B=M(I-Q)$. Reducing vertices modulo $q$ gives steps $\pm(q-1)/2$, yielding a cycle after relabeling, so only two vertices per type are needed. This proves finite attainment in these examples. For other values of $t$ the strict envelope alone does not determine attainment.

## 6. Consequences for sparse networks

For any support with $E$ nonzero directed off-diagonal entries, the number of ordered positions that may be nonzero in (1) off the diagonal is at most $2E$. Since $\|X\|_F\le\operatorname{tr}X=1$, Cauchy–Schwarz gives $t\le1+\sqrt{2E}$. If every out-degree is at most $D$, every induced subgraph has at most $D$ times its number of vertices in undirected edges. Removing vertices of degree at most $2D$ and then coloring in reverse order gives $t\le2D+1$. The argument holds also for in-degree alone. Thus the skew-ratio deficits are at least
$$
 \frac1{4096(1+\sqrt{2E})^2},\qquad \frac1{4096(2D+1)^2}
$$
under **either** normalization. Empty supports are immediate. The orders $1/(E+1)$ and $1/(D+1)^2$ are both optimal by the unrestricted circulant examples. This proof avoids local recovery entirely. [The stronger individual-vertex conclusions](drift-local.md) use the operator norm assumption.

[The smallest exact networks](drift-minimal.md) differ between the two normalizations. [GraphRegion.lean](GraphRegion.lean) checks compression against a vector coloring, the bound on mass, scalar mode estimates and the finite variance bound. [drift_graph.py](drift_graph.py) exercises the matrix constructions. Semidefinite duality, the limiting argument and measure-level conclusions remain hand proofs.
