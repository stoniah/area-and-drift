# Rank loss at small powers

**Proposed result.** For every $1<p<4/3$, the ordinary coordinate $\ell_p$ area violates the rank part AC1 of the atomic condition in sufficiently high dimension and codimension. This includes a concrete example with **five-planes in eight dimensions**, at $p=51/50$. Moreover three equally weighted planes suffice in larger dimensions. These results concern [De Rosa and Tione, Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26). Priority is unresolved.

The mechanism is particularly simple. Take an almost coordinate plane. Many tiny minors have little effect on its area, yet their derivatives can add up to a large effect. The power $p-1$ governing the derivative is very small. We can prove failure in the first construction by counting just the one-row minors.

## 1. Direct examples

We use [the coordinate definition](plucker.md) and [the Walsh averaging lemma, Section 1](plucker-rank.md). In dimension $2d$ with $d$ a power of two, let $W$ be the normalized symmetric Walsh matrix, $J$ the involution with both off-diagonal blocks $W$ and both diagonal blocks zero. For a $(d+1)$-plane with normalized first variation projection $P$ it suffices to show
$$
 b=\operatorname{tr}(JP)>d+1.
$$
Indeed, the signed permutation average is $((d+1)I+bJ)/(2d)$. Mixing this with its reflection to replace $b$ by $d+1$ gives rank exactly $d$.

Use the graph of $tW$ with one extra bottom coordinate axis $e_r$, where $0<t<1$. Set the redundant row $r$ of the graph matrix to zero. The area to power $p$ is the sum $Z$ of the powers of the absolute minors of $tW$ of all sizes $j$ avoiding row $r$, including the empty minor. Normalize these weights by $Z$ to define an expectation. Then
$$
 b=(d-1)t+(t^{-1}-t)\mathbb E j . \tag{1}
$$
For clarity, under the ambient variation $I+hJ$ the pivot block consisting of the top coordinates and the extra row has log determinant derivative $(d-1)t$. After restoring the pivots, each remaining graph row changes at relative rate $t^{-1}-t$, by $W^2=I$ and the zero special row. The last column has zero first derivative on those rows. This gives (1) by differentiating each nonzero minor. Zero minors have zero contribution because $p>1$.

Write $c=1/t$. The total weight of the one-row minors before normalization is
$$
 w=(d-1)d^{1-p/2}c^{-p}.
$$
Thus $\mathbb E j\ge1-1/Z\ge w/(1+w)$. Since $d\ge2$,
$$
 b\ge c\,\frac{w}{1+w}.
$$
With $c=2d$ and $1<p<4/3$ we have $w\to\infty$ by $2-3p/2>0$. Already $d\ge4$ and $w\ge2$ suffice. Here are smaller certificates, each with a separate choice of $c$.

| $d$ | $p$ | $c$ | strict lower bound $l$ for $w$ | plane dimension | average rank |
|---:|---:|---:|---:|---:|---:|
| 4 | 51/50 | 200 | 13/500 | 5 | 4 |
| 8 | 10/9 | 80 | 13/100 | 9 | 8 |
| 32 | 6/5 | 192 | 22/100 | 33 | 32 |

To verify the table at $p=m/n$, raise both sides of $l<w$ to $2n$ to clear the fractional powers and check $(d+1)(1+l)<cl$. The same rows work down to any smaller $p>1$ since $w$ increases.

## 2. Three equally weighted planes

We also get the smallest possible number of planes, at the cost of a larger ambient space. For each fixed $1<p<4/3$ and all sufficiently large powers of two $d$, there are three distinct $(3d+1)$-planes in $\mathbb R^{6d}$ with average rank $3d$. In particular $p=51/50$ and $d=8$ work.

Use the block formulas and the cyclic direct sum in [the three-plane construction, Sections 1 and 4](power-triple.md). There $b$ now denotes an ordinary slope and $c$ a special slope, both positive. The formulas of those sections apply to **all** positive slopes. To recall the reduction, take these planes in $\mathbb R^{2d}$.

1. The graph of $\operatorname{diag}(c,b,\ldots,b) W$.
2. The graph of $\operatorname{diag}(1/c,1/b,\ldots,1/b) W$.
3. The graph of $aW$ enlarged by the special bottom axis.

For a graph row of slope $s$ let $u$ be its probability of inclusion under the normalized minor weights on the associated frame. Put $g(s,u)=s(1-u)+u/s$. Let $C(c)$ and $B(c)$ denote these quantities for the special and an ordinary row of the first graph, and $D(a)$ the corresponding quantity for an ordinary row of the third plane. The sum of the three projections has rank $d$ if
$$
 C(c)=2,\qquad D(a)=2/B(c)-B(c). \tag{2}
$$
Three cyclic direct sums then equalize the plane dimensions while preserving a deficit of one.

Put $R=d^{1-p/2}$ and choose $b,x$ by
$$
 R b^{p-1}=9/10,\quad R x^{p-1}=9/4,\quad z=d R x^p=(9/4)d x .
$$
As $p<4/3$, the exponent $(1-p/2)/(p-1)$ exceeds one. Hence $z\to0$. Assume $z\le1/100$. For $d=8$ and $p=51/50$, this follows from $x=(9/4)^{50}/8^{24}$ by integer arithmetic.

Here is the estimate needed for any non-axis row of slope $0<s\le x$ when every other non-axis row has slope at most $x$. In the third plane, expand first along the extra axis. Its row is then excluded from the minor sums. In all cases we claim
$$
 (1-z) R s^{p-1}\le g(s,u)
 \le x+\frac{R s^{p-1}}{(1-z)^2}. \tag{3}
$$
For a fixed set of $j$ rows of $W$, the squared minors sum to one by Cauchy–Binet. Thus the sum of their absolute $p$th powers is at most $\binom dj^{1-p/2}$ by concavity. Multiplying by the row scales to power $p$ and counting the sets, the total at size $j$ is at most
$$
 x^{pj}\binom dj^{2-p/2}\le z^j .
$$
For sets required to contain the specified row, the same count is reduced by the factor $j/d$ and the scale bound by $(s/x)^p$. The unnormalized weight $N$ of minors including this row therefore satisfies
$$
 R s^p\le N\le\frac{(s/x)^p}{d}\sum_{j\ge1} j z^j
 =\frac{R s^p}{(1-z)^2}.
$$
The lower bound uses the singletons and flat entries of $W$. Since $1\le Z\le(1-z)^{-1}$ and $u=N/Z$, these bounds imply (3).

For $b\le c\le x$, (3) gives $4/5\le B(c)<1$. Also $C(b)<1$ and $C(x)>2$. Choose $c$ reaching 2 by continuity. Now $1<2/B(c)-B(c)\le 2/(4/5)-4/5<2$. The third graph has $D(x)>2$ by (3), and $D(1)=1$ directly. Continuity supplies $a\in[x,1]$ giving (2). We only used (3) at the small endpoint of this second interval.

## 3. Evidence and limits

[SmallPower.lean](SmallPower.lean) checks eight statements including the scalar trace implication, the finite table, the gain bounds given numerator and denominator estimates and the two successive applications of the intermediate value theorem. The graph representation, signed permutation average, estimates on the minor sums and limiting argument are hand proofs. [small_power.py](small_power.py) checks the finite inequalities with fractions and directly differentiates all maximal minors in the eight-dimensional example. The floating-point trace is about $5.24546$, with threshold five. The proof uses the weaker exact lower bound above.

The two ranges $1<p<4/3$ and [the separate result for $p>4$](plucker-haar.md) are exchanged by Hölder conjugation. No theorem transferring counterexamples by duality is assumed. The interval $4/3\le p\le4$ remains unresolved here except for the Euclidean case $p=2$.
