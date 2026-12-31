# A finite search for every fixed number of jumps

A jump can have any positive real length. There is no bound built into the problem on the denominator of a length ratio, or even a requirement that the ratio be rational. Nevertheless, **the largest feasible mass with at most $n$ jumps is attained, is algebraic, and is computable by a finite procedure for every $n$**. Every maximizing list of lengths consists of integer multiples of one step, with only finitely many primitive lists possible. The same finiteness holds above any fixed mass strictly better than the best achievable with $n-1$ jumps.

This concerns total mass, not the height of a numerical range or the maximum moment score. It explains why one can search integer sets in [the sparse problem](drift-sparse.md). The procedure here is independent of the lonely runner classifications. Its general bounds may be far too large to run.

## 1. Statement

Use $n$ distinct lengths $0<x_1<\cdots<x_n$, positive weights $w_i$, mass $M=\sum_i w_i$, and require
$$
 |M-\sum_i w_i e^{-itx_i}|\le1\qquad (t\in\mathbb R).
$$
Write $B_n$ for the supremum of feasible mass with **at most** $n$ lengths. The [packing bound](drift-endpoint.md) gives $B_n\le n/(n+1)$ and $B_1=1/2$.

For an integer $H\ge2$ let $r_H$ be the real rank of the integer relations $a\cdot x=0$ with $\|a\|_\infty\le H$. Let $c_H=\cos(\pi/(H+1))$. Then
$$
 \boxed{r_H<j\ \Longrightarrow\
 M^2\left(\frac{c_H}{B_j^2}+(1-c_H)^2\right)\le 1}\qquad(1\le j<n). \tag{1}
$$
This controls how many *short* independent relations are necessary, not just how many exact ones. The ingredients are a positive Fourier kernel, a collision of lengths, and the second disk that comes for free from positivity of the weights.

## 2. Passing to phases that preserve short relations

Let $U$ be the real orthogonal complement of the relations counted in $r_H$. Define
$$
 p_l=\sin((l+1)\pi/(H+1))\quad (0\le l<H),\qquad p_l=0\text{ otherwise},
$$
and let $K(\theta)=|\sum_l p_l e^{il\theta}|^2$. Its coefficients $b_m=\sum_l p_l p_{l+m}$ are even, nonnegative and supported on $|m|\le H-1$. The sine recurrence, with a nonnegative extra term just outside either endpoint, gives
$$
 b_{m-1}+b_{m+1}\ge 2c_H b_m .
$$
Indeed $p_{l-1}+p_{l+1}\ge2c_H p_l$ on all integers, and we multiply by the nonnegative shifted sequence and sum.

For any $v\in U$ multiply the disk test by the nonnegative density $\prod_i K(tx_i-v_i)$, average on long intervals and normalize by its mean. Write $b(a)=\prod_i b_{a_i}$ and $\mathcal R=\{a\in\mathbb Z^n:a\cdot x=0\}$. The denominator is $\sum_{a\in\mathcal R}b(a)>0$. The normalized mean of $e^{-itx_i}$ is exactly
$$
 e^{-iv_i} d_i,\qquad
 d_i=\frac{\sum_{a\in\mathcal R} b(a+e_i)}{\sum_{a\in\mathcal R} b(a)}.
$$
Only zero temporal frequencies survive. Every relation needed after shifting an index has size at most $H$, so its phase against $v$ vanishes. All sums are finite on the indicated supports. By symmetry of the relations we can average the two shifts $\pm e_i$ in the numerator. The recurrence gives $d_i\ge c_H$, and $d_i\le1$ because this is the mean of a unit phase in modulus. Crucially these numbers are independent of $v$. We have proved
$$
 \left|M-\sum_i d_i w_i e^{-iv_i}\right|\le 1 \qquad(v\in U). \tag{2}
$$

## 3. Merging lengths and using both disks

If $r_H<j$, the subspace $U$ has dimension at least $n-j+1$. There is $y\in U$ with $y_1=x_1$, $y_1\le\cdots\le y_n$ and at most $j$ distinct entries. Start at $x$. Preserve the first coordinate and all adjacent ties already obtained. If there are fewer than $n-j$ ties the remaining direction space has positive dimension. Choose a nonzero direction in it and its sign so some positive adjacent gap decreases. This is possible because the direction is nonconstant. Move to the first new tie and repeat. Positivity is preserved by the fixed first coordinate.

Set $M'=\sum_i d_i w_i=dM$ with $c_H\le d\le1$, and $Z(t)=\sum_i d_i w_i(1-e^{-ity_i})$. Substituting $v=ty$ in (2) gives $|M-M'+Z|\le 1$. Also $|Z-M'|\le M'$ by positivity. Thus $2M'\operatorname{Re}Z\ge |Z|^2$ and
$$
 1\ge (M-M')^2+\frac{M}{M'} |Z|^2.
$$
The supremum of $|Z|$ is positive by long averaging, and at least $M'/B_j$ by rescaling the weights after merging equal lengths. Hence
$$
 M^2\left((1-d)^2+d/B_j^2\right)\le1 .
$$
The bracket is increasing for $d\ge 1/2$ since $B_j\le1$. This proves (1).

## 4. Finiteness and an algorithm

Suppose $m>B_{n-1}$ and $M\ge m$. Choose nondecreasing integers $H_1,\ldots,H_{n-1}$, all at least two, such that
$$
 m^2\left(\frac{c_{H_j}}{B_j^2}+(1-c_{H_j})^2\right)>1\qquad(1\le j<n).
$$
This is possible since $c_H\to1$. By (1) choose independent integer relation rows in order with the $j$th row bounded by $H_j$ in absolute value. The vector of signed maximal minors spans their common nullspace. Dividing by the gcd and choosing sign yields the primitive positive integer list proportional to $x$. By Hadamard's inequality each label is at most
$$
 (n-1)^{(n-1)/2}\prod_{j=1}^{n-1} H_j. \tag{3}
$$
This proves the claimed finite search above a threshold without first assuming attainment.

To construct the thresholds induct on $n$. The one-jump optimum is attained on label one. Given an attaining integer list for $B_{n-1}$, let $z(t)$ be its defect. There are finitely many contacts $|z|=1$ in a period, since $|z|^2-1$ is a trigonometric polynomial nonzero at zero. Choose a new positive integer label $k$ larger than all the old ones with $|1-e^{-ikt}|<1/2$ at every contact. Simultaneous approximation gives arbitrarily large such integers by the pigeonhole principle, including multiples of an exact common period in the rational case. On a neighborhood of the contacts the bound is less than $3/4$. On the compact remainder there is uniform slack. Adding a sufficiently small mass $\eta>0$ at $k$ therefore gives norm at most $1+3\eta/4$. Dividing the weights by that quantity gives
$$
 \frac{B_{n-1}+\eta}{1+3\eta/4}>B_{n-1}.
$$
Thus $B_n>B_{n-1}$.

For any given finite list of integer labels the feasible nonnegative weights form a compact semialgebraic set defined over the rationals. Replace the phase by $u+iv$ with $u^2+v^2=1$, use integer powers and quantify over the circle. Mass is bounded by one by averaging. Real quantifier elimination decides the maximum and produces an algebraic value and some algebraic attaining weights. Enumerate increasing primitive lists in order of largest label until finding a value $m>B_{n-1}$. Strict improvement just proved ensures termination. Compute (3) and exhaust that finite search. It includes all lists with mass at least $m$, even among originally real lengths. This proves attainment, algebraicity and computability by induction. It also gives a finite union of semialgebraic sets describing **all** optimal weights up to the common length scale. It does not assert uniqueness of weights on a given list.

## 5. What can be checked at seven jumps?

Let $L_j=\cos^{j+1}(\pi/(2(j+1)))$. Using the [six-jump result](drift-sparse.md) with its stated external dependencies, $B_j=L_j$ for $j\le6$. For a hypothetical seven-jump law of mass at least $L_7$, (1) requires relation ranks at least $1,2,3,4,5,6$ at respective heights
$$
 2,\ 2,\ 3,\ 4,\ 6,\ 10 .
$$
Then (3) gives a largest primitive label at most **622080**. This is a finite reduction, still an enormous search. We have not proved $B_7=L_7$. The general algorithm in section 4 does not use this hypothesis or any external runner classification.

## 6. Comparison with prior work

The strategy of forcing collisions while preserving short relations has a clear precedent in [Tao, *Some remarks on the lonely runner conjecture*, Theorem 1.3 and section 4](https://arxiv.org/pdf/1701.02048#page=7). The [later zonotope approach](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/linearly-exponential-checking-is-enough-for-the-lonely-runner-conjecture-and-some-of-its-variants/A51A991DE89B8C9C2E2FF13FBD4501DA) sharply improves the checking bounds for that different problem. The sine weights belong to the classical [Fejér first-coefficient problem](https://www.dcce.ibilce.unesp.br/~dimitrov/papers/main.pdf#page=7) for nonnegative trigonometric polynomials. Here the exact attenuations in (2), the two disk inequalities, and the strict improvement argument together handle a weighted complex-valued extremal problem and its attainment. Priority for these conclusions is unsettled.

[ShortRelations.lean](ShortRelations.lean) verifies the sine step, finite correlation and attenuation comparisons, both disk inequalities combined, monotonicity and strict mass improvement given the norm estimate. The phase averaging, dimension argument, existence and algorithm are hand proofs. Run **python3 -S -W error -B relation_bounds.py**. The [script](relation_bounds.py) uses rational alternating series, Machin's identity and integer square roots to check the height thresholds and label limits assuming the lower-dimensional benchmark values. It does not enumerate the resulting candidate lists.
