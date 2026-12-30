# Four forced Fourier modes and the right boundary of the network region

**What this resolves.** Suppose a network permits transitions according to a fixed graph, allowing any number of copies of each vertex type. The graph enters through its vector chromatic number $t$. For $t\ge5$ we can describe the **entire right boundary** of its closed numerical region, even though its exact height for finite $t$ is unknown here. At every attainable height, the furthest point to the right lies on the unit circle. A network nearly maximizing the asymmetry has four nearly determined complex moments. For an operator contraction they give four approximate eigenvector equations.

The proof is computer-assisted. Its key step is relaxing one Fourier constraint at a time, while controlling every higher frequency. The same small set of witnesses handles a continuum of graph parameters. The argument does not identify the full optimal law or decide finite attainment at five colors.

## 1. Statements

Use the [graph theorem](drift-graph.md) with $M=1-1/t$. We also include $M=1$ for the unrestricted problem. Work with nonnegative measures $\tau$ on the circle of mass at most $M$ and write
$$
 z_j(\tau)=\int (1-e^{-ijx})\,d\tau(x),\qquad y(\tau)=\operatorname{Im}z_1(\tau).
$$
Add mass at zero as needed. Feasibility requires $|z_j|\le1$ at every positive integer. Put $\gamma(M)=\max y(\tau)$. The following hold for $4/5\le M\le1$.

**Four contacts.** There are four unit complex numbers $w_j=w_j(M)$, $j=1,2,4,6$, such that for every feasible $\tau$,
$$
 \frac12\sum_{j\in\{1,2,4,6\}} c_j |z_j(\tau)-w_j|^2
 \le\gamma(M)-y(\tau),\qquad
 (c_1,c_2,c_4,c_6)=(.001,.28,.03,.005). \tag{1}
$$
In particular every maximizer has those four moments, and $w_1=\sqrt{1-\gamma(M)^2}+i\gamma(M)$.

**Strict concavity.** Put $M=\theta A+(1-\theta)B$ with $A,B\in[4/5,1]$ and $0\le\theta\le1$. Then
$$
 \gamma(M)-\theta\gamma(A)-(1-\theta)\gamma(B)
 \ \ge\ \frac{\theta(1-\theta)}{2000}(\gamma(A)-\gamma(B))^2. \tag{2}
$$
Thus the inverse mass as a function of height is curved even on very small intervals. Strictness uses the [strict increase](drift-graph.md) already proved. The estimate concerns separation in height.

**Right boundary.** In the closure over all allowed matrices, at each imaginary coordinate $|y|\le\gamma(M)$ the largest possible real coordinate is exactly $\sqrt{1-y^2}$. This holds for either the complex numerical radius or spectral norm bounded by one. The boundary points are also limits of eigenvalues of normal balanced directed Laplacians. At finite $t$ this last assertion uses arbitrary blowups and the approximation of the optimized adjacency by a symmetric stochastic one. There is no claim of finite equality.

## 2. Upper lines and the test for a forced contact

Use the summable dual from [the finite gap proof](drift-finite-gap.md) or [the unrestricted proof](drift-nonattainment.md) at $M=1$. At an optimizer let $w_j$ denote its moments at all orders. We have $h\ge0$, $\lambda_j\ge0$,
$$
 \sin x\le h+\sum_j \lambda_j\operatorname{Re}(\overline{w_j}(1-e^{-ijx})),
 \qquad hM+\sum_j\lambda_j=\gamma(M),\qquad
 \lambda_j>0\ \Longrightarrow\ |w_j|=1.
$$
Fix an order $r$. Suppose a nonnegative test measure of mass at most $M$ obeys all disks except possibly $r$ and satisfies $|z_r|\le1+d$ with $d>0$. Its score is at most $\gamma(M)+\lambda_r d$. Therefore, to prove $\lambda_r>c_r$, it suffices to beat an **upper** bound for $\gamma(M)$ by more than $c_r d$ with this relaxed test.

An upper line $U(M)=a+h_0M$ is supplied by any finite complex vector $v_k$. Take $a\ge\sum |v_k|$ and
$$
 h_0\ge\max\left(0,\sup_x\left[\sin x-\sum_k\operatorname{Re}(\overline{v_k}(1-e^{-ikx}))\right]\right).
$$
Integration proves the bound. On any interval where the same line is used, it suffices to beat it at both endpoints. Mix the two relaxed tests with the interpolation weights for $M$. The other disks remain satisfied by convexity, the exceptional excess is bounded by the same mixture of the two values of $d$, and the scores mix linearly.

The certificate uses knots $0.800,0.820,0.850,0.925,1.000$ and one upper line per consecutive pair. The headings 802, 820, 875 and 950 in the integer file label those four lines. They are the parameters in thousandths used to search for each line. All 32 strict endpoint comparisons pass. The smallest certified margin exceeds $6\cdot10^{-6}$.

## 3. Controlling infinitely many disk tests

For each endpoint and each $r$ take a finite positive measure on the uniform grid of size $n=200$ for $r=1$ and $120$ otherwise. Its $z_j$ are periodic, so after common downward rescaling a finite check ensures the unit disk except for **all** residues $\pm r\bmod n$. Let its resulting mass be $m$, score $s>0$ and certified bound for $|z_r|$ be $b>1$.

Convolve this finite measure with a probability triangle of half-width $2\pi c/n$, obtained by adding two independent uniforms on $[-\pi c/n,\pi c/n]$. Fill the remaining mass with an atom at zero only after this step. The new moments are
$$
 z'_j=(1-q_j)m+q_j z_j,\qquad
 q_j=\left(\frac{\sin(\pi c j/n)}{\pi c j/n}\right)^2 .
$$
Thus all ordinary disks survive. Every exceptional order other than $r$ is at least $n-r$. For these we use the following upper bounds $q$ on $q_j$.

| Conditions | $c$ | $q$ |
|---|---:|---:|
| $r=1$, first two knots | $1/4$ | $5/6$ |
| $r=1$, third knot | $1/2$ | $42/100$ |
| All other tests | $1$ | $1/16$ |

For the first row the argument is at least $0.78$. The sinc decreases on $(0,\pi)$ and $(1-0.78^2/6+0.78^4/120)^2<5/6$ by the alternating series estimate. Past $\pi$ use the reciprocal argument. For the second row the argument exceeds $1.55$ and $1/1.55^2<.42$. In the third row the argument is at least $0.95\pi$. Up to 4, use $|\sin x|\le |x-\pi|$ and $|x-\pi|/x\le1/4$. From 4 onward use $1/x$. The checker verifies $(1-q)m+qb\le1$ using the actual or an upper mass. Only order $r$ can now fail, with excess at most $d=b-1$. Finally the new score is at least $s(1-10c^2/(3n^2))$ by the elementary sine lower bound and $\pi^2<10$.

## 4. Arithmetic and reproducibility

Run the following in the repository directory. The first command is the entire arithmetic verification.

~~~sh
python3 -W error -B -S disk_active.py
python3 -W error -B disk_generate.py new-witness.txt
~~~

[Checker](disk_active.py) · [Integer inputs](disk-witness.txt) · [Optional generator](disk_generate.py) · [Partial Lean checks](DiskContacts.lean)

Rows of the input with first field zero give the line label, frequency and two signed integers for the real and imaginary parts of $v_k$. Other rows give relaxed frequency, mass knot in thousandths, grid index and unscaled weight. Divide weights and multiplier entries by $S=10^{12}$. Unlisted terms are zero. The checker uses only integer and rational operations, including the [Machin and Taylor bounds](drift_bluestein.py) for the unit roots, with absolute complex error at most $4/Q$, $Q=10^{20}$. See [the error argument](drift-audit2.md). Integer square roots rounded up bound all moduli. For the finite primal, the error in each moment numerator with denominator $SQ$ is bounded by $4S$ because the total input weight is at most one. Divide all weights by the larger of one and the upper bound on the largest modulus at nonexceptional residues.

For an upper line sample its defining function on $N=16384$ equidistant points. The rounding error in the numerator is at most $4(S+\sum(|a_k|+|b_k|))$ for signed integer coefficient pairs $(a_k,b_k)$. A bound $D=1+\sum k^2(|a_k|+|b_k|)/S$ on the absolute second derivative adds at most $5D/N^2$ to the maximum, by linear interpolation on each cell. The output shows each strictly positive excess over the required margin, multiplied by $10^9$ and rounded down.

[A separate NumPy diagnostic](disk_audit.py) uses a second Fourier sign convention, samples the upper lines at 131072 points and tests the filtered primal moments through order 20000. It is not part of the proof. The optional generator uses NumPy 2.2.5 and SciPy 1.15.3 and requires a fresh output name. It alternately adds positions violating the current dual and supporting half-planes for violated disks. Generated proposals may vary by platform. The integer verifier uses no solver optimality claim. Lean checks the interpolation implication, disk stability, the variance calculation and three inequalities for the arc. The arithmetic checker, dual existence and harmonic arguments are outside Lean.

## 5. Consequences of the contacts

For any feasible test at mass $A$, integration of the dual at $M$ bounds
$$
 \sum_j\lambda_j(1-\operatorname{Re}(\overline{w_j}z_j))
 \le\gamma(M)+h(A-M)-y(\tau).
$$
The individual losses are nonnegative and at least $|w_j-z_j|^2/2$ for the active orders. The four lower bounds on the multipliers give (1). For (2) apply the first-order term alone to optimizers at $A$ and $B$. Mix the inequalities so the linear term in $h$ cancels. The average squared difference between their scores and $\gamma(M)$ dominates the variance of the two scores, proving (2).

The stability has a matrix interpretation. Take the [phase compression](drift-graph.md) for a unit vector $x$ with entries $s_i e^{-i\theta_i}$ achieving imaginary part $\gamma(M)-\delta$. Write $x^{(j)}_i=s_i e^{-ij\theta_i}$ and $\xi_j=\langle x^{(j)},B x^{(j)}\rangle$. In the notation there the residual moment is $z_j=\xi_j-(d-m)$ with $0\le m\le d$ and $m\le M$. Since $w_j$ has nonnegative real part, replacing $z_j$ by $\xi_j$ can only decrease each dual loss. With $\|B\|\le1$ this gives
$$
 \sum_{j=1,2,4,6} c_j\|B x^{(j)}-w_j x^{(j)}\|^2\le2\delta.
$$
Indeed expand each square and use the contraction estimate. Under numerical-radius normalization the corresponding bound for the four scalar values $\xi_j$ still holds. The four vectors need not be linearly independent.

## 6. Filling the right boundary

At mass $4/5$ the relaxed test from Section 3 for $r=1$ gives $P=X+iY$ with $X>.798$, $Y>.615$ and $Y>\gamma(4/5)$. The real part follows from the minimum of the unfiltered real part and the mass. There is another relaxed point $6/5$ on the real axis. Use the measure with density $(4/5)(1-\cos x)$ against normalized length. Higher moments $z_j$ are $4/5$.

The whole segment from $6/5$ to $P$ lies strictly outside the unit disk, since every point on it satisfies
$$
 x+(134/205)y\ge6/5,\qquad 1+(134/205)^2<(6/5)^2.
$$
At every height $0\le y\le\gamma(4/5)$ this supplies a relaxed point strictly to the right of the disk. At the same height there is a feasible point obtained by mixing the optimizer and its reflection. Interpolate horizontally up to the unit circle. All higher disks hold by convexity and the first holds at the new point by construction.

For $\gamma(4/5)\le y\le\gamma(M)$ use continuity and monotonicity to find an intermediate mass with optimum $y$. Its first moment is on the unit circle by (1), and it remains feasible at the larger mass. Reflection covers negative heights. The [tensor construction and balanced approximation](drift-graph.md) apply to all these laws, padding the residual to $M$ at zero and using $d=m=M$ in the construction. At the unrestricted endpoint use the circulant realization directly. Conversely the first disk is necessary, so no numerical value can lie further right.

For balanced Laplacians the nonzero boundary limits can also be taken on the subspace perpendicular to constants, since their nonzero eigenvalues have eigenvectors in that subspace. [Cameron, Robertson and Wiedemann, Section 2](https://thomasrcameron.com/pubs/RNR.pdf#page=3) study that restricted numerical range for individual digraphs. [Chruściński et al.](https://arxiv.org/abs/2504.07903) study generator spectra under a rate normalization. Here the denominator is the operator norm or complex numerical radius and we take a closure over type-constrained blowups. Priority of the contact and arc statements is unverified.
