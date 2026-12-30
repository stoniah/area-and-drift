# From arbitrary directed weights to a scalar Fourier problem

[Dimension gap](drift-nonattainment.md) · [Certificate details](drift-checks.md) · [Lean](Drift.lean)

All matrices are finite and real unless specified. Write $w(B)=\sup_{\|x\|=1}|x^*Bx|$ on the complexification. Let $\mathcal B$ contain matrices with off-diagonal entries nonpositive, $\operatorname{sym}B\ge0$, and $w(B)\le1$. A balanced directed graph Laplacian belongs after normalization, since the quadratic form of its symmetric part is half the edge-weighted sum of squared differences. The same holds for $I-P$ with $P$ doubly stochastic.

## 1. Exact reduction

For a probability measure $\mu$ on the circle write
$$
 z_k=1-\int e^{-ikt}\,d\mu(t).
$$
Call it feasible if $|z_k|\le1$ for every positive integer $k$. Negative orders follow by conjugation. The feasible set is compact in the weak topology by compactness of the circle and continuity of each moment. It is convex. Set
$$
 \mathcal Z=\{z_1:\mu\text{ feasible}\},\qquad \Gamma=\max_{z\in\mathcal Z}\operatorname{Im}z .
$$
Then $\mathcal Z$ is precisely the closure of the union of the numerical ranges for $\mathcal B$, also the closure of the union of the spectra of the circulant matrices $I-P$ with $\|I-P\|\le1$ for stochastic $P$.

**Forward inclusion.** Write $B=\operatorname{diag}(b)-W$ with $W\ge0$ entrywise, zero diagonal, $0\le b_i\le1$. For a unit vector $x_i=s_i e^{-i\theta_i}$, $s_i\ge0$, let $d=\sum b_i s_i^2$, $q_{ij}=W_{ij}s_is_j$ and $m=\sum q_{ij}$. Testing the real vector $s$ gives $m\le d\le1$. Put mass $q_{ij}$ at $\theta_j-\theta_i$, mass $1-d$ at zero and spread $d-m$ uniformly on the circle. This is a probability measure. At each nonzero integer $k$ its $z_k$ is the numerical value of $B$ at $s_i e^{-ik\theta_i}$. It is therefore feasible and $z_1=x^*Bx$. In particular $\|\operatorname{skew} B\|=\sup_{\|x\|=1}|\operatorname{Im}(x^*Bx)|\le\Gamma$ by the Hermitian spectral theorem.

**Reverse inclusion.** On an $n$-point grid of spacing $h=2\pi/n$, split the mass of each point linearly between its two surrounding grid nodes. For fixed $k$ the moment of the resulting probability vector equals the integral against $\mu$ of the periodic piecewise linear interpolant of $e^{-ikt}$. This interpolant is a convex combination of exponentials at integer frequencies $l\equiv k\pmod n$. Indeed the single hat $(1-|t|/h)_+$ periodized has Fourier coefficients $\frac1n(\sin(lh/2)/(lh/2))^2$ by integrating the triangle, with the value at zero given by continuity. Summing its grid translates times the node values leaves exactly the stated frequencies. The series converges absolutely and evaluating at zero shows that the surviving coefficients sum to one. Hence all disk constraints survive. The new $z_1$ differs by at most $h^2/8$ by scalar linear interpolation applied to every real projection of the exponential. Each projected second derivative is bounded by one. The resulting circulant mixture of shifts is normal and has $I-P$ eigenvalues equal to the grid $z_k$ by discrete Fourier diagonalization. This proves both inclusions.

For $\Gamma_n$ defined by the grid problem it follows that
$$
 \Gamma_n\le\Gamma\le\Gamma_n+\pi^2/(2n^2)<\Gamma_n+5/n^2.
$$
This is also an effective characterization to arbitrary accuracy, independent of the particular numerical experiment. One may solve finite rational approximations or even use finite real algebraic decision procedures, since roots of unity have algebraic coordinates.

**Alternative upper proof, formalized.** Round each $\theta_i/h$ down or up with a common uniform threshold applied to its fractional part. Each vertex label has the correct mean and the difference between any two rounded labels falls on the two grid points bracketing the original difference in grid units. Thus the sine cost on every edge has expected interpolation error at most $h^2/8$. The total error is at most that amount because $m\le1$. The rounded phases directly give the finite disk tests, including any surplus mass spread uniformly on the grid. This argument only needs finitely many threshold intervals. [Drift.lean](Drift.lean) implements it with the opposite phase convention and both signs of the imaginary bound.

## 2. Two distinct witnesses force a whole boundary arc

The [integer certificate](drift-checks.md) gives $\Gamma<0.633546$ and a matching lower bound within $3\times10^{-10}$. To locate the top point of the region we need an extra fact. At the maximum, the **first** disk must be tight. This does not follow from a numerical observation of nearly active constraints.

Temporarily drop only the first disk, retaining all $k\ge2$. The [128-node witness](drift-relax.txt) has sine moment exceeding $0.635$ even after the smoothing below. The checker verifies the discrete disks for residues 2 through 126. A purely discrete witness would still repeat the first violating frequency at higher orders. To remove those aliases, convolve the probability measure with the density
$$
 \frac{|\sum_{j=0}^{63} c_j e^{ijt}|^2}{\sum c_j^2},\qquad
 c_j=(j+1)(64-j)
$$
in normalized circle measure. It is nonnegative, integrates to one, and has Fourier coefficients in $[0,1]$ by the autocorrelation formula. Multiplying a moment by a number in $[0,1]$ mixes the corresponding $z_k$ with 1, preserving any valid disk. Orders above 63 now give $z_k=1$ exactly. The first coefficient is $38630592/38676352$, and [the verified smoothed sine moment](drift-relaxed.txt) exceeds $0.63567$.

If a maximizing feasible measure had $|z_1|<1$, mixing in a sufficiently small positive amount of this second measure would keep the first disk valid by continuity while improving the objective. All other disks are preserved by convexity. This is impossible. Hence $z_1=a+i\Gamma$ at a maximizer, with $a=\sqrt{1-\Gamma^2}$ since every real part is nonnegative.

To fill out the arc, fix $0<t<1$. The series
$$
 1-(1-s)^t=\sum_{j\ge1}p_j s^j,\qquad
 p_j=(-1)^{j+1}\binom tj>0,\quad\sum p_j=1
$$
follows by the binomial theorem in the open disk and monotone convergence at $s=1$. The sum therefore converges absolutely on the closed disk. Replace $\mu$ by $\sum_{j\ge1}p_j\mu^{*j}$ using circle convolution. Every $z_k$ becomes $z_k^t$ on the principal branch, with zero taken to zero, so feasibility survives. At frequency one this traces the entire unit arc from $a+i\Gamma$ toward 1. The endpoint 1 comes from uniform measure, and reflection gives the lower arc. This use of fractional powers is a standard subordination argument. We make no claim of novelty for it.

## 3. What sharpness means

For a feasible grid point the sine moment is no greater than the skew norm of its actual circulant generator. Conversely the forward inclusion bounds that norm by $\Gamma$ whenever $w(B)\le1$. For an arbitrary nonzero $B$ with nonpositive off-diagonals and positive semidefinite symmetric part, divide by $w(B)$ or by $\|B\|$. The ratios for the finite circulants approach the same supremum because the denominator for each is at most one before rescaling. This proves exact sharpness for either normalization.

The numerical range argument also passes to a bounded real operator $B$ on an $L^2$ space if $e^{-tB}$ is positive for $t\ge0$, $\operatorname{Re}\langle x,Bx\rangle\ge0$ and $w(B)\le1$. Compress onto normalized indicators of a finite collection of disjoint sets of finite positive measure. Off-diagonal entries are nonpositive by differentiating the positive semigroup at zero between disjoint indicators. The other two hypotheses pass to compressions. Approximate a complex unit vector by normalized simple functions and use boundedness. This proves inclusion in $\mathcal Z$ for all such numerical values. No assertion is made for unbounded generators.
