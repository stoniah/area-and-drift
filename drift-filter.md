# How accurately can a finite probability polynomial preserve a norm bound?

A construction in [the finite-mixing proof](drift-mixing.md) needs a polynomial $p(z)=\sum_{j=1}^N w_jz^j$ with nonnegative weights of sum one. It should keep $I-p(z)Q$ close to contractive on the unit disk, simultaneously for every doubly stochastic $Q$ with $\|I-Q\|_2\le1$. The optimal order of the worst norm excess in this **scalar polynomial problem** is
$$
 \inf_p\ \sup_{Q,\,|z|\le1}\big(\|I-p(z)Q\|_2-1\big)
 \asymp \frac1{\log^2(2N)}.
$$
This improves the harmonic-polynomial upper estimate by one logarithm. The lower bound even holds using only three-state targets. It is not a lower bound for all possible Markov liftings.

## Upper bound

Let $H_j=\sum_{\ell=1}^j1/\ell$, $H_0=0$, $h=1/H_N$, $u_j=hH_j$, and
$$
 F(u)=3u^2-2u^3,\qquad w_j=F(u_j)-F(u_{j-1}).
$$
These are the probabilities of the median of three independent draws from the harmonic weights. They are positive rational numbers. The flattening of the cumulative weights at both ends is important.

For $0<|t|\le\pi$ choose $J=\min(N,\lfloor1/|t|\rfloor)$, $u=u_J$, $f=u(1-u)$ and $a=F(u)$. We claim
$$
 |p(e^{it})-a|\le64h(f+h). \tag{1}
$$
Indeed $w_j=h A_j/j$ where $A_j$ is the average of $F'$ on $[u_{j-1},u_j]$. Since $F'$ is 6-Lipschitz and $F'(u)=6f$, the first $J$ terms have error at most
$$
 |t|h\sum_{j=1}^J A_j\le6 |t| h\left(J f+h\sum_{j=1}^J\sum_{\ell=j}^J1/\ell\right)
 \le6h(f+h).
$$
In the tail, if present, $A_{J+1}\le6(f+h)$ and $|A_{j+1}-A_j|\le6h/j$ by matching the fractional positions in the two intervals. For $r=J+1$,
$$
 w_N+\sum_{j=r}^{N-1}|w_{j+1}-w_j|
 \le w_r+2h\sum_{j=r}^{N-1}\frac{|A_{j+1}-A_j|}{j+1}
 \le 6h(f+3h)/r .
$$
Here upward increments are bounded by $h|A_{j+1}-A_j|/(j+1)$ and the inverse products telescope. Geometric sums of consecutive exponentials have magnitude at most $\pi/|t|$. Summation by parts gives a tail bound $6\pi h(f+3h)$ because $r|t|>1$. Combining verifies (1).

For $d=p(e^{it})-a$ we have
$$
 \|I-p(e^{it})Q\|_2\le |1-p(e^{it})|+|p(e^{it})|
$$
by writing the matrix as a combination of $I$ and $I-Q$. When $f\le h$, the right side is at most $1+2|d|\le1+256h^2$. Otherwise, taking the tangent line to the square root at $a^2$ and $(1-a)^2$ gives the bound
$$
 1+\frac{|d|^2}{2a(1-a)} .
$$
The linear terms cancel, $a(1-a)=f^2(3-2u)(1+2u)\ge3f^2$ and $|d|\le128hf$. This proves the claimed order, including $t=0$ by continuity and the open disk by the maximum principle on scalar pairings.

## Lower bound

Suppose the excess is at most $\varepsilon$ for all such targets. Fix $z$ in the disk and write $p(z)=x+ib$. Since $|p(z)|\le1$, we can use
$$
 q=1-\sqrt{1-b^2/16}+i b/4.
$$
Then $|1-q|=1$, $|q|<1/2$ and $\operatorname{Re}(p(z)q)\le-3b^2/16$. The three-state circulant with eigenvalues $1,q,\overline q$ is doubly stochastic since the inverse Fourier entries are real and at least $(1-2|q|)/3$. It has $\|I-Q\|_2=1$. Hence $1+3b^2/16\le |1-p(z)q|\le1+\varepsilon$. Thus $M=\sup_{|z|\le1}|\operatorname{Im}p(z)|\le4\sqrt{\varepsilon/3}$.

For $0\le x<1$ the first sine coefficient of the imaginary part on the circle centered at $x$ of radius $R=(1-x)/2$ is $R p'(x)$ since $p$ has real coefficients. Therefore $|p'(x)|\le 4M/(1-x)$. Integrate from 0 to $x_*=1-1/(2N)$. Positivity of the coefficients and Bernoulli's inequality give
$$
 \tfrac12\le x_*^N\le p(x_*)\le4M\log(2N).
$$
This proves the lower bound. The elementary logarithmic loss for conjugate trigonometric polynomials is classical. The three-state reduction connects that phenomenon to this specific contraction test.

## What this buys for networks

In the lift of [Section 4](drift-mixing.md), the same proof applies with these weights. Take the clock size $b^2$ with $b=(N+1)^2$, so the error on the lifted subspace is $O(1/N)$. For any sufficiently large prescribed integer $r$ one may take $N=\lfloor(r+1)^{1/4}\rfloor-1$, giving $P^r=J$. Start with an $N$-point circulant whose deficit is $O(N^{-2})$. The compression error and norm loss then yield a skew-to-norm deficit of order **at most** $1/\log^2 r$. A positive mixture of weight $1/N$ with $J$ is permitted. The lower bound for all exactly mixing networks from [the nilpotent flag](drift-mixing.md) is only order $1/r^2$. Closing that gap remains open here.

The integral and matrix estimates are hand proofs. Priority of the polynomial upper bound is unresolved. The small rational examples below test algebra, without estimating the optimal constants.

Run **python3 -S drift_filter.py**. The [exact rational test](drift_filter.py) verifies the median probabilities by enumeration through degree ten, checks the variation and endpoint inequalities at 23 degrees, and verifies three lifted matrices by exact powers. [MedianFilter.lean](MedianFilter.lean) checks six scalar identities and inequalities, including the ellipse bound and the obstruction from a target on the circular boundary. The Fourier and integral arguments are outside Lean.
