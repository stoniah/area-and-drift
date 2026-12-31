# How close to a perpendicular projection guarantees a barrier?

For a family of projections onto $k$-planes in $\mathbb R^{2k}$ there is an exact operator-norm radius guaranteeing the [projected concave barriers](barrier.md) used for the anisotropic Michael–Simon inequality. The radius is of order $1/k$. For Frobenius distance the sharp order is $1/\sqrt k$. **Those orders still apply to areas with strong geometric regularity.** The [realization argument](barrier-elliptic.md) constructs nearly Euclidean examples with the uniform scalar atomic condition and smooth, strongly convex, totally convex exterior norms.

The issue is whether this particular method of proof works. For these regular examples the inequality itself is available from the ambient rank criterion of [De Philippis, Gennaioli, Pigati and Rindler, Theorem 1.6](https://arxiv.org/pdf/2609.34573#page=4). The positive neighborhood in [Firester and Tsiamis, Theorem 1.1 and Remark 1](https://arxiv.org/pdf/2608.31164) depends on dimension. We are quantifying a sufficient argument with freely chosen barriers. This gives no upper bound on the actual range of validity of the Michael–Simon inequality.

## 1. An exact test with rotational symmetry

For a compact family of real $n$ by $n$ matrices $B$ of positive trace consider terms
$$
 \phi(BE)\quad\text{or}\quad \phi(E^\top B E),\qquad E^\top E=I_k .
$$
Each $\phi$ on the corresponding matrix space is continuous, concave, positively homogeneous of degree one and nonpositive on matrices of rank below $k$. A certificate is a finite sum of such terms strictly positive throughout the family. For arbitrary $B$ set
$$
 J(B)=\mathbb E_E \ \lambda_{\min}(E^\top\operatorname{sym}(B)E),
 \qquad \operatorname{sym}(B)=(B+B^\top)/2 ,
$$
using a uniform orthonormal frame.

**Orbit test.** If $J>0$ throughout a compact family then it admits a certificate. If the family is closed under orthogonal conjugation, the converse holds, including failure at equality.

Indeed the least eigenvalue of the symmetric part of a square matrix is a barrier by its Rayleigh formula, testing a kernel vector at any singular matrix. The integral of these barriers is uniformly positive by compactness. Approximation by a finite weighted sum is uniform by continuity.

For necessity take the uniform probability on the conjugation orbit of one $B$ with $J(B)\le0$, and let $P$ denote the random matrix on the orbit. Fix a $k$-plane $V$. Given $P$, mark a unit vector $x\in V$ minimizing $x^\top P x$. Use uniform probability in the minimizing eigenspace, including both signs. This choice is measurable, for instance by projecting a standard Gaussian onto the eigenspace and normalizing. The spectral projection is a pointwise limit of continuous matrix functions. The mean marked value is $J(B)$ by invariance. If necessary mix this choice with an independent uniform vector in $V$, of mean value $\operatorname{tr} B/n>0$, so that the mean marked value is exactly zero.

Then $\mathbb E[P x\mid x]=0$. To see this without pointwise assumptions on conditional laws, apply an independent uniform rotation preserving $V$ and $V^\perp$ to the marked pair by conjugation and rotation respectively. The law is unchanged. For fixed original pair the rotated mark is uniform. Given its new direction the component of the rotated $P x$ perpendicular to that direction averages to zero by the stabilizer, and the parallel component has the original signed magnitude $x^\top P x$. Integrating proves the assertion. Consequently the conditional mean of $P$ kills the marked direction. For $E$ spanning $V$ both projected conditional means have rank below $k$. Conditional Jensen bounds the integral of each term by zero. The unmarked marginal is identical for every $V$, precluding a certificate.

## 2. Sharp operator radius for projections

Write a rank-$k$ projection in its orthogonal image splitting as
$$
 P=\begin{pmatrix} I_k & B\\0&0\end{pmatrix}.
$$
Tilt means $P-Q$, where $Q$ is orthogonal projection onto the same image. We measure $B$ in either operator or Frobenius norm. Transposing all matrices preserves $J$ and the orbit argument. Multiplying each by a positive scalar does not change certification.

Assume $n=2k$, $k\ge2$. For a fixed orthogonal rank-$k$ projection $Q_0$ define
$$
 m_k=\mathbb E\lambda_{\min}(E^\top Q_0 E),\quad
 s_k=\sqrt{(1-2m_k)^{-2}-1}.
$$
Here $0<m_k<1/2$ by generic invertibility and the strict inequality between the least and mean eigenvalues almost surely. For **all** projections with operator tilt at most $s$, a certificate exists exactly when $s<s_k$.

Indeed every $B$ with $\|B\|_{\rm op}\le s$ belongs to the convex hull of $s$ times orthogonal matrices. Take a singular value decomposition and replace each normalized singular value by the mean of a random sign. The function $J$ is concave, and all the extreme choices give the same value by conjugation. Thus the worst case is $B=sI_k$. With $D=\sqrt{1+s^2}$ the symmetric part there is $(1-D)I/2+D Q'$ for an orthogonal rank-$k$ projection $Q'$, by diagonalizing the two by two blocks. Hence
$$
 \min J=(1-D)/2+D m_k .
$$
The orbit test proves the assertion.

## 3. The constant comes from a known random matrix limit

Let $\lambda$ be the smallest eigenvalue defining $m_k$. The real Jacobi density of the eigenvalues $t_i$ is proportional on their ordered region in $[0,1]^k$ to
$$
 \prod_{i<j}|t_i-t_j|\prod_i t_i^{-1/2}(1-t_i)^{-1/2}.
$$
See [Absil, Edelman and Koev, equation (1)](https://sites.uclouvain.be/absil/Publi/RandomSubspaces/randomGrass19.pdf#page=3), with both block sizes equal to $k$. Substituting $t_i=u+(1-u)v_i$ into the probability that all $t_i>u$ gives
$$
 \Pr(\lambda>u)\le (1-u)^{k^2/2}\quad(0\le u\le1),\qquad
 m_k\le 2/(k^2+2).
$$
Indeed $t_i^{-1/2}\le v_i^{-1/2}$ and the Jacobian, differences and remaining edge factors contribute exponents $k,k(k-1)/2,-k/2$.

[Dumitriu, Proposition 1.2 and Theorem 3.8](https://arxiv.org/pdf/1009.4677#page=9) give the limiting law of $k^2\lambda/2$ at $\beta=1$, $a=b=0$. In our units
$$
 \Pr(k^2\lambda>v)\longrightarrow e^{-v/2-\sqrt v}.
$$
The preceding tail bound gives the integrable majorant $e^{-v/2}$. In particular
$$
 k^2m_k\longrightarrow M=\int_0^\infty e^{-v/2-\sqrt v}\,dv,
 \qquad k s_k\longrightarrow 2\sqrt M .
$$
This eigenvalue law is prior work. Its role here is to identify the threshold at which **all** projected concave certificates can fail.

## 4. Sharp order for Frobenius tilt

If $\|B\|_F\le c/\sqrt k$ for a sufficiently small absolute $c>0$, then $J(P)>0$. The equal-tilt examples already give the opposite bound at order $1/\sqrt k$ by section 2. The point of this section is to handle tilt concentrated in a few directions, where the operator test would lose a factor $\sqrt k$.

After orthogonal diagonalization, $\operatorname{sym}P$ dominates a rank-$k$ orthogonal projection $Q$ minus a positive semidefinite matrix supported on $Q^\perp$ with trace at most
$$
 \delta=\sum_i (\sqrt{1+s_i^2}-1)/2\le\|B\|_F^2/4
$$
where $s_i$ are the singular values of $B$. By monotonicity on symmetric matrices, concavity and invariance it suffices to bound $J(Q-\delta vv^\top)$ for one unit vector $v\in Q^\perp$. We may take $v$ independent and uniform in that sphere.

Write $U=E^\top Q E$, $z=E^\top v$, $\lambda=\lambda_{\min}(U)$, and
$$
 R_t=z^\top(U+t I)^{-1}z,\qquad t>0 .
$$
We will use
$$
 \|R_t\|_{L^3}\le C/\sqrt t\qquad(k^{-2}\le t\le1) . \tag{1}
$$
Absolute constants in this section need not be the same at different occurrences.

### Resolvent estimate

Conditional on $E$, diagonalize the positive quadratic form in $v$. Each squared coordinate of the uniform vector has $L^3$ norm at most $15^{1/3}/k$ by the sphere sixth moment $15/[k(k+2)(k+4)]$ (from the Gaussian direction). The trace of the form is $\operatorname{tr}((I-U)(U+tI)^{-1})$. Minkowski gives
$$
 \|R_t\|_3\le C k^{-1}\|\operatorname{tr}(U+t I)^{-1}\|_3 .
$$
Let $l=\min(k,\max(8,\lceil k\sqrt t\rceil))$ and compress $U$ to its first $d=k-l$ coordinates, giving $U_d$. By interlacing
$$
 \operatorname{tr}(U+t I)^{-1}\le l/t+\operatorname{tr} U_d^{-1}.
$$
The last trace is taken as zero if $d=0$. Otherwise generate the first $d$ frame vectors by orthonormalizing a standard Gaussian matrix with independent $k$ by $d$ blocks $A,H$. Cyclicity of trace gives
$$
 \operatorname{tr} U_d^{-1}=d+\operatorname{tr}(H(A^\top A)^{-1}H^\top).
$$
For each row of $H$ its contribution has distribution $\chi_d^2/\chi_{l+1}^2$ with independent numerator and denominator. Rotate that row to the first coordinate, using independence and rotational invariance of $A$. The reciprocal of the first diagonal entry of $(A^\top A)^{-1}$ is the squared length of the first column projected off the other columns by the Schur complement. This has $l+1$ degrees of freedom. The third moment of the quotient is $d(d+2)(d+4)/[(l-1)(l-3)(l-5)]$. By Minkowski the last trace has $L^3$ norm at most $Ck^2/l$. Both this and $l/t$ are at most $Ck/\sqrt t$ when $t\ge k^{-2}$. This proves (1).

### What is lost to a single negative direction?

Let $\xi=\lambda_{\min}(U-\delta zz^\top)$. The event $\xi<-t$ requires $\delta R_t>1$ by conjugating by $(U+tI)^{-1/2}$. For $\delta\le\gamma/k$ and $\gamma<1$ we have $\xi\ge-1$. Thus
$$
 \mathbb E(-\xi)_+\le k^{-2}\Pr(\xi<0)+
 C\delta^3\int_{k^{-2}}^1 t^{-3/2}\,dt .
$$
For a small fixed $a>0$, on $\{\lambda\ge a/k^2\}$,
$$
 z^\top U^{-1}z\le (1+1/a)R_{k^{-2}} .
$$
If in addition $\delta(1+1/a)R_{k^{-2}}\le1/2$, the perturbed compression dominates $U/2$. This gives one way to get a positive lower bound. Care is needed since $\Pr(\lambda<a/k^2)$ can be much larger than $a$. Instead use the preceding negative-part integral starting at $b/k^2$ with small fixed $b>0$. On $b/k^2\le t\le k^{-2}$ monotonicity gives $R_t\le b^{-1} R_{k^{-2}}$. Therefore
$$
 \mathbb E(-\xi)_+\le k^{-2}(b+C_b\gamma^3).
$$
Fix $a$ so that $\Pr(\lambda\ge a/k^2)\ge 3/4$ for all $k\ge2$. This follows from the limiting law and positivity for each finite $k$. By (1) and Markov's inequality, for small enough $\gamma$ the event on which the compression dominates $U/2$ and $\lambda\ge a/k^2$ has probability at least $1/2$. Thus $\mathbb E\xi_+\ge a/(4k^2)$. Take $b<a/8$, then reduce $\gamma$ again to conclude $\mathbb E\xi>0$. This proves the claimed order.

## 5. Scope

For arbitrary compact sets the orbit test above is sufficient. Its converse uses the whole conjugacy orbit. The finite construction in [the elliptic example](barrier-elliptic.md) addresses the difficulty that a smooth area has just one preferred projection per plane and significant restrictions on how fast it can change. Sharp constants for smooth areas at each fixed dimension remain open here. The [hard-edge argument](barrier-spike.md) gives leading constants for all these radii and a transition for varying exponents. The proofs are hand arguments and historical priority is unresolved.

## 6. The whole Schatten scale

For $1\le p\le\infty$ measure tilt by the $\ell_p$ norm of the singular values of $B$. The largest universal sufficient radius, interpreted as a supremum, has order
$$
 \begin{cases}
 k^{-1/2}, &1\le p\le2,\\
 k^{1/p-1}, &2\le p\le\infty .
 \end{cases}
$$
The lower bounds are the Frobenius estimate and the usual norm comparisons. For $p\ge2$ the matching obstruction uses $k$ equal tilts as before. For $p\le2$ take just **one** nonzero singular value $s=5/\sqrt k$. In spectral coordinates
$$
 \operatorname{sym}P=Q+\delta(ww^\top-vv^\top),\quad
 \delta=(\sqrt{1+s^2}-1)/2 ,
$$
with unit $w$ in the image of $Q$ and unit $v$ perpendicular to that image. Average over those two unit spheres independently, holding $Q$ fixed. Test the perturbed compression on a unit eigenvector attaining $\lambda_{\min}(E^\top Q E)$. The expected squared overlaps are $m_k/k$ and $(1-m_k)/k$, respectively. Thus
$$
 J(P)\le m_k-\delta(1-2m_k)/k .
$$
This is negative with a margin of order $1/k^2$ for large $k$ by $m_k\le 2/(k^2+2)$. The orbit test gives the obstruction. The two regimes match at two. Both constructions can be realized by smooth areas as in the companion note.

## 7. A scalar formula and numerical cross-check

For reproducibility the mean in section 3 also admits a two-variable integral. Put $X,Y$ independent chi-squares with $k$ and one degrees of freedom respectively. Then
$$
 \Pr(\lambda>u)=(1-u)^{k^2/2}\mathbb E[(1+u X/Y)^{-k/2}] . \tag{2}
$$
Indeed use the symmetric matrix beta density from the same [principal-angle calculation](https://sites.uclouvain.be/absil/Publi/RandomSubspaces/randomGrass19.pdf#page=3), proportional to $\det(U)^{-1/2}\det(I-U)^{-1/2}$ on $0<U<I$. Substitute $U=I-(1-u)V$. The remaining integral after the outer power is proportional to the expectation of $\det(I-(1-u)V)^{-1/2}$ under a matrix beta law with parameters $k/2,(k+1)/2$. The normalizing factor is obtained by dividing by the same integral at $u=0$. For a positive matrix $A$, polar integration of $\exp(-x^\top A x)$ gives $\det(A)^{-1/2}=\mathbb E_e(e^\top A e)^{-k/2}$ for a uniform unit vector $e$. Here $r=e^\top V e$ is beta with parameters $k/2,(k+1)/2$, by interpreting $V$ as the compression of a rank-$k$ projection in dimension $2k+1$. Tilting by $(1-r)^{-k/2}$ changes its second parameter to $1/2$. This gives (2) since $r/(1-r)$ after tilting has the distribution of $X/Y$.

It follows independently that the limiting survival function is $e^{-v/2}\mathbb E e^{-v/(2Y)}=e^{-v/2-\sqrt v}$. Indeed use $u=v/k^2$ and $X/k\to1$ in probability. For the last expectation set $s=\sqrt v$ and differentiate the Gaussian integral on $x>0$ with integrand $\exp(-(x^2+s^2/x^2)/2)$ in $s>0$. Substitution $x=s/y$ shows the derivative is minus the integral, with the normalization fixed at zero. This derivation is included for checking the scale and makes no novelty claim for the random matrix formulas.

Run **python3 -W error -B barrier_threshold.py** with NumPy 2.2.5. The [script](barrier_threshold.py) uses Gauss–Legendre quadrature in $t=k\sqrt u$ and $\theta$ with $r=\cos^2\theta$, at orders 180 and 300. It checks $m_2=(1-\pi^2/16)/2$ (also obtainable by direct integration of the two eigenvalues) and compares the scaled means with 8000 independent simulated compressions per dimension through $k=16$. The estimated $k s_k$ decreases from about 2.552 at $k=2$ to 1.673 at $k=64$. The analytic limit is about 1.660. Indeed $M=2(1-\sqrt{\pi/2}\,e^{1/2}\operatorname{erfc}(1/\sqrt2))$. These are diagnostics, without certified quadrature errors. The theorem uses the integral and its limit.

[EllipticBarrier.lean](EllipticBarrier.lean) checks the scalar threshold equivalence, the scaled-radius identity, the exponent arithmetic, the one-direction obstruction inequality and parts of the finite correction argument in the companion note. All expectation and spectral comparisons are hand arguments.
