# Exact mixing has a power-law cost

How asymmetric can a transition be if every starting distribution must become exactly uniform after $r$ steps? All nonconstant eigenvalues are then zero. Even with this restriction the limiting norm ratio is the [same number](drift-proof.md) $\Gamma\simeq0.633545252$. Here we bound the cost of a **fixed deadline** from both sides by powers of $r$.

For a finite doubly stochastic matrix $P$ of size at least two, let $J$ be the averaging matrix and let $D$ be either $\|I-P\|_2$ or its complex numerical radius. Define
$$
 \Delta_r=\Gamma-\sup_{P^r=J}\frac{\|\operatorname{skew}P\|_2}{D},
 \qquad
 \kappa=\frac12+\frac{\arcsin\Gamma}{\pi}.
$$
The supremum allows all sizes. Constants below are absolute.

**Proposed bounds.** For either choice of $D$ and $r\ge2$,
$$
 c\, r^{-2\kappa/(2+\kappa)}\ \le\ \Delta_r\ \le\ C\,r^{-1/101}. \tag{1}
$$
The lower-bound exponent is approximately $0.52855$. The upper construction uses at most $r+1$ states for sufficiently large $r$. Previously the [nilpotent estimate](drift-mixing.md) gave a lower bound of order $r^{-2}$ for the operator norm, and the [universal filter](drift-filter.md) gave an upper bound of order $(\log r)^{-2}$. The improvement here is asymptotic. The constants can be very large and the correct exponent is unknown.

The proofs use two different constructions. The lower bound turns a nearly optimal vector into an analytic polynomial whose values must fit into a corner. The upper bound lets a step of angle $t$ wait a random number of whole turns, with the waiting distribution chosen **depending on $t$**. Its mean must be infinite. A general consequence is an exact realization of the maximum using only nonnegative jumps on the real line with disk tests at every real frequency.

## 1. The corner of the feasible region

Write $a=\sqrt{1-\Gamma^2}$, $u=a+i\Gamma$, $v=-a+i\Gamma$, and $\theta=\pi\kappa$. For every $z=x+iy$ in the [closed network region](drift-proof.md) $\mathcal Z$,
$$
 x\ge0,\quad |z|\le1,\quad y\le\Gamma,\qquad
 |z-u|\le C(\Gamma-y). \tag{2}
$$
The last estimate is stronger than the first three. By the [summable dual](drift-nonattainment.md) with [positive first multiplier](drift-structure.md),
$$
 \Gamma-y\ge a_1(1-\operatorname{Re}(\bar u z)),\qquad a_1>.002 .
$$
Indeed the first disk is tight at the maximizer and the other multiplier losses and integrated slack are nonnegative. Now $a(a-x)=1-\operatorname{Re}(\bar u z)-\Gamma(\Gamma-y)$, proving (2).

The function
$$
 W(z)=\frac{u-z}{z-v},\qquad H(z)=W(z)^{1/\kappa}
$$
takes the interior of the disk below the horizontal cut into the upper half-plane, using argument between zero and $\theta$ for $W$. In fact
$$
 \operatorname{Im}W=\frac{2a(\Gamma-y)}{|z-v|^2},\qquad
 \operatorname{Im}(e^{-i\theta}W)=-\frac{a(1-|z|^2)}{|z-v|^2}.
$$
On $\mathcal Z$ the denominator $|z-v|$ lies between $a$ and two. Thus $|H(z)|$ is comparable to $|u-z|^{1/\kappa}$. Also $H(1)$ is real and nonzero and the indicated branch extends analytically through a neighborhood of 1.

We will use two elementary consequences of Schwarz–Pick for a holomorphic map $G$ from the open unit disk into the upper half-plane. With $A=G(z_1)$, $B=G(z_2)$ and $\rho=|(z_1-z_2)/(1-\bar z_2z_1)|$,
$$
 (1-\rho)|A-B|^2\le4\operatorname{Im}A\operatorname{Im}B,\qquad
 \frac{|A|}{|B|}\le \frac{1+\rho}{1-\rho}. \tag{3}
$$
Both follow from $|A-B|\le\rho|A-\bar B|$. The modulus estimate works in both directions.

## 2. A degree bound at a corner

Suppose a nonconstant polynomial $F$ of degree at most $N\ge2$ maps the closed disk into $\mathcal Z$. Put $p=u-F$, $R=1-1/N$. Then
$$
 |p(1)|\ge c\,|p(R)| . \tag{4}
$$
Here and below $c>0$ may decrease. To prove this, use $G=H\circ F$ in (3), valid by the open mapping theorem. For $|z|=1$, the two points $Rz,R$ have
$$
 \frac{1+\rho}{1-\rho}\le4\frac{|1-R^2 z|^2}{(1-R^2)^2}
 \le4(1+N|1-z|)^2.
$$
It follows that $|p(Rz)|\le C(1+N|1-z|)^{2\kappa}|p(R)|$. Put $D_N(z)=(1+z+\cdots+z^{N-1})/N$. Its modulus on the circle is at most $\min(1,2/(N|1-z|))$. Hence
$$
 L(z)=D_N(z)^2p(Rz)
$$
has degree at most $3N$ and supremum at most $C|p(R)|$ on the unit disk. Up to radius $1/R+1/N$ the bound increases by at most an absolute factor, by applying the maximum principle to the reciprocal polynomial. Cauchy's derivative estimate therefore bounds $|L'|$ by $CN|p(R)|$ on $[1,1/R]$. On this segment $D_N\ge1$ and $|D_N'|\le CN$ by summation. Differentiating the quotient gives $|p'|\le CN|p(R)|$ on $[R,1]$.

For $0<\varepsilon<1$ put $R'=1-\varepsilon/N$. For $R,R'$ the ratio $(1+\rho)/(1-\rho)$ is at most $2/\varepsilon$. The other direction of (3) gives $|p(R')|\ge c\varepsilon^\kappa |p(R)|$. Moving to 1 costs at most $C\varepsilon |p(R)|$. Fix $\varepsilon$ sufficiently small since $\kappa<1$. This proves (4). The strict corner is essential to this comparison.

## 3. Applying the degree bound to an exactly mixing chain

Let $\delta=\Gamma-\|\operatorname{skew}P\|_2/D$. Since $P^r=J$, the restriction $M$ of $P$ to the orthogonal complement of constants satisfies $M^r=0$. Consequently $1\le D\le2$. The [phase law](drift-proof.md) of $(I-P)/D$ at a unit vector attaining the positive skew score places at least $1-1/D$ at angle zero. This uses only the diagonal bound $1/D$. The [atom estimate](drift-nonattainment.md) gives
$$
 1-1/D\le64\sqrt\delta . \tag{5}
$$
This works under both normalizations. We may assume $\delta$ small since otherwise the lower bound is automatic. Take an attaining vector $x$ perpendicular to constants, possible since the skew part annihilates constants.

Decompose this subspace into the successive orthogonal differences of $\ker M^j$, $1\le j\le r$. Write $x=\sum x_j$ in those layers. The operator $M$ sends each layer strictly down. For $|\zeta|=1$ the vector $\sum\zeta^j x_j$ therefore gives the numerical value
$$
 F(\zeta)=D^{-1}\left(1-\sum_{i<j}\zeta^{j-i}x_i^*M x_j\right).
$$
By convexity and the maximum principle the entire closed disk maps into $\mathcal Z$. Here $F(0)=1/D$ and $\operatorname{Im}F(1)=\Gamma-\delta$. This is a nonconstant polynomial of degree at most $r$.

Use (4) with $N=r$. Equations (2) and (4) give $|H(F(R))|\le C\delta^{1/\kappa}$. By (5), $H(F(0))$ stays away from zero and its imaginary part is at most $C\sqrt\delta$, using analyticity near 1. Thus the first estimate in (3) at $0,R$ implies
$$
 c/r\le C\sqrt\delta\,\delta^{1/\kappa}.
$$
This proves the lower half of (1). The small imaginary part at the central value improves the exponent relative to using the modulus estimate alone.

## 4. A one-sided real-line problem with the same exact height

Let $X\ge0$ be a random variable and set
$$
 F_X(\xi)=1-\mathbb E e^{-i\xi X},\qquad |F_X(\xi)|\le1\quad(\xi\in\mathbb R).
$$
The maximum of $\operatorname{Im}F_X(1)$ is exactly $\Gamma$, and it is **attained**. Every optimizer satisfies $\mathbb E X^\kappa=\infty$. Some optimizer has $\mathbb E X^s<\infty$ for every $0<s<1/50$.

The upper bound follows by wrapping the line onto the circle. In fact $F_X(\xi)\in\mathcal Z$ at every real $\xi$ by wrapping $\xi X$. For the necessary moment divergence, extend to the lower half-plane, where $F_X$ is bounded and analytic. Its values are still in $\mathcal Z$ by convexity. Explicitly $F_X(t-ih)$ is the Poisson average of the boundary values, since the averaging multiplier is $e^{-h|X|}$. In the equality case $F_X(1)=u$ by (2). Apply the modulus estimate of (3) after a conformal change of source, between $1-i$ and $1-ih$, $0<h<1$. The ratio $(1+\rho)/(1-\rho)$ is $1/h$. Hence
$$
 |u-F_X(1-ih)|\ge c_X h^\kappa .
$$
But the left side is at most $\mathbb E(1-e^{-hX})$, which is $o(h^\kappa)$ under a finite $\kappa$ moment by dominated convergence. This proves necessity.

### 4.1. Adding a random number of whole turns

Take the maximizing circle law $\mu$. It is supported in $[0,T_0]$ for $T_0=\pi-.001$ by [the support proof](drift-structure.md). Given $t$ drawn from $\mu$, let $X=t+2\pi L$ for a nonnegative integer $L$ with conditional probability generating function
$$
 \mathbb E[z^L\mid t]=\exp[-A t^\beta(1-z)^\alpha],\qquad
 A=10^4,\quad\beta=1/8,\quad\alpha=1/50. \tag{6}
$$
This is a compound Poisson law with rate $A t^\beta$ and jump generating function $1-(1-z)^\alpha$. Its positive coefficients sum to one by the binomial series. In particular integer Fourier tests and the target height are preserved exactly. The same formula gives
$$
 \mathbb E(1-e^{-hX})\le h\pi+A\pi^\beta(2\pi h)^\alpha\qquad(h>0). \tag{7}
$$
Thus $\Pr(X>R)\le C R^{-\alpha}$ for $R\ge1$ by taking $h=1/R$, proving the finite moments asserted above.

### 4.2. Why all intermediate frequencies pass

Write $\xi=j+\phi/(2\pi)$ with $j$ integral and $|\phi|\le\pi$. Put $s=A(1-e^{-i\phi})^\alpha$. On $[0,T_0]$ the noninteger part of the Fourier integrand is
$$
 \exp[-s t^\beta-i\phi t/(2\pi)] .
$$
We extend it to a periodic function that is a convex combination of integer exponentials. With negative exponent convention for the transform, either sign of integer frequency gives valid tests.

On $[-\pi,\pi]$ let $g(t)=|t|^\beta$. For $b=\beta,1$ let $h_b$ be odd, equal to $t^b$ on $[0,T_0]$, then linear to zero at $\pi$. These are continuous periodic functions. For every integer $n\ge1$,
$$
 -\widehat g(n)\ge\frac{.13}{\pi n^{1+\beta}},\quad
 |\widehat h_\beta(n)|\le\frac4{\pi n^{1+\beta}},\quad
 |\widehat h_1(n)|\le\frac{10}{\pi n^{1+\beta}} . \tag{8}
$$

For the first inequality integrate by parts. The numerator after scaling by $\pi n^{1+\beta}$ is
$\beta\int_0^{n\pi} w^{\beta-1}\sin w\,dw$. The absolute half-wave integrals decrease. A lower bound for the integral is the first half-wave minus $2\pi^{\beta-1}$. On $[0,\pi]$ the sine Taylor polynomial through degree seven is a lower bound by its alternating tail. Thus the integral is greater than
$$
 \pi^\beta\left(
 \frac{\pi}{1+\beta}-\frac{\pi^3}{6(3+\beta)}
 +\frac{\pi^5}{120(5+\beta)}-\frac{\pi^7}{5040(7+\beta)}
 -\frac2\pi\right)>1.04 .
$$
The same alternating bounds from above give absolute summability of $\widehat g$.

For the other two estimates integrate by parts in the sine coefficient. In the scaled numerator, the first interval for $h_\beta$ costs at most $1+2\beta$, using the integral of $\beta w^{\beta-1}\cos w$ up to one and then the decreasing weight with a primitive of cosine bounded in difference by two. For $h_1$ it costs at most $n^{\beta-1}\le1$. The linear part costs at most
$$
 T_0^b n^\beta\min(1,1000/n)\le T_0^b\,1000^\beta
$$
since $\sin(n\pi)=0$. This gives (8).

The periodic exponent to use is
$$
 U=(\operatorname{Re}s)g+i(\operatorname{Im}s)h_\beta+i(\phi/(2\pi))h_1 .
$$
Its coefficients are real. At every nonzero frequency they are nonpositive. Indeed $|\operatorname{Im}s|\le .0315\operatorname{Re}s$ by the sector $|\arg s|\le\pi/100$, with zero handled separately. Also $|\phi|/(2\pi)\le .00006\operatorname{Re}s$ since $|1-e^{-i\phi}|\ge 2|\phi|/\pi$ and $\cos(\pi/100)>.99$. Now use $4(.0315)+10(.00006)<.13$ in (8).

As $U(0)=0$ and the series is absolutely convergent, $U=\sum_{n\ne0}b_n(1-e^{int})$ with $b_n\ge0$ summable. Hence $e^{-U}$ is an absolutely convergent convex combination of integer exponentials by expanding the exponential. On the required arc this equals the desired noninteger factor. Integrating $e^{-ijt}e^{-U(t)}$ against $\mu$ gives the corresponding convex combination of integer moments. Thus the entire line satisfies the disk tests. This completes the proof about $X$.

## 5. From a nonnegative real jump to an exactly mixing matrix

For mesh $h>0$ round $X/h$ linearly between its two adjacent nonnegative integers to obtain $K$. Write $p(z)=\mathbb E z^K$. Then
$$
 \sup_{|z|\le1}|1-p(z)|\le1,\qquad
 \operatorname{Im}(1-p(e^{-ih}))\ge\Gamma-h^2/8 . \tag{9}
$$
For the first statement evaluate at $e^{-i\omega}$. The linear interpolant of the samples $e^{-ij\omega}$ as a function of the input $x$ in mesh units is $e^{-i\omega x}$ times a periodic function of period one. Its Fourier expansion uses frequencies $\omega+2\pi l$ with coefficients $\operatorname{sinc}^2((\omega+2\pi l)/2)$, where $\operatorname{sinc} t=\sin(t)/t$. Integrating the triangular hat gives these coefficients. They sum to one by evaluation at zero. Thus the rounded test is a convex combination of real-frequency tests at $(\omega+2\pi l)/h$. The maximum principle fills the disk. The second estimate is linear interpolation of sine with second derivative bounded by one.

Use the [finite clock](drift-mixing.md), which has $b^2$ states, $L=b^2-1$ and the orthogonal splitting
$$
 S=1\ \oplus\ \lambda T,\qquad \lambda=(b+1)/(b+2),
$$
where $T$ is the $L$-dimensional shift with ones on the superdiagonal. Here $1$ acts on constants and $S$ in the original coordinates is doubly stochastic with $S^L=J$. For $p_0=\Pr(K=0)<1$ take
$$
 P=\frac{p(S)-p_0 I}{1-p_0}.
$$
It is doubly stochastic and $P^L=J$ since only positive powers occur. The apparent infinite sum is finite after combining the tail at $J$. **Removing the zero step costs no ratio** since $I-P$ is a positive multiple of $I-p(S)$.

By (9), $\|I-p(S)\|_2\le1$. On the nonconstant part, compress the bilateral shift to $L$ consecutive sites, which compresses every positive power to the corresponding power of $T$, and use the Fourier multiplier $1-p(\lambda e^{it})$. Take the unit vector on that part with consecutive entries proportional to $e^{-ihj}$. Its numerical value for $p(S)$ is
$$
 \mathbb E\big[\lambda^K(1-K/L)_+ e^{-ihK}\big].
$$
The error from $p(e^{-ih})$ is at most
$$
 \mathbb E(1-\lambda^K)+\frac{1}{L(1-\lambda)}
 \le C\big((bh)^{-\alpha}+1/b\big) \quad (bh\ge1).
$$
For the second term use $K\lambda^K\le1/(1-\lambda)$. For the first use $K\le1+X/h$, $-\log\lambda\le1/b$ and (7). Thus the skew ratio has deficit at most $C[h^2+(bh)^{-\alpha}+1/b]$ under either normalization, using (9) for the numerator. Choose $h=b^{-1/101}$ and $b=\lfloor\sqrt{r+1}\rfloor$. This proves (1).

## 6. Comparisons and verification

[Haagerup and de la Harpe](https://www.isibang.ac.in/~soumyashant/misc/collected-works-of-haagerup/1990s/1992_The_numerical_radius_of_a_nilpotent_bounded_operator_on_a_Hilbert_space.pdf) bound the numerical radius of a nilpotent operator in terms of its norm and nilpotency index. Our lower bound uses the corner of the feasible region of a **translated and normalized** nilpotent operator and the initial value forced by the atom estimate. [Mehta and Schulman](https://arxiv.org/abs/1909.12497) supply the clock construction. Discrete stable laws and the generating function in (6) are classical, see [Steutel and van Harn](https://projecteuclid.org/journals/annals-of-probability/volume-7/issue-5/Discrete-Analogues-of-Self-Decomposability-and-Stability/10.1214/aop/1176994950.pdf). The key use here is the angle-dependent choice of waiting time and the periodic extension controlling all real frequencies. The earlier lower bound for a single polynomial tested against **every** target transition in [the filter problem](drift-filter.md) is consistent with this result. The construction here uses the particular maximizing law. The [generator spectrum comparison, equation (27)](https://arxiv.org/pdf/2504.07903#page=7) uses the maximum exit rate. For the chains here the nonzero generator spectrum consists of a single real value, while the asymmetry is measured in operator norm or numerical radius. Historical priority remains unresolved.

Run **python3 -S -W error -B drift_causal.py** with the standard library. The [checker](drift_causal.py) verifies the constants by rational inequalities, including Machin bounds for $\pi$. It also verifies the geometric waiting law obtained by rounding a unit-rate exponential on mesh $\log 2$ and conditioning on a positive rounded step, on clocks of 4, 9 and 16 states. In that example $\Pr(K=j)=(1-e^{-h})^2e^{-(j-1)h}/h$ for $j\ge1$ by integrating the hat. The optional **--float** flag illustrates the corner transformation and interpolation with a two-atom law. These examples test the construction and do not compute a near-extremal matrix. The large constants in the proof make it unsuitable as a numerical recipe at modest sizes.

[CausalClock.lean](CausalClock.lean) checks eight statements including the phase-polynomial identity for finite families, the two Schwarz–Pick implications, the lens rotation, coefficient domination and transfer algebra. The analytic function theory, existence of the conditional law, asymptotics and full conclusions are hand proofs, subject to independent review.
