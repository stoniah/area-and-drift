# Why a single analytic formula cannot give the sharp network law

The maximizing step distribution for the [directed network bound](drift-proof.md) is unique. One might try to fit a smooth formula on one interval, allowing a jump at the start and a sharp or even infinitely flat cutoff at the end. **A density real analytic throughout the open interval is impossible.** The proof actually forces several internal singularities and puts arithmetic restrictions on any description by finitely many pieces.

A real analytic function is one that agrees locally with its convergent power series. Failure of analyticity need not mean a visible corner. We distinguish those two possibilities below. The entire argument is by hand, using the previously [certified arc and parity bounds](drift-parity.md). Priority remains unsettled.

## 1. Statements

Use normalized measure $dm=dt/(2\pi)$ on the circle. Write $f$ for the density of the probability maximizing $\int\sin t\,f(t)\,dm(t)$ under all constraints $|1-\widehat f(n)|\le 1$. The Fourier sign is negative. Its support contains $[0,L]$ and is contained in $[0,T]$, with $L$ the last point of the initial interval and $T$ the last support point. We have $.91\pi<L\le T<\pi$. The density jumps at zero, is continuous elsewhere and vanishes at $T$.

Let $Y$ be the set where $f$ has no real analytic representative in any neighborhood. Both endpoints belong to $Y$. Form the continuous **slack density**
$$
 p=f+\check f-f*\check f,\qquad \check f(t)=f(-t),\qquad
 P(n)=\widehat p(n)=1-|1-\widehat f(n)|^2 .
$$
Here $*$ is circular convolution with $dm$. We have $P(n)\ge0$, $P(0)=1$, and $p$ vanishes outside $[-T,T]$. No pointwise sign of $p$ is required.

**Theorem.** If $Y$ is finite, then the analytic singularities of $p$ include at least thirteen distinct rational multiples of $\pi$, all in $Y-Y$. At least one of these rational multiples belongs to $[L,T]$. In particular

* There are at least two distinct failures of real analyticity in $(0,T)$, with or without the finiteness assumption.
* If the support is connected and $T/\pi$ is irrational, there are infinitely many such failures.
* If $f$ is real analytic on finitely many pieces with analytic continuation up to and across each end from the corresponding side, there must be at least **five internal derivative jumps** at different points, all at the same odd derivative order. At least six different positive rational multiples of $\pi$ in $(0,T]$ must be sites of derivative jumps, counting the cutoff if appropriate.

There is no assertion here that the actual endpoint is irrational or that the optimizer has a derivative jump. The last conclusion needs the extension condition. A smooth function flat at a breakpoint need not satisfy it.

## 2. A nonzero limit that sees only failures of analyticity

Here is a useful way to pass from the high Fourier coefficients of $p$ to a two-sided sequence. Plain translates would converge to zero. Since $p$ is nonzero and vanishes on an open arc, it cannot be real analytic globally. By exponential convergence of Fourier series with exponentially decaying coefficients, and evenness, there are integers $N\to\infty$ with $P(N)>0$ and $\log P(N)=o(N)$.

For these $N$, take
$$
 K_N(t)=e^{iNt}\cos^{2N}(t/2),\quad
 H_N=p*K_N,\quad
 M_N=\max_n\widehat H_N(n).
$$
The Fourier coefficients of $K_N$ are the binomial probabilities $4^{-N}\binom{2N}{n}$ on $0\le n\le2N$. Thus $M_N\ge P(N)/(2N+1)$, and a maximizing index $n_N$ satisfies $n_N/N\to1$ by exponential concentration of the binomial outside any fixed relative neighborhood. Take a subsequence along which
$$
 w(j)=\lim_N \widehat H_N(n_N+j)/M_N
$$
exists for all integers. We have $0\le w\le1$ and $w(0)=1$. These numbers are the Fourier coefficients of the distributional limit of $e^{-in_N t}H_N(t)/M_N$, by summability of the Fourier coefficients of each smooth test function.

**Localization.** This distribution is supported on the analytic singularities $X$ of $p$. Indeed, if $p$ is real analytic around $x$, take a small $b>0$ so that $p(t-s)$ extends holomorphically to $|\Re s|\le b$, $|\Im s|\le\epsilon$ for all $t$ in a smaller neighborhood of $x$. The convolution integral outside $|s|<b$ in one period is exponentially small. In the remaining integral move the segment up by $i\epsilon$. On the upper segment
$$
 |K_N(u+i\epsilon)|\le
 \big[e^{-\epsilon}\cosh^2(\epsilon/2)\big]^N .
$$
The base is strictly less than one. On the vertical sides $|\cos((\pm b+iv)/2)|^2=\cos^2(b/2)+\sinh^2(v/2)<1$ for small enough $\epsilon$ and $0\le v\le\epsilon$. These exponential bounds survive division by $M_N=e^{-o(N)}$. This proves localization.

If $Y$ is finite, $X\subset Y-Y$. To see this for the convolution at a point outside $Y-Y$, take fixed small integration arcs around the singularities of the first factor. On those arcs the second factor is uniformly analytic in the output point. Around each moving singularity of the second factor instead use that factor's argument as the integration variable. The two families of arcs stay disjoint. The remaining integrals have analytic integrands on compact pieces and endpoints depending affinely on the output point. They are analytic by linear parametrization and holomorphic extension. The individual terms $f,\check f$ also have their singularities in $Y-Y$ since $0\in Y$.

A distribution supported on finitely many points is a sum of point masses and their derivatives. Bounded Fourier coefficients eliminate all positive derivative orders. Indeed the leading exponential sum after dividing by the top power of $j$ would tend to zero, while its mean square tends to the sum of squared amplitudes. We have obtained
$$
 w(j)=\sum_{x\in X}d_x e^{-ijx}. \tag{1}
$$

## 3. Two properties inherited from the extremal problem

The [parity proof, sections 4–5](drift-parity.md) supplies bounded nonnegative coefficients $\lambda_n$ with $\lambda_n=0$ when $P(n)>0$. For every odd $d=1,3,5,7,9$ we have $\liminf_{n\to\infty}(\lambda_n+\lambda_{n+d})>0$. Hence
$$
 w(j)w(j+d)=0\qquad(j\in\mathbb Z). \tag{2}
$$
In addition, with $C>0$ and $\rho=\pi-L$ there is a bounded real-on-real entire function $F$ of type at most $\rho$ satisfying
$$
 \lambda_n=C+(-1)^n F(n)+o(1).
$$
Take a further subsequence so that $(-1)^{n_N} F(n_N+z)$ converges locally uniformly to $D(z)$. The uniform strip bounds and type control are proved in the same sections of the parity proof. In particular for every $\epsilon>0$ small the bound is a constant times $(1+|\Im z|)^2 e^{(\rho+\epsilon)|\Im z|}$, independent of the real part. We obtain
$$
 C+(-1)^jD(j)\ge0,\qquad C+(-1)^jD(j)=0\quad\text{if }w(j)>0 . \tag{3}
$$
This takes account of the small error in the original dual formula. It would be insufficient to count signs in a single finite block using an asymptotic density result for initial segments.

## 4. Extracting a periodic pattern

Choose reals $\beta_1,\ldots,\beta_r$ so that $1,\beta_1,\ldots,\beta_r$ are a rational basis for the span of $1$ and all $x/(2\pi)$ in (1). Choose an even common denominator $q$ of the coordinates. On each residue $a$ modulo $q$, $w(a+qm)$ is a trigonometric polynomial $U_a$ evaluated at $m\beta$ modulo one. By Kronecker density each $U_a$ is real and nonnegative. Put
$$
 v(a)=\int_{\mathbb T^r}U_a .
$$
This retains exactly the rational frequencies of (1). It is $q$-periodic and $v(0)>0$ since $w(0)=1$. The case $r=0$ just means taking $v=w$.

The property (2) survives this averaging. The polynomials for the two residues, with the appropriate translation by a multiple of $\beta$ for the carry, have zero product on a dense orbit, hence everywhere. One must vanish identically because a nonzero trigonometric polynomial has zero set of measure zero. That fact follows by induction from the one-variable root bound and Fubini. For any residue with $v(a)>0$, the fraction of $0\le m<H$ with $w(a+qm)=0$ tends to zero by uniform distribution, since the zero set is closed and null. Uniform distribution here follows by summing geometric series for each nonconstant character and approximating continuous functions by trigonometric polynomials.

Average the translates $D(z+qm)$ over $0\le m<H$ and pass to a locally uniform subsequential limit $D_0$. The same strip bounds hold. The limit is $q$-periodic by telescoping and satisfies
$$
 D_0(a)=(-1)^{a+1} C\quad\text{at every residue with }v(a)>0 .
$$
Indeed $q$ is even, (3) holds on a set of relative density one in each such progression, and $D$ is bounded on the line. Moving the contour for each periodic Fourier coefficient to arbitrarily high or low imaginary part shows $D_0$ is a trigonometric polynomial of degree at most $q(\pi-L)/(2\pi)$, in the angular variable $2\pi z/q$.

## 5. Counting the necessary singularities

Write $R$ for the largest absolute angular frequency in the periodic sequence $v$, chosen in $(-\pi,\pi)$. We have $R\le T$ since $X\subset[-T,T]$. The sequence comes from a real trigonometric polynomial of degree $qR/(2\pi)$ in the angular variable. List its positive integer samples cyclically through one period, including the step from the last back to the first. Let $s$ count the odd steps. A step of length $m$ contains $m-1$ intervening zero samples. The endpoint signs agree, so total real zero multiplicity in this interval is even, at least $m-\mathbf1_{m\ {\rm odd}}$. The nonzero polynomial giving $v$ therefore has at least $q-s$ zeros with multiplicity. Meanwhile $D_0$ changes sign on each odd step. Consequently
$$
 q-s\le qR/\pi,\qquad s\le q(1-L/\pi),\qquad L\le R\le T . \tag{4}
$$
In particular $R$ is a rational multiple of $\pi$ in the required interval, and $s>0$. Every odd step has length at least eleven by (2). Thus $v$ has at least ten consecutive zero values. A sum of at most ten distinct exponentials cannot do this unless it vanishes identically, by the Vandermonde determinant on consecutive integers. This gives at least eleven frequencies. The number is odd since the real sequence has positive mean, conjugate pairs and no frequency at $\pi$.

**Why eleven cannot suffice.** Suppose there are exactly eleven frequencies. Every odd step has length exactly eleven, since eleven consecutive zeros would force the entire sequence to vanish. Translate the sequence so that an odd step starts at zero, and let $h>0$ be the distance to the next start of an odd step, using the periodic list. Thus $h$ is odd. The translates starting at these two positions both have zero values at $1,\ldots,10$. By the same Vandermonde argument the space of exponential sums on these eleven frequencies satisfying the ten equations has dimension one. Hence the two translates are proportional. The factor is positive and some positive power of it equals one by periodicity. So $h$ is a period. There is exactly one odd step per period $h$ and (4) gives $1/h\le 1-L/\pi<.09$, since $s/q=1/h$ by periodic counting. In particular $h>11$.

Within the period represented by $1,\ldots,h$ all positive samples are in $11,13,\ldots,h$. The discrete Fourier transform on that period therefore evaluates a nonzero polynomial of degree at most $(h-11)/2$ on the squares of the $h$-th roots of unity, up to a nonvanishing phase. The squares are distinct since $h$ is odd. There are exactly eleven nonzero Fourier coefficients (each of the eleven frequencies has period dividing $h$ by linear independence). The polynomial would have $h-11$ roots, impossible. This proves the thirteen-frequency bound. With at most three points in $Y$, $Y-Y$ has at most seven distinct elements. The first two conclusions follow.

## 6. When the pieces extend through their ends

For the last assertion of section 1 assume the stated extension hypothesis. The same splitting of convolution integrals now shows $p$ is piecewise analytic up to each end. In fact, between successive differences of breakpoints, the integral is a sum over intersections of intervals with affine endpoints, with each integrand extending analytically on the chosen pair of closed pieces. At a collision use the corresponding formula on each side.

Let $k$ be the lowest order of any derivative jump of $f$ away from zero. It is finite and positive because $T$ is a genuine endpoint. Repeated integration by parts on the pieces gives, for positive $n$ and fixed $b$,
$$
 \widehat f(n)=\sum_{j=0}^b
 \frac{\sum_y [f^{(j)}]_y e^{-iny}}{2\pi(in)^{j+1}}+O(n^{-b-2}),
$$
where jumps are right minus left. Up to and including $n^{-k-1}$ the expansion of $|\widehat f(n)|^2$ has only constant frequencies, since each factor starts at order $1/n$ and nonzero locations first appear at order $n^{-k-1}$. In $P(n)=2\Re\widehat f(n)-|\widehat f(n)|^2$, the coefficients before $n^{-k-1}$ must all vanish. Otherwise a nonzero constant would be the leading term after scaling and all sufficiently large samples would be nonzero, contradicting (2) for the original samples. At order $n^{-k-1}$ there is a nonzero exponential sum $U(n)$ with frequencies at zero and the two signs of the order-$k$ jump locations away from zero. No such nonzero location cancels its reflection since they all lie strictly between zero and $\pi$.

Choose $n_i\to\infty$ with $U(n_i)$ bounded away from zero by the positive limiting mean square, and pass to a subsequence so that all phases in this finite sum converge. Then $w(j)=\lim_i n_i^{k+1}P(n_i+j)$ is bounded, nonnegative, has $w(0)>0$, and uses only these frequencies. Sections 3–5 apply verbatim with $n_i$ in place of $n_N$. The periodic part must have at least thirteen frequencies, requiring at least six distinct **positive rational multiples of $\pi$** with order-$k$ jumps. One of them is in $[L,T]$. At most one of these locations is the endpoint, giving at least five internal jumps.

There is one extra restriction. The period average of the nonnegative $v$ is positive, so the constant term of $U$ is nonzero. Constant terms in the expansion of $P$ occur only in even inverse powers. This holds for $2\Re\widehat f$ by reality at the origin and for the origin contribution to $|\widehat f|^2$ by invariance under $n\mapsto -n$. Thus $k$ is odd.

## 7. Background and scope

The passage to normalized translates is related to [Breuer and Simon, *Natural Boundaries and Spectral Theory*, Theorem 1.3](https://web.ma.utexas.edu/mp_arc/c/10/10-29.pdf#page=3). Ordinary right limits of the Fourier coefficients in this problem are all zero. Section 2 gives the needed localized normalization directly. For the analytic localization heuristic compare the use of a Gaussian packet in analytic wave front analysis. The binomial kernel makes all contour and normalization estimates elementary here. The cyclic counts are a finite version of [the earlier parity proof](drift-parity.md), which used Cartwright theory. The main additional input specific to the optimization is the simultaneous dual bound (3). The proof does not identify which class of densities actually occurs.

## 8. A sharpness test for the argument

Thirteen genuinely suffices for the abstract frequency and gap tests used here. Take $\gamma=\pi/13$, $L=T=\pi-\gamma$ and let $u$ represent $t-\pi$ modulo $2\gamma$ in $[-\gamma,\gamma]$. Up to positive normalization to mean one, set
$$
 p_*(t)=\cos t+\tfrac13\cos 2t+\cos u-\tfrac13\cos 2u.
$$
It vanishes in the terminal gap around $\pi$ and has exactly thirteen derivative jumps at the thirteenth roots of unity in angular coordinates, since the one-sided derivative of the last two terms at $u=\gamma$ is $\sin\gamma(-1+\tfrac43\cos\gamma)>0$. The mean before normalization is $(\sin\gamma/\gamma)(1-\tfrac13\cos\gamma)>0$. Aside from the two displayed low harmonics the only nonconstant coefficients occur at nonzero multiples $n$ of thirteen, with values before normalization
$$
 \frac{\sin\gamma}{\gamma}\left(
 \frac{4\cos\gamma}{3(n^2-4)}-\frac1{n^2-1}\right)>0 .
$$
This follows by integrating the two cosines in $u$ over one period, including the phase from the shift by $\pi$. The high-frequency positivity pattern satisfies the forbidden-distance condition and the dual sign test with $F(z)=-C\cos(\gamma z)$. The limiting periodic pattern concentrated on multiples of thirteen has thirteen frequencies. This example does **not** solve the original problem. It gives no factorization by an optimizing probability and no optimal dual. Additional restrictions from those two requirements would be needed to sharpen the abstract count.

[KnotCount.lean](KnotCount.lean) checks consecutive-sample uniqueness over a field by eliminating one frequency at a time, uniqueness after shifting, proportionality of translated blocks and four counting implications. It does not formalize analytic localization, the extremal inputs or the passage to a periodic average.

### Numerical check and a possible pattern

Run **python3 -W error -B drift_knots.py** with NumPy 2.2.5 and the [main witness](drift-witness.txt.gz). The [script](drift_knots.py) checks the model against a sampled Fourier transform including aliasing, enumerates binary cyclic supports through period 17 for the two spacing tests, and examines the original optimizing grid witness. This check caught a factor of two in a preliminary model. The coefficient $1/3$ and the formulas above are the corrected ones. They give a maximum absolute high-mode discrepancy of about $2.4\cdot10^{-12}$ on $13\cdot65536$ sample points.

The 131072-node witness suggests a reason to take the regularity question seriously. Let $d$ be the gap in nodes from the last positive node to the half-circle, here $d=3030$. For step lengths 8, 64 and 256 nodes compute the difference between the two secant slopes at each node, excluding stencils that cross zero. Greedily take twelve peaks of largest absolute difference at separation greater than twice the step. Their sorted positions agree to within one node across the three step sizes. At step 64 all are within five nodes of an even multiple of $d$ from one endpoint or the other. The first few from zero are 6059, 12118 and 18177. The last three are 50388, 56447 and 62506. This pattern suggests looking at multiples of the terminal angle folded back into $[0,\pi]$. Agreement across step sizes on one grid is **not** convergence across grids, and these calculations do not certify any derivative jump.
