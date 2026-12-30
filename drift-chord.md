# A sharp chord problem and an exact phase transition for directed networks

**What this resolves.** The [graph theorem](drift-graph.md) gives a family of sharp skew bounds indexed by the vector chromatic number $t$. Here we solve its circle problem exactly from $t=2$ up to a threshold **strictly between 4 and 5**. Each of these parameters has a unique positive-score maximizing law. The law lives on finitely many angles for one dense set of parameters, and on countably infinitely many angles for another. There is an explicit test for which case holds. Beyond the threshold this particular construction provably fails. The universal limit $\Gamma$ still needs a different analysis.

The main step is an independent extremal problem. Fix the probability of taking no step around a circle, and require every cosine moment to be nonnegative. How large can the mean chord of a step be? The solution links the periodic Turán problem, circular graph theta numbers and exponential bases from irrational rotations. This note gives a proposed hand proof. The classical ingredients are cited below. Priority for the synthesis and its consequences is unresolved.

## 1. Statement

Use $\mathbb T=\mathbb R/\mathbb Z$ with normalized length, distance $|x|_{\mathbb T}$ to zero, and characters $e^{2\pi i jx}$. Put $f(x)=|\sin\pi x|$, half the chord on the unit circle. For $0<a\le1/2$ let
$$
 Y(a)=\max\left\{\int f\,d\nu:\quad
 \nu\ \text{an even probability},\quad \nu(\{0\})\ge a,\quad
 \widehat \nu(j)\ge0 \text{ for all } j\in\mathbb Z\right\}. \tag{1}
$$
Evenness only selects the symmetric representative of data specified by cosine moments.

**Chord theorem.** There is a continuous strictly increasing bijection $\alpha\mapsto a(\alpha)$ from $(0,1/2]$ to $(0,1/2]$. It is the classical periodic Turán constant, defined below. For every $a=a(\alpha)$ the optimizer in (1) is unique. Its atom at zero is exactly $a$. The rest is supported in $[\alpha,1-\alpha]$. The following formulas compute it.

* **Rational $\alpha=k/n$ in lowest terms.** Put $s_j=L(\cos(2\pi j/n))$, periodically in $j$, where
$$
 L(X)=\prod_{l=1}^{k-1}
 \frac{X-\cos(2\pi\lfloor ln/k\rfloor/n)}
 {1-\cos(2\pi\lfloor ln/k\rfloor/n)} .
$$
Then $a^{-1}=\sum_{j=0}^{n-1}s_j$ and $\nu=a\sum_{j=0}^{n-1}s_j\delta_{j\alpha}$. Use the empty product one when $k=1$.
* **Irrational $\alpha$.** For $j\in\mathbb Z$ put
$$
 s_j=\prod_{l\ge1}
 \left(1-\frac{j^2}{\lfloor l/\alpha\rfloor^2}\right)
 \left(1-\frac{j^2}{\lceil l/\alpha\rceil^2}\right).
$$
Then $a^{-1}=\sum_{j\in\mathbb Z}s_j$ and $\nu=a\sum_{j\in\mathbb Z}s_j\delta_{j\alpha}$. The summands are nonnegative. The positive atoms away from zero are dense in the entire far arc $[\alpha,1-\alpha]$.

In both formulas integrate $f$ against the displayed probability to get $Y(a)$. In the rational case $1/a$ is the vector chromatic number of the circular complete graph with edges at cyclic distances at least $k$ on $n$ vertices.

**Network theorem.** Write $a=1/t$, $M=1-a$. There is a unique $t_*\in(4,5)$ satisfying
$$
 (1-1/t_*)^2+Y(1/t_*)^2=1 .
$$
For $2\le t\le t_*$ the sharp graph bound $\gamma(M)$ equals $Y(a)$. The unique circle maximizer with positive score places mass $a$ at angle zero and puts the remaining chord mass at angles $\pi x$ for $0<x<1$. For $t>t_*$ finite, $\gamma(M)<Y(a)$.

In the solved range a finite optimal matrix exists for a fixed type graph of parameter $t$, with either denominator and arbitrary type sizes, **if and only if** its associated $\alpha$ is rational. This assertion concerns the sign and positivity class of the graph theorem. For the circular complete template itself there is also a finite balanced optimum. We make no general claim about exact balance for other templates with the same $t$.

The [transition parameter proof](drift-crossing.md) shows that the particular $\alpha_*$ at $t_*$ is irrational. Thus the optimal law at the threshold has infinitely many atoms.

## 2. A complementary pair at rational parameters

We construct a continuous even function $H$ and a probability $\nu$ satisfying
$$
\begin{gathered}
 H\ge0,\quad \int H=1,\quad \widehat H(j)\ge0,\quad H(0)=1/a,\quad
 H(x)=0\ \text{if } |x|_{\mathbb T}\ge\alpha,\\
 \widehat\nu(j)\ge0,\quad \nu(\{0\})=a,\quad
 \operatorname{supp}\nu\subset\{0\}\cup[\alpha,1-\alpha].
\end{gathered} \tag{2}
$$
Such a pair automatically satisfies $\widehat H(j)\widehat\nu(j)=0$ for every $j\ne0$, by computing $\int H\,d\nu=1$ in Fourier coordinates. The Fourier series of a continuous function with nonnegative coefficients converges absolutely by Fejér summation at zero. We will also have the precise condition
$$
 \widehat H(j)>0\quad\Longleftrightarrow\quad
 j=0\text{ or }|j\alpha|_{\mathbb T}\ge\alpha. \tag{3}
$$

For $\alpha=k/n$ take $L$ from Section 1. The nontrivial classical input is [Bachoc, Pêcher and Thiéry, Lemmas 3.3–3.5](https://arxiv.org/pdf/1103.0444#page=7). Their result gives **nonnegative Chebyshev coefficients** of $L$, including the constant. Write $L(\cos 2\pi x)=\sum_{|l|<k} h_l e^{2\pi i lx}$. Thus $h_l=h_{-l}\ge0$ and $\sum h_l=1$. The sampled values $s_j$ are nonnegative by the same paper's consecutive-root argument. More precisely, the nonzero residues giving zeros are exactly those with $0<|jk|_n<k$, where $|\cdot|_n$ is cyclic distance in integers. Indeed the floors and their negatives give these residues by multiplication by $k$, using coprimality. When $k=1$ this follows directly.

Interpolate the samples $n h_l$ on the $n$-grid linearly, interpreting out-of-support weights as zero. The resulting $H$ has integral one and
$$
 \widehat H(j)=s_j\left(\frac{\sin(\pi j/n)}{\pi j/n}\right)^2
$$
with the continuous convention at zero. This follows by integrating the periodic triangular hat. It proves (3). Also $H(0)=n h_0=\sum_{j\bmod n}s_j$. The proposed probability has transform $\widehat\nu(j)=a n h_{jk\bmod n}=a H(j\alpha)$, so (2) holds.

To identify the graph parameter directly, the circulant matrix with rows given by the grid law $\nu$ is feasible for [the graph SDP](drift-graph.md) after dividing by $na$, and the objective is $1/a$. In the other direction the circulant matrix with entries $H((i-j)/n)-1$ is positive semidefinite by the Fourier expansion after deleting its constant term. Its diagonal is $1/a-1$ and its entries on every allowed edge are $-1$. This is a feasible vector coloring. These two witnesses prove equality.

## 3. Passing to every real parameter

Approximate any $\alpha\in(0,1/2]$ by rationals $\alpha_i$. The numbers $1/a_i=H_i(0)$ are bounded. Indeed the unit-height tent of width $2\alpha_i$ has nonnegative Fourier coefficients, integral $\alpha_i$ and integral $a_i$ against $\nu_i$, so $a_i\ge\alpha_i$. Pass to a subsequence with $a_i\to a$, the measures $H_i\,dx$ and $\nu_i$ converging weakly. The limit of the first has nonnegative Fourier coefficients summing to at most $1/a$ by Fatou. Thus it has a continuous nonnegative density $H$. This density vanishes outside the near arc, including its boundary by continuity when $\alpha<1/2$. For the endpoint $\alpha=1/2$, the only possible far point is $1/2$. Nonnegativity of the first cosine moment of $\nu_i$ and the shrinking far arc force $a_i\to1/2$, since $a_i\le1/2$ by the rational comparison below. At this endpoint simply use the rational pair.

For interior $\alpha$, the fixed gap near zero ensures the limiting $\nu$ has precisely mass $a$ there. Its Fourier coefficients are nonnegative and its remaining support lies in the far arc. Now $1\le\int H\,d\nu=aH(0)\le1$. This proves (2). The value of $a$ is independent of subsequence or choice of pair. Indeed for any two pairs with $\alpha_1\le\alpha_2$,
$$
 1\le\int H_1\,d\nu_2=a_2/a_1 .
$$
In particular this compares any rational with the rational endpoint, and proves monotonicity and continuity of the extension by squeezing between rationals. Since $H$ integrates to one and has height at most $1/a$ on an arc of length $2\alpha$, $a\le2\alpha$. Strict increase follows by placing two rational parameters of distinct prime denominators $n_1,n_2$ strictly inside any parameter interval. In the comparison just given choose a multiple of $n_2$ congruent to one modulo $n_1$. Its $\nu_2$ Fourier coefficient equals one and its $H_1$ coefficient is strictly positive by (3), giving strict inequality.

This identifies $a(\alpha)$ as the periodic Turán constant. It is the largest mean of a continuous function with nonnegative Fourier coefficients, normalized to value one at zero and vanishing for $|x|_{\mathbb T}\ge\alpha$. Test any such function against $\nu$ for the upper bound, and take $aH$ for equality. See [Gorbachev and Manoshina, Theorem 2](https://arxiv.org/pdf/math/0211291#page=2) for the classical rational-grid reduction. We use the construction as a tool and claim no priority for that constant.

For irrational $\alpha$, take denominators tending to infinity. Pair the factors for $l$ and $k_i-l$ in the rational formula. The two positive distances to zero used in the factors are $\lfloor l/\alpha_i\rfloor,\lceil l/\alpha_i\rceil$ for $l<k_i/2$. For each fixed frequency $j$ and distance $m$ the factor is
$$
 1-\frac{\sin^2(\pi j/n_i)}{\sin^2(\pi m/n_i)} .
$$
Its deviation from one is bounded by $C j^2/l^2$, uniformly in the tail, using cyclic distance at least $l$ and the linear lower bound for sine. The unpaired middle factor, if present, tends to one. The hat factor also tends to one. For each fixed $l$ the floor and ceiling stabilize by irrationality. This gives exactly the infinite product $s_j=\widehat H(j)$ in Section 1. Its only zeros for positive integer $j$ occur when $j$ equals a floor or ceiling in the formula, equivalently $0<|j\alpha|_{\mathbb T}<\alpha$. This proves (3). Since the sums of Fourier coefficients converge to $H(0)$, coefficient convergence is in $\ell_1$, hence $H_i\to H$ uniformly. Passing to the limit gives $\widehat\nu(j)=aH(j\alpha)$. Fourier expansion then gives the claimed atomic series, with the sign immaterial by evenness. Density of the irrational orbit proves the support assertion.

## 4. The chord majorant and its equality set

The Fourier coefficients of $f$ are strictly negative off zero, by direct integration. Consequently for any feasible $\mu$ in (1),
$$
 \int (H*f)\,d\mu\le\int f ,
$$
with equality for $\nu$ by (2). Define $C=\int H(u)\cos(\pi u)\,du>0$ using representatives $-1/2\le u\le1/2$, and $D=(H*f)(0)>0$. For $0\le x\le1$, replacing $|\sin(\pi(x-u))|$ by the signed sine gives
$$
 (H*f)(x)\ge C f(x).
$$
Equality holds on $[\alpha,1-\alpha]$. For $0<x<\alpha$ it is strict because $H$ has positive mass at some $u>x$. Otherwise the same $H$ would be feasible for a smaller Turán interval with unchanged mean after normalization, contradicting strict increase. Reflection gives strictness on the other side. Hence
$$
 C\int f\,d\mu+aD\le \int (H*f)\,d\mu\le\int f .
$$
The proposed $\nu$ attains both bounds. Equality forces mass exactly $a$ at zero, no other mass outside the far arc, and $\widehat\mu(j)=0$ whenever $|j\alpha|_{\mathbb T}\ge\alpha$.

## 5. Why those Fourier zeros determine the measure

We give a uniqueness statement also applying to measures without reflection symmetry if the full complex coefficients vanish at the indicated frequencies. Subtract two candidate measures. The difference $\sigma$ is a finite signed measure on $[\alpha,1-\alpha]$ with those zeros.

For rational $\alpha=k/n$, the zeros are a union of $n-2k+1$ residue classes modulo $n$. Decompose the interval into translates of $[0,1/n)$ with indices $l=k,\ldots,n-k$, retaining only the left endpoint in the last piece. Pull the pieces back to measures $\sigma_l$ on $[0,1/n)$. For every zero residue $r$ the Fourier equations at $r+mn$, $m\in\mathbb Z$, force $\sum_l e^{-2\pi i r l/n}\sigma_l=0$, by uniqueness on the smaller circle after removing the common modulation. This is a square Vandermonde system since $l$ is consecutive. Thus all pieces vanish.

For irrational $\alpha$, use [Kozma and Lev, Theorem 1](https://arxiv.org/pdf/1009.2188#page=3). Their frequencies $\{j:\{j\alpha\}\in[\alpha,1-\alpha)\}$ form a Riesz basis of exponentials on the far interval, since both interval lengths are $1-2\alpha\in\mathbb Z+\alpha\mathbb Z$. We also have the extra zero at $j_0=-1$ from the omitted endpoint. Modulate $\sigma$ by $e^{-2\pi i j_0 x}$ so it has total mass zero. Its cumulative integral on the real line is a bounded function supported on the far interval. Distributional differentiation shows its Fourier transform vanishes at every shifted basis frequency $j-j_0$, because none is zero. By completeness of the modulated basis this function is zero in $L^2$. Its derivative is the zero measure, as desired.

## 6. Returning to the disk constraints

Take any feasible probability $\rho$ of [the graph problem](drift-graph.md) in angles $\theta$ modulo $2\pi$. Thus $\rho(\{0\})\ge a$ and $|1-\widehat\rho(j)|\le1$ at every positive integer. Send $\theta$ to $x=\theta/\pi\bmod 1$, then average with the reflection in zero. The resulting even probability has nonnegative Fourier coefficients by the even disk tests, and at least mass $a$ at zero. Therefore
$$
 \int\sin\theta\,d\rho\le\int|\sin\theta|\,d\rho\le Y(a).
$$
Equality forces the upper semicircle, exactly mass $a$ at zero and no mass at $\pi$. At each zero frequency in Section 5 the even disk now has real part one, so its imaginary part vanishes as well. Thus the original doubled law, before symmetrization, satisfies the complex zero conditions and the same support constraint. By Section 5 it equals $\nu$. This forces precisely the lift in Section 1.

Test this lift. Even disks pass by reality and nonnegativity of the coefficients of $\nu$. Odd disks have real part $M$ by pairing $x$ with $1-x$ away from zero. At any odd order $j$ the modulus of their imaginary part is at most
$$
 \int |\sin(\pi jx)|\,d\nu(x)\le Y(a).
$$
Indeed multiplication by $j$ preserves the constraints in (1). The first order attains this bound. This proves the exact test $M^2+Y(a)^2\le1$. If it fails, compactness of the disk problem and the forced lift prove strict inequality of optima.

The value $Y(a)$ is nonincreasing and concave in $a$ by nesting and mixing. Thus it is continuous in the interior. At $a=1/n$ the uniform grid has $Y=\cot(\pi/(2n))/n$. The threshold expression is strictly increasing with $t$. At $t=4$ it equals $(9+(1+\sqrt2)^2)/16<1$, and at $t=5$ it equals $(16+5+2\sqrt5)/25>1$. This proves the unique crossing.

For irrational $\alpha$ in this regime, every finite network gives a finite phase law in the reduction, excluding attainment. For rational $\alpha$, all lifted angles are on the $2n$-grid. Apply [the tensor realization](drift-graph.md) with $d=m=M$, no rounding, and the lift with the zero atom removed and the rest divided by $M$. This gives finite exact attainment for each template of the given parameter. For the circular complete template itself there is a simpler balanced example. Use the circulant $B=I-P$ on $2n$ sites with $P$ given by the full lift. Reducing the sites modulo $n$ gives an allowed coloring by the support gap. Its eigenvalues satisfy all disks and the first gives the desired skew value.

## 7. A further consequence

The signed-sine comparison also applies to the even periodic function $f_\lambda(x)=\cos(\lambda(x-1/2))$ for $0\le x\le1$, with $0<\lambda\le\pi$. It has strictly negative Fourier coefficients off zero, by integrating the cosine against each character. Wrapping a negative argument $x-u$ to the unit interval adds $2\sin(\lambda/2)\sin(\lambda(u-x))>0$ when $0<u-x\le1/2$. The other endpoint is symmetric. The convolution therefore majorizes $C_\lambda f_\lambda$ where $C_\lambda=\int H(u)\cos(\lambda u)\,du>0$ in centered coordinates. At zero its excess is strictly positive and the identical argument gives the same unique optimizer for every $\lambda$ in this range. This includes the chord at $\lambda=\pi$.

## 8. Scope and open questions

The [irrationality of $\alpha_*$](drift-crossing.md) leaves open whether a finite template can have parameter $t_*$. The first-order disk obstructs the chord lift beyond $t_*$. The correct optimizer in the intermediate range $t_*<t<\infty$ remains open here. The uniqueness statement for the unrestricted problem at $t=\infty$ uses a separate argument in [the stability note](drift-unique.md). The present proof does not provide a closed form for that law. Priority for these results requires further literature review, including the periodic Turán and Delsarte literature.

[Chord.lean](Chord.lean) checks the sine comparison, its strict sign on the interior crossing, a finite convolution and linear programming bound with equality conditions, two disk implications and the scalar slope comparison and jump identities. The transfer from rational to irrational parameters and the Riesz basis argument remain hand proofs. [chord_test.py](chord_test.py) compares the formula with a separate graph linear program and a chord program on a grid refined by 24 for all 51 reduced fractions with denominator at most 18 in the stated interval. The largest observed absolute difference of chord values was below $5\cdot10^{-12}$ using NumPy 2.2.5 and SciPy 1.15.3. The finite computations are diagnostics only.

## 9. Dense corners in the best value

There is a second use of the rational formula. The value $Y(a)$ is strictly concave, and it has a corner at **every** $a=a(k/n)$ in the interior. This is a statement about one-sided derivatives. The set of these points is dense by continuity and strict increase of $a(\alpha)$.

To prove this fix the rational near weights $h_l$ of Section 2. Write $K_n(x)=n^{-1}|\sum_{j=0}^{n-1}e^{2\pi i jx}|^2$. The polynomial
$$
 Q(x)=\sum_l h_l K_n(x-l/n)
$$
is nonnegative and vanishes at every far grid point. Its constant coefficient is one and its value at zero is $n h_0=1/a$. Its other Fourier coefficients are $(1-|j|/n)s_j$ for $0<|j|<n$, zero otherwise. Thus for sufficiently small $\epsilon>0$ the function $H*f+\epsilon Q$ still has nonpositive Fourier coefficients off zero, since there are only finitely many altered modes and any strictly positive coefficient of $Q$ occurs where $H*f$ has strictly negative coefficient.

For any constraint value $b\in(0,1/2]$, testing this modified function against an optimal law at $b$ gives
$$
 C Y(b)+b(D+\epsilon/a)\le \int f+\epsilon .
$$
Equality holds when $b=a$, both with $\epsilon=0$ and with the chosen positive $\epsilon$. These are two distinct supporting slopes, proving a corner. A concave function which has a corner in every open subinterval can have no linear segment. This proves strict concavity. Section 10 determines differentiability at every other interior point. The conclusion transfers to $\gamma(M)$ on the chord regime by $a=1-M$.

## 10. The entire curvature is accounted for by those corners

In fact the preceding list of corners is exact. The distributional second derivative has no continuous part. This gives another way to recover the full value function.

Write $F_0=2/\pi$ for the mean chord in our normalization. At parameter $\alpha$ the convolution proof gives the supporting slope $p=-D/C$ with
$$
 Y(a)-ap=F_0/C.
$$
For rational parameters the ordinary, real-frequency transform of the centered linear interpolant at frequency $1/2$ gives
$$
 C=L(\cos(\pi/n))\left(\frac{\sin(\pi/(2n))}{\pi/(2n)}\right)^2 .
$$
Here no occupied hat wraps past the boundary of $[-1/2,1/2]$. At irrational $\alpha$ the uniform limit argument of Section 3 applies to this real-frequency integral. With $g(m)=1-1/(4m^2)$ it yields
$$
 C(\alpha)=\prod_{l\ge1}g(\lfloor l/\alpha\rfloor)\,g(\lceil l/\alpha\rceil).
$$
The product is bounded away from zero since both arguments are at least $2l$.

At irrational $\alpha$ the log product is continuous along irrationals by uniform convergence. At rational $\beta=k/n$ approach through irrationals from the left and right, obtaining limits $C_-(\beta)$ and $C_+(\beta)$. Only $l$ divisible by $k$ changes its pair of indices across this point. Thus
$$
 \frac{C_-(\beta)}{C_+(\beta)}
 =\prod_{r\ge1}\frac{g(rn+1)}{g(rn-1)}>1 .
$$
These are limits of interpolants along irrational parameters. They need not equal the interpolant at the rational point.

For a concave function, limits of any supporting slopes from strictly below or above are the corresponding one-sided derivatives, by bounding between secants. Continuity and strict increase of $a(\alpha)$ allow the approach through irrational parameters on either side. Thus $Y$ is differentiable at every irrational parameter and its downward slope jump at $\beta=k/n\in(0,1/2)$ is
$$
 J_\beta=\frac{F_0}{a(\beta)}
 \left(\frac1{C_+(\beta)}-\frac1{C_-(\beta)}\right)>0.
$$

To see why there is no other curvature, take right limits and regard the product as a function of $a$ via the increasing inverse $\alpha(a)$. Each summand of $-\log C$ is an increasing step function on compact interior intervals, with variation bounded by $-2\log g(2l)$ for the $l$th pair. These bounds are summable. The associated Stieltjes measure is therefore the sum of the atomic measures of the steps. Exponentiating gives another purely atomic derivative measure, since the exponential is Lipschitz on the bounded range and the increments of the composed function are dominated by a constant times those of $-\log C$.

Use the right derivative $p=Y'_+$ and the right-continuous product for $C$. The Stieltjes product rule and local absolute continuity of $Y$ give
$$
 d(F_0/C)=d(Y-ap)=-a\,dp .
$$
It follows that $-Y''=\sum_\beta J_\beta\delta_{a(\beta)}$ in the interior. Finally $Y(0+)=F_0$ by uniform finite grids and the nonpositive Fourier coefficients of $f$. Also $D\le\pi\alpha$ by the near support, so $Y'(0+)=0$. Integrating gives
$$
 Y(a)=F_0-\sum_{\substack{\beta\in\mathbb Q\\0<\beta<1/2}}
 J_\beta\,(a-a(\beta))_+ .
$$
The identity extends to the endpoint by continuity. Indeed the convolution slopes stay bounded, and $Y(a)\le1-a$ with the endpoint value attained by the two-point law. In particular a strictly concave function here has zero ordinary second derivative almost everywhere. The real-frequency transform and the complementary pair give the result independently of grid experiments.

### Numerical check of the slope series

For $\beta=k/n$ write $C_0$ for the transform of the rational interpolant. The one-sided limits can be computed without a long product using
$$
 C_\pm=C_0\,\frac{P_n(\mp1)}{P_n(0)},\qquad
 P_n(s)=\prod_{r=1}^\infty g(rn+s)
 =\frac{\Gamma_{\rm E}(1+s/n)^2}
 {\Gamma_{\rm E}(1+(s-1/2)/n)\Gamma_{\rm E}(1+(s+1/2)/n)} ,
$$
where $\Gamma_{\rm E}$ denotes Euler's gamma function. To verify the first identity, evaluate the infinite floor and ceiling product at the rational point, counting both equal entries at multiples of $k$. Those entries give $P_n(0)^2=\operatorname{sinc}^2(\pi/(2n))$, using $\operatorname{sinc}(x)=\sin(x)/x$. The other indices pair each residue $u=\lfloor ln/k\rfloor$ for $1\le l<k$ with its negative, through all translates by $n$. Euler's sine product gives
$$
 \prod_{m\in\mathbb Z}\left(1-\frac{1}{4(u+mn)^2}\right)
 =1-\frac{\sin^2(\pi/(2n))}{\sin^2(\pi u/n)}.
$$
This reproduces $C_0$. Approaching from either side changes just one of the two repeated factors at each multiple of $n$. The gamma expression follows from the product for the gamma function.

[The independent series test](chord_curvature.py) sums the positive jumps through denominator 160 at six parameters. The resulting overestimates of $Y$ fall from $0.017$–$0.062$ at cutoff 10 to $0.0027$–$0.0080$ at cutoff 160. The series converges slowly. These floating-point values are a check of signs and normalizations.
