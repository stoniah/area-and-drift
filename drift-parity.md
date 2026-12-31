# The endpoint of the maximizing arc and parity of slack Fourier tests

The height problem has one maximizing law. Which Fourier tests does it actually need? The unused tests look erratic on a finite grid. There is a reason for their spacing. Count how often **the parity changes** when reading the strictly slack tests in order. This count estimates how far the maximizing law extends around the circle. If its support is connected, the asymptotic count determines the endpoint exactly.

We also certify that the support contains the first **91 percent of the positive semicircle**. This implies that two high slack orders of opposite parity must be at least eleven apart. In fact one of every pair at odd distance up to nine must have a dual multiplier bounded below on its natural scale.

## 1. The statement

Use $dm=dt/(2\pi)$ on the circle, and the notation and results of [the structure proof](drift-structure.md) and [the uniqueness proof](drift-unique.md). Maximize $\int\sin t\,d\mu$ over probabilities satisfying
$$
 |z_j|\le1,\qquad z_j=1-\int e^{-ijt}d\mu(t)=u_j+i b_j,\qquad j=1,2,\ldots .
$$
For the maximizer the density is $2g$ on $(0,\pi)$ and zero elsewhere, with
$$
 g(t)=1+2\sum_{j\ge1} c_j\cos(jt),\qquad c_j=1-u_j\ge0,\qquad
 G=g(0)=1+2\sum_{j\ge1} c_j<2.411.
$$
Write $T=\max\operatorname{supp}\mu<\pi$ and let $L$ be the right endpoint of the initial interval in the support, the largest $l$ with $[0,l]\subset\operatorname{supp}\mu$. Let $S=\{j\ge1:|z_j|<1\}$ and write $s(N)$ for the number of changes between odd and even in the increasing list $S\cap[1,N]$. Count a change only between consecutive entries of this list.

**Theorem.** With the verified finite input in section 2,
$$
 .91\pi<L\le T<\pi,\qquad
 0<1-T/\pi\ \le\ \liminf_{N\to\infty}s(N)/N
 \ \le\ \limsup_{N\to\infty}s(N)/N\ \le\ 1-L/\pi<.09 . \tag{1}
$$
In particular there are infinitely many strict slacks of each parity. If the support is connected the frequency of changes exists and is exactly $1-T/\pi$. No connectedness assumption is used in the bounds.

For **any** optimal summable dual $a_j$ as in the linked proofs, put $\lambda_j=j^2a_j u_j/2$ for positive $j$. For any positive odd integer $d$ with $(d+2)(\pi-L)<\pi$,
$$
 \liminf_{j\to\infty}(\lambda_j+\lambda_{j+d})>0. \tag{2}
$$
This includes $d=1,3,5,7,9$. The case $d=1$ was proved by a different argument in the uniqueness proof with a smaller witness. The new spacing restriction is about sufficiently high orders. It does not assert a uniform lower bound on each individual active multiplier.

## 2. A positive interval by five scalar estimates

We use the existing [integer certificate](drift-audit2.md) at $n=131072$. The finite grid optimum is at most $.6335452519590$ and there is a feasible law of score at least $.6335452519558$. Split the continuum maximizer onto the same grid by [linear interpolation](drift-proof.md). The resulting feasible grid law has deficit relative to the certified dual objective at most
$$
 \Delta=.6335452519590-.6335452519558+5/n^2<3\cdot10^{-10}.
$$
Each moment changes by at most $5j^2/n^2$. If $v_j\ne0$ is the complex dual entry in the certificate and $z'_j$ the interpolated moment, then
$$
 \tfrac12 |v_j|\left|z'_j-\frac{v_j}{|v_j|}\right|^2\le |v_j|-\operatorname{Re}(\overline{v_j}z'_j)\le\Delta .
$$
This follows by summing the nonnegative slacks in the finite upper bound. We use only three entries. At $j=2,4,6$ their magnitudes exceed $.014$ and the imaginary parts of the unit directions are within $.0001$ of $.078,.146,.185$ respectively. Hence the true $b_j$ differ from those three centers by at most $.00045$. As $2c_j\ge b_j^2$, we have $c_2>.002$, $c_4>.010$, $c_6>.016$. Also $.2262<c_1<.2264$ by $|z_1|=1$ and the certified score interval.

The sine formula for even $k$ is
$$
 b_k=\frac{4k}{\pi}\sum_{j>0,\ j\ {\rm odd}}\frac{c_j}{k^2-j^2},\qquad
 \sum_{j>0,\ j\ {\rm odd}}c_j=G/4
$$
where the last identity uses $g(\pi)=0$. For a row $A$ supported on $k=2,4,6$ set $q_j=\sum_k A_k\,4k/(\pi(k^2-j^2))$. The following loose bounds are convenient.

| $A$ | Target $r$ | Upper bound on $q_1$ | Upper bound on $q_j$ for odd $j\ge3$ |
| --- | ---: | ---: | ---: |
| $(-1.367,.390,.084)$ | 3 | $-1.009$ | $.004+\mathbf1_{j=3}$ |
| $(-.841,-.826,.626)$ | 5 | $-.857$ | $.005+\mathbf1_{j=5}$ |

Checking up to 49 suffices since the sum of absolute contributions at 51 bounds the entire remaining tail termwise. Thus $A\cdot b=\sum q_j c_j$ gives **$c_3>.191$ and $c_5>.120$**. For example subtract the first-column contribution using $c_1>.2262$ and bound the remaining nontarget allowance by $.004(2.411/4-.2262)$ on the first row.

Finally with $x=\cos t$ and $T_j$ the Chebyshev polynomial,
$$
 g(t)=2-G+2\sum_{j\ge1}c_j(1+\cos jt)
 \ge -.411+\sum_{j=1}^6 \frac{m_j}{500}(1+T_j(x)),
 \qquad m=(226,2,191,10,120,16).
$$
The polynomial exceeds $.001$ on $[-.9604,1]$. This follows by checking its degree-six Bernstein coefficients on the five subintervals cut at $-.8,-.5,0,.5$. Since $\cos(.91\pi)>-.9604$ we get the strict interval claim. All these scalar checks are included in [drift_arc.py](drift_arc.py). The only other numerical input $G<2.411$ is from sections 2–3 of [the uniqueness proof](drift-unique.md), before its adjacent-frequency argument.

## 3. Why the parity has to change

Consider the entire function
$$
 P(z)=1-\left(1-\int e^{-izt}d\mu(t)\right)
             \left(1-\int e^{izt}d\mu(t)\right).
$$
Its type is at most $T$, since after expansion all differences of points in $[0,T]$ lie in $[-T,T]$. It is real and bounded on the real axis and $P(0)=1$. On integers $P(j)\ge0$, with strict positivity precisely at the slack orders and zero index.

We use the classical Cartwright–Levinson zero bound. A nonzero entire function of type at most $\sigma$ with at most polynomial growth on the real line has at most $(\sigma/\pi+o(1))N$ positive real zeros through $N$, with multiplicity. See the [application in Eremenko and Novikov, section 2](https://arxiv.org/pdf/math/0301060#page=6). The hypothesis on the logarithmic integral follows from the real-axis growth.

If two consecutive positive samples are $m$ integers apart then there are at least $m-1$ intervening zeros. The total real multiplicity in that interval must be even since both endpoints are positive. Thus the lower bound is $m$ for even $m$ and $m-1$ for odd $m$. Count from the sample at zero, including any final tail of zero samples. There are at least $N-s(N)-1$ positive real zeros through $N$. This proves the lower bound in (1).

Equivalently the signed measure $\sum_{j\in\mathbb Z}(-1)^jP(j)\delta_j$ has a spectral gap of radius $\pi-T$ at zero, by the support of the measure defining $P$. It is finite because $P(j)\le 2c_j$ at nonzero integers. This makes the lower bound a special case of the classical spectral gap oscillation principle, see also [Mitkovski and Poltoratski, Theorem 1.7](https://people.math.wisc.edu/~poltoratski/Determinacy.pdf#page=3). The multiplicity proof above avoids a separate sign-change theorem.

## 4. A second entire function limits the number of changes

The dual data satisfy
$$
 A(t)=\sum_{j\ge1}a_j u_j(1-\cos jt),\qquad
 B(t)=\sum_{j\ge1}a_j b_j\sin jt,\qquad
 R=A+B-\sin t\ge0 .
$$
Here $R=0$ on the support of $\mu$, $B'(0)=c_1$, $B''\in L^2$, the $\lambda_j$ are bounded, and $a_j=0$ on $S$. Extend $D(t)=\sin|t|-B(|t|)$ periodically from $[-\pi,\pi]$ and let $E=A-D$. This is $R(|t|)$, so it vanishes on $[-L,L]$. Write $\rho=\pi-L$ and $C=(1-c_1)/\pi>0$. The distributional second derivative of $D$ has a point contribution $C$ in each normalized Fourier coefficient at zero and one of the form $J(-1)^n$ from the seam at $\pi$, with $J$ real. Its ordinary part $r$ belongs to $L^2$. Consequently
$$
 \lambda_n=C+(-1)^n F(n)+\widehat r(n),\qquad
 F(z)=J-z^2\int_{-\rho}^{\rho}E(\pi+s)e^{-izs}\,\frac{ds}{2\pi}. \tag{3}
$$
Here extend $\lambda_n$ evenly and set $\lambda_0=0$. The sign and factor follow by taking the Fourier coefficients of $A''=D''+E''$. The function $F$ is real on the line, of type at most $\rho$, with at most quadratic growth there. The last term in (3) tends to zero.

At high slack samples the sign of $F(n)$ must be $(-1)^{n+1}$ because $C>0$ and $\lambda_n=0$. There are infinitely many such samples by section 3. So $F$ is not identically zero, and every change of parity in this list forces a distinct real zero of $F$ between the entries. Applying the same zero bound gives the upper estimate in (1).

## 5. Excluding two small multipliers at short odd distances

Here are details since the pointwise estimate is stronger than the zero count. First $F$ is bounded on the real line. Its integer samples are bounded by (3). It is the Fourier transform of a compactly supported distribution on $[-\rho,\rho]\subset(-\pi,\pi)$. Multiply the exponential in the transform by a smooth cutoff supported in $(-\pi,\pi)$ and equal to one on a neighborhood of the distribution support. The smooth periodic Fourier expansion then writes $F(x)$ as a sum of the samples $F(n)$ times the Fourier transform of the cutoff at $x-n$, with the normalization $1/(2\pi)$. The weights decay faster than any power, uniformly in the offset. This proves boundedness, also on any fixed horizontal strip by the same reasoning.

Suppose $\lambda_{n_i}+\lambda_{n_i+d}\to0$ with $n_i\to\infty$. The translates $(-1)^{n_i}F(n_i+z)$ have a subsequence converging locally uniformly to a real-on-real entire function $f$ bounded on the line. It has type at most $\rho$. Indeed for every $\epsilon>0$ small, take the cutoff above supported in $[-\rho-\epsilon,\rho+\epsilon]$. Integrating twice by parts bounds the translates at $x+iy$ by a constant times $(1+|y|)^2 e^{(\rho+\epsilon)|y|}$ after summing the weights. By (3),
$$
 C+(-1)^j f(j)\ge0\quad(j\in\mathbb Z),\qquad
 f(0)=-C,\quad f(d)=C .
$$
Let $M=\sup_{\mathbb R}|f|$. The sharp real Bernstein inequality gives
$$
 |\arccos(f(x)/M)-\arccos(f(y)/M)|\le\rho|x-y|. \tag{4}
$$
Near points where $f$ approaches $M$ use the nearest odd integer, within distance one, where $f\le C$. Near points where $f$ approaches $-M$ use the nearest even integer, where $f\ge-C$. At least one type of sequence exists. Hence $\arccos(C/M)\le\rho$. Applying (4) between 0 and $d$ gives $\rho d\ge\pi-2\rho$, a contradiction. This proves (2).

For completeness, (4) follows by a periodization argument. For $R>0$ replace $f(x)$ by
$$
 f_R(x)=\sum_{k\in\mathbb Z}
 \left(\frac{\sin(\pi(x/R+k))}{\pi(x/R+k)}\right)^2 f(x+kR).
$$
The weights sum to one by Parseval on a unit interval, and $f_R\to f$ locally uniformly on the real line. Each $f_R$ is bounded by $M$ and is a trigonometric polynomial of largest angular frequency at most $\rho+2\pi/R$. Indeed its Fourier coefficients are samples of the transform of $f$ times the squared sinc in physical space. The spectrum of $f$ is in $[-\rho,\rho]$ since the translates have this property and converge in tempered distributions by bounded convergence. The squared sinc adds at most $2\pi/R$ by convolution. For a real trigonometric polynomial of degree $m$ in angular coordinates, bounded by one, the arccosine has Lipschitz constant $m$. First shrink it slightly to be strictly below one in absolute value. A derivative exceeding the cosine bound at any crossing with a phase-shifted $\cos(mx)$ of matching value and derivative sign would force at least three crossings between that cosine's neighboring extrema and at least one on each other interval. This exceeds $2m$ zeros per period. The constant case is immediate. Undo the shrinkage and pass to the limit to obtain (4).

## 6. Scope and reproduction

Run **python3 -S -B drift_bluestein.py** and **python3 -S -B drift_arc.py** in this directory with the [main witness](drift-witness.txt.gz) and [relaxed witness](drift-relax.txt). The first program establishes the earlier inputs. The second uses the same dual table, checks rational sine and cosine bounds, and certifies the positive polynomial interval. These are computer-assisted hand proofs. The support may still have gaps after $.91\pi$. The asymptotic parity count is not an explicit expression for the maximizing law. No historical priority claim is made.

## 7. A shorter route to uniqueness using just one feasible example

The first pair in (2), and hence uniqueness with square-root stability, requires much less numerical input. It suffices to know $\Gamma\ge .63325$. This needs neither a computed dual nor a relaxed optimizer. Here are details to avoid assuming the first disk is active in this version.

Use the analytic bounded-density and dual argument of [the dimension proof](drift-nonattainment.md), and the lower-semicircle exclusion and even function $g$ of [the structure proof](drift-structure.md). These do not need a numerical proof that $a_1>0$. Put $c=c_1$. From $|z_1|\le1$ alone, $c\ge1-\sqrt{1-\Gamma^2}>.226$ and $c<1$. The paired translation argument gives $B'(0)=c$. If all odd dual multipliers vanished, then for small $t>0$
$$
 R(\pi-t)=A(t)-B(t)-\sin t=-2B(t)<0,
$$
since $g>0$ near zero gives $R(t)=0$ there. Thus $A(\pi)>0$ (all $u_j>0$ by absolute continuity), and the support stays away from $\pi$. The estimates $a_j=O(j^{-2})$ and $B''\in L^2$ now follow unchanged.

The positive second-difference argument in [section 2 of the uniqueness proof](drift-unique.md) needs only these facts and gives
$$
 (1-c)G/\pi\le\Gamma-\sum j^2 a_j c_j
 \le\Gamma-c^2/(2\Gamma).
$$
Use the analytic bound $\Gamma\le2/\pi$. This gives
$$
 G\le2+2c-(\pi^2/4-2)c^2/(1-c)<2+2c-.030.
$$
The sine formula gives $b_2^2\le3(2-\pi\Gamma)/2<.1261^2$. The odd-tail estimate from that proof, obtained by using $1/(j^2-4)\le1/21$ for $j\ge5$, gives
$$
 c_3\ge 5c/2-5G/64-105\pi b_2/128.
$$
On $[0,\pi/2]$ we have $g(t)\ge2-G+2c>0$. For $\pi/2\le t\le2\pi/3$, put $x=-\cos t$. Then
$$
 g(t)\ge2-G+2c(1-x)+2c_3(1+3x-4x^3).
$$
This polynomial is concave on $[0,1/2]$. At zero the preceding lower bound suffices. At $1/2$ it is at least
$$
 2-21G/16+11c-105\pi b_2/32>0,
$$
by the bounds just given and $\pi<3.14160$. Thus $L>2\pi/3$, enough for $d=1$ in section 5. The stable recovery proof in [sections 4–5 of the uniqueness note](drift-unique.md) uses exactly this pair conclusion and the shorter-than-semicircle support, with no need for a first multiplier bound.

The single input is reproduced by **python3 -S -B arc_short.py**. The [self-contained checker](arc_short.py) stores 38 positive integers for the first 38 nonzero angles of the 80-grid, with denominator 10000020 and the remaining mass at zero. It checks all 40 distinct modulus tests up to conjugation. After quadrant reduction the angle is below two. Machin's identity bounds $\pi$, and the degree-29 Taylor expansions and truncation to units of $10^{-12}$ give error below four such units in each complex root in modulus. The arithmetic proof of the lower score is finite. The analytic implication from that score is separate.

[ArcParity.lean](ArcParity.lean) checks selected polynomial, parity and separation implications. The entire-function arguments, the finite witness verifiers and their integration with the prior stability argument remain outside Lean.

A [complementary-arc argument](drift-dual-gap.md) gives another restriction on the slack set and determines the full summable dual uniquely under the same connectedness hypothesis.
