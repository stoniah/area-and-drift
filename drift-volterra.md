# A fourth-order test for the optimal network law

The [sharp directed-network bound](drift-proof.md) has a unique optimizing distribution of angles. Does it have a simple density, for instance a single smooth function stopped at some angle? Even allowing gaps in the support, the density has **at least five interior points with no three-times continuously differentiable neighborhood**. In fact the third derivative cannot even be locally square integrable there in the weak sense. The [previous argument](drift-roughness.md) gave no explicit upper limit on the number of derivatives needed to detect a failure.

There is an alternative of independent interest. Either the unused Fourier constraints have infinite second moment in the sense below, or the boundary shared with the dual slack supports a nonzero atomless positive measure. In particular any countable shared boundary forces divergence of the second moment. This still leaves open whether the angle density has a visible change of slope.

## 1. Statement

Use $dm=dt/(2\pi)$ on the circle, the optimal law $\mu=f\,dm$ on $[0,T]$, the even function $b=f+\check f=2g$ with its continuous representative, and
$$
 p=b-f*\check f,\qquad P(n)=1-|1-\widehat\mu(n)|^2=\widehat p(n)\ge0 .
$$
Here $P(n)$ measures the slack in disk constraint $n$. Fix any optimal summable dual and let $E$ be its even nonnegative slack. Put
$$
 Z=\overline{\{b>0\}}\cap\overline{\{E>0\}},\qquad
 Q(x)=\int E(t)b(t+x)\,dm(t),\qquad R=\sum_{n\in\mathbb Z}n^2P(n).
$$

**Proposed theorem.** Exactly one of the following holds.

* $R=\infty$. At least five interior points of $(0,T)$ lack a neighborhood on which a localization of $f$ by a smooth cutoff equal to one there has Fourier coefficients absolutely summable with weight $(1+|n|)^2$. If the set of failures in $(0,T]$ is finite, at least six positive failures are rational multiples of $\pi$, including one in $Z$.
* $R<\infty$. Then $b$ is $C^2$ away from zero,
  $$
  Q^{(4)}(0)\ge .008R>0,\qquad \sum_n n^4P(n)=\infty .
  $$
  There is an atomless positive measure on $Z$ of mass $Q^{(4)}(0)$. At almost every point for this measure, $b''$ has no neighborhood where it is Hölder of any exponent above $1/2$. In particular uncountably many interior points of $(0,T)$ fail to have a $C^{2,\alpha}$ neighborhood for any $\alpha>1/2$.

In the second case we will also exclude local Sobolev $H^3$ almost everywhere for the measure. In the first case $H^3$ on a neighborhood suffices for the stated weighted Fourier property by smooth cutoff, Parseval and Cauchy–Schwarz with $\sum (1+|n|)^{-2}<\infty$. In both cases the stated third-derivative conclusion follows. Near $T$ continue the density by zero. A smooth localization means multiplication by a smooth cutoff, with no smoothness assumed of the product.

## 2. A tighter residue bound

Here are the inputs from [the parity argument](drift-parity.md), [the residue calculation](drift-residues.md) and [the overlap formula](drift-roughness.md). The function $E$ is supported within angular distance $\rho<.09\pi$ of $\pi$, and $E b=0$. In the local variable $y=t-\pi$, the distribution $E''+J\delta_\pi$ has real-line Fourier transform $F$ of exponential type at most $\rho$, bounded on the real axis. The point mass has unit mass in the pairing convention. With the notation of the residue calculation,
$$
 \lambda_n=\beta_n+(-1)^n F(n)\ge0,\quad
 \lambda_n P(n)=0,\quad \beta_n=C+\widehat r(n),\quad F(0)=J>0 .
$$
We sharpen the earlier bounds to
$$
 \|F\|_{\infty,\mathbb R}<.5,\qquad \beta_n>.13\quad(n\ge1). \tag{1}
$$

The [rational checker](drift_volterra.py) imports the [earlier one](drift_residues.py). We include the details since the margin in the proof is small. Put $B_2=1.05,B_4=.88,B_6=.86,B_j=.90$ for $j\ge8$, and $s=\max(1,\sup_{j=2,4,6\ \text{or}\ j\ge8}\lambda_j/B_j)$. Use $\lambda_1\le.246$ and $\lambda_3=\lambda_5=\lambda_7=0$. As before, $d_{jn}=2j/[\pi(j^2-n^2)]$ for opposite parity and zero otherwise. For $n>0$,
$$
 \beta_n=C+|d_{1n}|+\sum_{j\ge1}2\lambda_j (b_j/u_j)d_{jn}.
$$
The indexed $b_j$ are the sine moments of the law. They differ from the function $b$.

For $2\le j\le33$ with real integer witness component $x_j>10^{11}$, the exact direction differs in Euclidean norm from the normalized witness vector by at most
$$
 \sqrt{6\cdot10^{10}/x_j}+5j^2/131072^2 .
$$
This is the [finite interpolation estimate](drift-parity.md), using $x_j/10^{20}$ as a lower bound for the dual length. These rows have positive sine moment, checked by the lower direction bound. Use the resulting upper bounds for $b_j/u_j$, also using $.634/.773$ at row one. For the unmeasured rows with possibly nonzero multiplier use the positive central part $b_j^0$ from [the residue calculation, section 2](drift-residues.md), $u_j>.93$, and the error norm at most $.070$ on each parity.

Divide by $s$ for upper bounds. As in that calculation, include the central upper weights for $j>n$ and bound the residual by
$$
 \frac{2(.90)(.070)}{.93}
 \sqrt{1/4-\sum_{j\in I}d_{jn}^2}
$$
where $I$ comprises the measured rows, row one and rows 3, 5 and 7. Lower bounds after closing $s=1$ use the central weights for $j<n$ and the same residual. For $1\le n\le1536$ use rows through 3200 and add $2(.90)/(.93\cdot3200)$ to the upper bound since beyond 3200 both $b_j^0$ and $|d_{jn}|$ are bounded by $1/j$. For $n>1536$ the first 768 weights sum to less than 30. Bound their contribution by $30\cdot1536/[\pi(1536^2-768^2)]$ and the remainder using Cauchy–Schwarz by $.90(1/\sqrt{768}+.070)/.93$.

The output gives $\beta_n/s<.479$ except at $n=2$ and $\beta_n/s+.5<B_n$ on each capped row, with uniform strict slack on the infinite tail. For the absolute supremum of $F$, near a positive maximum take the nearest odd integer, near a negative minimum the nearest even integer. The real Bernstein estimate as in [the parity proof](drift-parity.md) gives a sample of the same sign of magnitude at least $(\cos\rho-o(1))\|F\|_\infty$. A negative extremizing sequence cannot have $|x|\le3$ since $F(0)>0$, $|F'|\le\rho\|F\|_\infty$ and $3\rho<1$. Thus the negative case avoids orders zero and two. Using $\lambda_n\ge0$ gives $\|F\|_\infty\le .479s/.959<.5s$ and hence $s=1$ by the caps.

The lower calculation gives $\beta_n>.13$ except for the preliminary $\beta_7>.112$. If $\beta_7\le.13$, then $F(7)=\beta_7$ and $\lambda_6=\beta_6+F(6)<.350+.13+.142=.622$ by the derivative bound. Replacing the cap at row six improves the seventh lower estimate by at least $2(.86-.622)(.18)(.29)$, which suffices. This proves (1).

## 3. The bound at the seam

Suppose $R<\infty$. Then $p''$ has an absolutely convergent Fourier series of norm $R$. By [renewal](drift-roughness.md), $b$ is $C^2$ off zero with locally absolutely summable second derivative coefficients. We may differentiate the overlap twice on $b$ and twice on $E$ as in section 5 of that proof. Since $p$ vanishes near $\pi$, the main term is
$$
 \langle E'',p''\rangle
 =-\sum_n n^2P(n)(-1)^n F(n)
 =\sum_n n^2P(n)\beta_n\ \ge .13R.
$$
It remains to show that $a=b-p$ cannot cancel that term.

Set $d=.09\pi$ and consider $t=\pi-y$ for $0\le y\le d$. With $h(v)=b(v)/(2\pi)$, the renewal equation for $b''$ is
$$
 b''(\pi-y)=p''(\pi-y)+\int_0^y h(v)b''(\pi-y+v)\,dv.
$$
Differentiation can be done with a fixed upper integration limit by extending with zero beyond $\pi$, since both functions vanish near the seam. Iteration and even reflection give on $[-d,d]$
$$
 a''(\pi-y)=\sum_{l\ge1} |y|^l
 \int_{\Delta_l} p''(\pi-(1-\textstyle\sum_i v_i)y)
                   \prod_{i=1}^l h(v_i y)\,dv,\qquad
 \Delta_l=\{v_i\ge0,\ \sum_i v_i\le1\}. \tag{2}
$$
This is ordinary integration on an interval with one endpoint fixed. The $l$-simplex has volume $1/l!$. The remainder goes to zero uniformly by the same factorial bound, using boundedness of $b''$ on this arc.

The key is a real-line Fourier representation of (2) by a finite measure of small total variation. On the interval, $|y|$ agrees with the $2d$-periodic triangle wave
$$
 d/2-\frac{4d}{\pi^2}\sum_{\substack{k\ge1\\ k\ \mathrm{odd}}}
 \frac{\cos(k\pi y/d)}{k^2}.
$$
Its absolute coefficient sum is exactly $d$. The scaled $p''$ factor costs $R$, and each scaled $h$ costs $G/\pi$ with $G=g(0)<2.411$, since the coefficients of $g$ are nonnegative. Products multiply the upper bounds on total variation, including repeated frequencies. Integration in the simplex simply averages the frequency measures, with factor $1/l!$. Formally one may push forward the products of the discrete coefficient measures and Lebesgue measure on the simplex by the addition of the scaled frequencies. Thus the series has a representing measure of total variation at most
$$
 R\sum_{l\ge1}\frac{(dG/\pi)^l}{l!}
 <.244 R . \tag{3}
$$
This step allows arbitrary real frequencies. For the pairing, multiply by a smooth cutoff inside $(-d,d)$ equal to one on a neighborhood of the distribution support. Each cut-off exponential has uniformly bounded circle Wiener norm, since the rapidly decreasing transform of the cutoff is sampled on a shifted integer lattice. This justifies integrating the pairings against the finite measure by absolute convergence. The value on each exponential is $F$ at its frequency up to a sign in the argument. Also $a''$ vanishes near $\pi$, so the seam point mass contributes zero. Consequently
$$
 |\langle E'',a''\rangle|\le .5\cdot.244 R,\qquad Q^{(4)}(0)\ge .008 R>0 .
$$
Here $P(3)>0$. If $\sum n^4P(n)$ were finite, $b$ would be $C^4$ near the support of $E$. Differentiating entirely on $b$, which vanishes on the open set $\{E>0\}$, would give zero. This proves divergence of the fourth moment.

## 4. A measure carried by the common boundary

Still assume $R<\infty$. For smooth $\phi$, apply the same four differentiations to $\int E(t)\phi(t+x)b(t+x)\,dm(t)$. The derivatives through order two vanish at zero by disjointness. The third vanishes too since the function is nonnegative on both sides when $\phi\ge0$. This suffices by linearity. Therefore
$$
 \frac{24}{x^4}b(t) E(t-x)\,dm(t)
 \ \longrightarrow\ \tau,\qquad
 \tau(\phi)=\langle E'',(\phi b)''\rangle .
$$
All pairings are localized away from zero. The masses converge by the case $\phi=1$, so positivity and smooth approximation give a weak limit as finite measures. It is supported on $Z$.

The terms involving $b,b'$ in the differentiated product pair to zero. Indeed each term vanishes on the support of $E$ and is locally $H^1$ there. For any localized $H^1$ function zero on that closed set one may cut off within distance $\epsilon$ and pass to the limit in $H^1$. To check this, use the piecewise linear cutoff changing between distances $\epsilon$ and $2\epsilon$. On each side of each complementary interval, the square of the function at distance $s$ from its nearest endpoint is at most $s$ times the integral of the squared derivative between that endpoint and the point. Integrating gives an error from differentiating the cutoff bounded in squared norm by a constant times the integral of the squared derivative within complementary strips of width $2\epsilon$. This tends to zero. The derivative vanishes almost everywhere on the closed zero set by absolute continuity. Convergence in $H^1$ implies convergence in the absolute Fourier norm. Smoothing after cutting off proves the assertion.

Hence $\tau(\phi)=\langle E'',\phi b''\rangle$. It has no atoms by [the shift averaging estimate](drift-defect.md), using the localized $b''$ zero on $Z$ in place of $g$. If $b$ were locally $H^3$, the same $H^1$ argument for $b''$ would give zero measure there. The Hölder cutoff in [the previous proof, section 5](drift-roughness.md) gives the same conclusion under local Hölder regularity of $b''$ above exponent $1/2$. Take countable subcovers of the open regularity sets. Reflection and the absence of atoms give the uncountable interior conclusion.

## 5. Counting failures when $R=\infty$

A sharper localization is useful when divergence might be very slow. Use $w(n)=(1+|n|)^2$ and $K(l)=(1+|l|)^{-5}$. On the regular open part away from zero choose countably many smooth localizers $\chi$ with $\sum_n w(n)|\widehat{\chi b}(n)|<\infty$, whose regions of value one cover that part. Use reflection on the negative half. Include all modulations of these products by integer exponentials. Take a positively weighted sum $q(n)$ of their absolute coefficient sequences with $\sum w q<\infty$, for example weighting the $j$-th by $2^{-j}$ divided by one plus its weighted norm.

There exist $|n_i|\to\infty$, $P(n_i)>0$, with
$$
 q(n_i)/P(n_i)\to0,\qquad
 \sum_l K(l) P(n_i+l)\le 2A P(n_i),\quad A=\sum_l K(l)w(l).
$$
Indeed use $w_M=\min(w,M)$ and $S_M=\sum w_M P\to\infty$. The shifted sum on the left has $w_M$-sum at most $AS_M$ by $w_M(n)\le w_M(n+l)w(l)$. Hence the rows satisfying the second bound carry at least half the $w_M P$ mass. Exclude any fixed finite set and those with $q>\epsilon P$, together of uniformly bounded mass for fixed $\epsilon$. This proves the selection. One may symmetrize $q$ first and take positive $n_i$.

After passage to a subsequence, $P(n_i+l)/P(n_i)$ converges for each integer $l$ to $W(l)\ge0$ with $W(0)=1$. All ratios are bounded by $2A(1+|l|)^5$, so these are Fourier coefficients of a distributional limit of modulated and rescaled $p$. It vanishes on each regular patch. Indeed the corresponding limit for localized $b$ vanishes by construction. On each small patch away from zero, $b-p$ agrees with a periodic function of coefficients $o(1)P(n)$ by the local renewal argument in [section 4 of the previous proof](drift-roughness.md). The ratios for that function tend to zero in distributions by the polynomial bound. The neighborhood of $\pi$ is already zero for $p$.

If there are infinitely many singular points we already have the required count and do not need this step. Otherwise the distribution is supported on finitely many points. It is a finite sum of derivatives of point masses. The sequence $W$ thus has the form $\sum_x e^{-ikx}p_x(k)$ with polynomials of some maximal degree $D$. With $U$ its leading trigonometric sum, $W(k)/k^D=U(k)+o(1)$ as $k\to+\infty$. The mean square of $U$ is positive by finite Fourier orthogonality. Choose arbitrarily large positive $k$ with $W(k)\ge c k^D$ for some $c>0$. Then along these $k$, $W(k+l)/W(k)$ has a common polynomial bound and the subsequential limit is a bounded finite trigonometric sum.

The limiting sequence is nonnegative and equal to one at zero. It has only the frequencies of the possible failures and zero. The forbidden odd distances pass to both limits. So does the simultaneous dual condition of [the frequency count, sections 3–5](drift-knots.md), by translating the entire-function limits by the same integers and multiplying by their parity signs. A positive limiting entry forces the corresponding prelimit entries to be positive eventually. The argument there now gives at least thirteen rational frequencies, hence at least six positive failures in $(0,T]$. The common rational frequency argument in [the previous proof](drift-roughness.md) applies as well. In detail the translated sequences $\lambda_{n_i+l}-C$ have distributional support in $\operatorname{supp}E$ in the limit since $\widehat r(n_i+l)\to0$ and the seam point belongs to this support. Further shifts retain the support. Period averaging pairs the limiting sequence with the rational-frequency part of the primal limit to give a strictly negative mean, forcing a shared frequency. This finishes the count.

## 6. Scope and reproduction

The main new steps proposed here are the quantitative estimate for the renewal operator on a short interval and its application to the fourth derivative of the overlap, together with the weighted localization. The triangle series, absolute Fourier norm inequalities, elementary synthesis criteria and finite-support distribution description are classical. For the related synthesis background see [Shulman and Turowska, section 4](https://arxiv.org/pdf/math/0508165#page=9). The normalization and comparison to bounds for Markov generators are in [the network audit](drift-audit2.md). This argument concerns the structure of the angle law in that optimization. It does not settle general spectral synthesis, connected support or exact corner locations. A single exponent of divergence has yet to be proved without additional hypotheses. Priority remains unresolved.

Run **python3 -W error -B drift_volterra.py** with the standard library after the earlier certificate checks. In billionths the finite lower bound excluding order 7 is 134890266 and the upper bound excluding order 2 is 473344180. [VolterraTest.lean](VolterraTest.lean) checks seven pieces including the seventh-row improvement, the exponential cost, a finite pairing estimate, the final margin and a weighted index selection implication. The actual interval enumeration is in Python. Renewal, the localized Fourier representation, the limiting arguments and the full theorem are hand proofs pending independent review.
