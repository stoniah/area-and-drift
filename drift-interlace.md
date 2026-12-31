# An interlacing law and a test for full contact

The [directed network extremizer](drift-proof.md) gives two entire functions. One measures the unused part of each Fourier constraint and the other measures where the dual supporting inequality is strict. If the support is a single interval, **almost every gap between successive unused Fourier orders contains exactly one additional zero, with its owner determined by parity**. There are also only finitely many nonreal zeros. Here “almost every” means all but finitely many gaps. The conclusion needs only full contact, a weaker hypothesis than connected support.

There is a converse test. The additional zeros beyond that rule have positive asymptotic density if the dual fails full contact, counting complex zeros too. The full-contact case also forbids a smooth, infinitely flat cutoff of the probability density. The support question itself remains open here.

## 1. Objects and statement

Use the [parity proof](drift-parity.md), with Fourier sign negative and normalized measure $dm=dt/(2\pi)$. Write $f$ for the maximizing probability density supported on $[0,T]$, $T<\pi$ its last support point. Let $\mu=f\,dm$ and set
$$
 p\,dm=\mu+\check\mu-\mu*\check\mu,\qquad
 P(z)=\int_{-T}^T p(t)e^{-izt}\,dm(t).
$$
The reflection is $\check\mu$. The same convolution can be taken on the line since all differences stay in $[-T,T]$. We have $p$ continuous, $p(\pm T)=0$, $P(0)=1$ and $P(n)=1-|1-\widehat\mu(n)|^2\ge0$ on integers. Its integer samples are summable. Denote by $S$ the positive orders with $P(n)>0$, called strictly slack or unused. The set is infinite by the parity proof.

Fix a summable optimal dual, and use its even slack $E(t)=R(|t|)\ge0$. This vanishes on the reflected support. Put
$$
 L_*=\max\{x:E=0\text{ on }[-x,x]\},\quad
 \rho=\pi-L_* .
$$
The positive initial interval of the support gives $L_*\ge .91\pi$. A priori contact could extend beyond the support. We prove $L_*\le T$ below. We have $E(\pi)>0$. Full contact means $E=0$ on $[-T,T]$.

With the notation of sections 4–5 of the parity proof define
$$
 F(z)=J-z^2\int_{-\rho}^{\rho}E(\pi+t)e^{-izt}\,\frac{dt}{2\pi}.
$$
The seam constant is $J$ from the Fourier coefficients of $D''$, where $D(t)=\sin|t|-B(|t|)$. Put $C=u_1/\pi>0$ and $r(t)=-\sin|t|-B''(|t|)\in L^2$. The dual identity and complementary slackness give
$$
 \lambda_n=C+(-1)^n F(n)+\widehat r(n),\qquad
 P(n)\lambda_n=0\quad(n\in\mathbb Z),
$$
including zero by $\lambda_0=0$. In particular $h_n=(C+\widehat r(n))P(n)$ is a real even summable sequence with only finitely many negative terms, and $h_n>0$ at every sufficiently large $n\in S$.

**Theorem.** Full contact is equivalent to the meromorphic identity
$$
 H(z):=-\frac{\pi P(z) F(z)}{\sin \pi z}
      =\sum_{n\in\mathbb Z}\frac{h_n}{z-n} . \tag{1}
$$
Under full contact $\sum_n h_n=0$. All but finitely many zeros of $P F$ are real. Between successive sufficiently large $m,n$ in $S$, first count one mandatory zero of $P$ at each intervening integer. There is exactly one further zero of $P F$ in that interval counted with multiplicity.

* For $n-m$ odd, the additional zero belongs to $F$.
* For $n-m$ even, the additional zero belongs to $P$. It can be a second copy of an intervening integer.

If full contact fails, the number of zeros of $P F$ in $|z|\le R$ is $(2+2(T-L_*)/\pi)R+o(R)$. This exceeds the count from the rule by a positive linear term. These assertions are about the limiting optimizer and a fixed dual. They do not extrapolate zeros of a finite grid.

## 2. Why the support lengths meet exactly

The functions $P,F$ are even and real on the real axis. Their exponential types are exactly $T,\rho$. For $P$ use
$$
 P(iy)=1+\left(\int e^{yt}\,d\mu(t)-1\right)
               \left(1-\int e^{-yt}\,d\mu(t)\right).
$$
The first integral has exponential growth rate $T$ by positivity near the last support point in the measure sense. The second tends to zero since there is no atom at zero. For $F(iy)$ the integral has positive sign after multiplication by $y^2$. Its integrand samples positive $E$ arbitrarily close to the right end $\rho$. These formulas also give the types of their product. In particular $F$ is nonzero.

The function $F$ is bounded on the real line by the localization argument in the parity proof, with $\rho$ used here in place of its original possibly larger bandwidth. In fact
$$
 |F(x+iy)|\le \|F\|_{\infty,\mathbb R} e^{\rho |y|}.
$$
For $y\ge0$ multiply by $e^{i\rho z}/(1-i\epsilon z)^3$ and apply the maximum principle on expanding upper half disks. The defining integral bounds the numerator by a quadratic polynomial in $|z|$. Then let $\epsilon\downarrow0$. Use reflection for the other half. Also
$$
 |P(iy)|=o(e^{Ty}/y)\qquad (y\to+\infty)
$$
by continuity and vanishing of $p$ at the endpoint.

Assume $L_*\ge T$. At integers $P(n)F(n)=(-1)^{n+1}h_n$. The product has type at most $\pi$ and is bounded on the line. To check critical sampling directly, subtract from it the entire function
$$
 -\sum_n h_n\frac{\sin\pi z}{\pi(z-n)} .
$$
It is absolutely locally uniformly convergent, with the removable values understood. The difference vanishes at every integer. After division by $\sin\pi z$ it is bounded outside disks of radius $1/4$ about the integers, using the exponential bounds and $\sum|h_n|<\infty$. The maximum principle fills the disks, and the quotient is constant. The numerator is even and the denominator odd, so the constant is zero. This proves (1).

Conversely if $T>L_*$, the left side in (1) at $iy$ grows with exponential rate $T-L_*>0$. The right side is bounded by $\sum |h_n|/y$, impossible. When $L_*\ge T$ the endpoint estimate gives $iyH(iy)\to0$. Bounded convergence in (1) then yields $\sum_n h_n=0$.

**A quantitative obstruction to excess contact.** The right side of (1) cannot tend to zero faster than every power on the imaginary axis. To see this put $t=y^2$ and $D_0(t)=iyH(iy)$. Then
$$
 D_0(t)=\sum_n h_n\frac{t}{t+n^2}.
$$
Suppose the first $j$ even moments $m_i=\sum h_n n^{2i}$ for $0\le i<j$ exist absolutely and vanish. By finite division,
$$
 (-1)^j t^j D_0(t)=\sum_n h_n n^{2j}\frac{t}{t+n^2} .
$$
The right side tends to $m_j$ allowing $+\infty$, since there are finitely many negative coefficients. If this limit is nonzero we have a polynomial lower bound. If it is zero, the next moment exists absolutely and we can continue. This must stop by $j=2d$, where $d$ is the number of distinct $n^2$ with negative coefficient. Indeed the polynomial $\prod_{a}(x-a)^2$ over these $d$ values has strictly positive integral against the sequence at $x=n^2$, by infinitely many positive terms. This contradicts vanishing through degree $2d$.

It follows that $L_*>T$ is impossible, since exponential decay would result. Under full contact $L_*=T$, and there exist $c>0$ and $j\le2d$ such that
$$
 |H(iy)|\ge c y^{-2j-1}
$$
for all sufficiently large $y$. In particular neither $p$ at $T$ nor $E$ at $T$ can vanish to infinite order from the nonzero side. Otherwise one defining integral, after removing its exponential growth, would decay faster than every power and the other grows at most polynomially after its own exponential is removed. The same holds for $f$ at $T$ by the formula for $P(iy)$.

## 3. Interlacing with finitely many exceptional zeros

Here is the finite-negative-index argument for (1). For $z$ off its genuine poles let $v_z=(1/(z-n))_{h_n\ne0}$ with the Hermitian form
$$
 [v,w]=\sum_{h_n\ne0} h_n v(n)\overline{w(n)}.
$$
On the weighted square-summable space with weights $|h_n|$ this form has just $d'$ negative coordinates, with $d'$ counting indices of either sign. Every nonpositive subspace has dimension at most $d'$ by projection to those coordinates. For distinct $z,\overline w$,
$$
 [v_z,v_w]=\frac{H(z)-\overline{H(w)}}{\overline w-z}.
$$
At a real nonpole $x$ the self-pairing is $-H'(x)$.

Take any finite selection of distinct upper-half-plane zeros and real zeros with $H'\ge0$. The corresponding vectors are mutually orthogonal and all have nonpositive squares. They are linearly independent since a rational function with those distinct simple poles cannot vanish at infinitely many integers unless identically zero. There are therefore only finitely many such zeros. Reflection handles the lower half-plane. Each exceptional zero has finite multiplicity.

Beyond the exceptional set, successive genuine positive poles are exactly successive members of $S$, with positive residues. Between them $H$ goes from $+\infty$ to $-\infty$ and all zeros are simple with negative derivative. There is precisely one. Multiplying back by $\sin \pi z$ restores one mandatory zero at each interior integer. At the two endpoints $F$ has signs $(-1)^{m+1}$ and $(-1)^{n+1}$ since $C+\widehat r$ is eventually positive. The mandatory integer zeros already belong to $P$. Hence a sign change forces the single additional zero to lie in $F$, and sign agreement forces it to lie in $P$. This proves the claimed rule, including coincidences with integers.

For the converse count, the Cartwright–Levinson zero theorem applied to $P F$ gives $2(T+\rho)R/\pi+o(R)$ total zeros through radius $R$, using boundedness on the real axis and the equal types above and below it. The interlacing rule with only finitely many nonreal zeros would give $2R+O(1)$, even if the last interval is incomplete. This establishes the density assertion. It does not specify whether the extra zeros are real or nonreal.

## 4. Smoothness consequences

Suppose there is full contact. Section 2 shows that $p$ is not $C^\infty$ on the whole circle. In particular its samples $P(N)$ cannot decay faster than every inverse power. The [analytic singularity proof](drift-knots.md) now works for **smooth** singularities as well. Choose $N\to\infty$ with $P(N)\ge N^{-b}$ for a fixed $b$. The same normalized packets have a denominator at least $N^{-b}/(2N+1)$. On a smooth neighborhood, localize $p$ with a fixed smooth cutoff equal to one on a smaller neighborhood. Its Fourier coefficients decay faster than every power. The binomial multiplier is exponentially small below $N/2$ and bounded above by one everywhere, so this part tends uniformly to zero after normalization. The remainder is exponentially small on a still smaller neighborhood by the physical kernel. The inclusion of the smooth singular support of $p$ in differences of that of $f$ follows by the same splitting of convolution integrals. The rest of the periodic and counting arguments is unchanged, with $L_*=T$ in the dual type bound.

Consequently $f$ fails to be $C^\infty$ in a neighborhood of at least two points strictly between zero and $T$. If $T/\pi$ is irrational it has infinitely many such interior singularities. If $f$ consists of finitely many smooth pieces admitting smooth one-sided extensions through their ends, then at $T$ some derivative has a nonzero jump by the nonflatness result. The integration-by-parts argument of section 6 of the linked proof requires only finitely many derivatives once the lowest nonzero jump order is known. Thus there are at least five internal derivative jumps at the same odd order, without the analytic extension assumption in that earlier statement. These implications hold in particular for connected support. They are conditional, since neither connectedness nor full contact has been established.

## 5. Locating actual singularities by folding the endpoint

There is more information than a count. **Assume full contact** and put $\rho=\pi-T$. For each positive integer $m$ with $m\rho<\pi/2$, fold $mT$ to its distance $s_m$ from $2\pi\mathbb Z$. Thus $s_1=T$, $s_2=2\rho$, $s_3=\pi-3\rho$, and so on. Every $s_m$ is a point where the maximizing density fails to be smooth. In particular $s_2,\ldots,s_5$ are four distinct, specified internal points by $T>.91\pi$. This assertion requires no initial piecewise regularity.

Here is a precise order statement. Define
$$
 j=\min\{l\ge1:\ \sum_{n\in\mathbb Z} n^{2l}P(n)=\infty\}.
$$
It exists by nonflatness of $p$ and Fourier differentiation. Then **$j$ is odd**, and neither $p$ nor $f$ is $C^{2j}$ on a neighborhood of any $s_m$ above. The even extension of $p$ is already understood on the circle. For $f$ use its actual one-sided representative, zero above $T$.

### A positive spectral weight and its phase

Put
$$
 V_y(t)=\sum_{n\in\mathbb Z}\frac{n^{2j}P(n)}{y^2+n^2}e^{int},\qquad y>0 .
$$
The series is absolutely convergent at each $y$. Its coefficients are nonnegative, so $|V_y(t)|\le V_y(0)$ and $y^2V_y(0)\to\infty$ by monotone convergence. Thus any fixed finite set of frequencies carries a vanishing fraction of its total weight.

Since $p$ is $C^{2j-2}$ by absolute Fourier convergence and vanishes beyond $T$, it vanishes to order $o((T-t)^{2j-2})$ from the left. The Laplace estimate used in section 2 now gives $D_0(y^2)=o(y^{-2j+2})$, where $D_0(y^2)=iyH(iy)$. Hence the even moments of $h_n$ through order $2j-2$ vanish by the successive limits there. Applying the same finite division one more time gives
$$
 iyH(iy)=(-1)^j y^{-2j+2}(C+o(1))V_y(0). \tag{2}
$$
Indeed the correction $\widehat r(n)$ tends to zero, and fixed frequencies carry negligible weight. The left side is strictly negative for large $y$ by the formulas at $iy$. Thus $j$ is odd.

On the other hand polynomial division of $n^{2j}/(y^2+n^2)$ at $t=T$ gives
$$
 V_y(T)=(-1)^j y^{2j}\int p(t)K_y(T-t)\,dm(t),
 \quad K_y(u)=\sum_n\frac{e^{inu}}{y^2+n^2}
 =\frac{\pi}{y}\sum_{l\in\mathbb Z}e^{-y|u+2\pi l|}.
$$
The omitted polynomial terms vanish since all derivatives of $p$ through order $2j-2$ vanish at $T$. The kernel identity follows by integrating the exponential on the line. The unwrapped $l=0$ term is $\pi e^{-Ty}P(iy)/y$. All other terms are exponentially smaller in relative value since $2\pi-2T>0$ and $P(iy)$ has exponential growth rate $T$. Using (1) at $iy$ and (2) therefore gives
$$
 (C+o(1))V_y(0)=(2+o(1))\,e^{-\rho y} F(iy)\,|V_y(T)| . \tag{3}
$$

### The factor two matters

We need the bound
$$
 \limsup_{y\to\infty} e^{-\rho y}F(iy)
 \le \tfrac12\limsup_{x\to+\infty}|F(x)|
 \le \frac{C}{2\cos\rho} . \tag{4}
$$
For the second inequality, any real translates escaping to infinity have locally uniformly convergent subsequences with limits of type at most $\rho$, bounded on the line by $B=\limsup_{x\to+\infty}|F(x)|$. Choose translates attaining this bound in the limit. The limit has value $B$ or $-B$ at zero. From $\lambda_n\ge0$, at the odd integers $F(n)\le C+o(1)$ and at the even integers $F(n)\ge-C-o(1)$. Choose the nearest integer of the appropriate parity, at distance at most one, passing to a limit of the offsets. The real Bernstein inequality in [the parity proof, section 5](drift-parity.md) gives $B\cos\rho\le C$. This also covers $B=0$ trivially.

For the first inequality integrate $F(z)/[(z^2+y^2)\sin(\rho z)]$ over expanding rectangles with vertical sides halfway between consecutive real sine zeros and horizontal sides at heights tending to infinity of comparable size. The exact exponential estimate in section 2 gives a vanishing contour integral for fixed positive $y$. The residues at $z=\pm iy$ and $z=n\pi/\rho$ give
$$
 F(iy)=\frac{y\sinh(\rho y)}{\rho}
        \sum_{n\in\mathbb Z}\frac{(-1)^n F(n\pi/\rho)}{y^2+(n\pi/\rho)^2}.
$$
With $F(z)=\cos(\rho z)$ the right side is the sum of the positive weights and equals $\cosh(\rho y)$. After scaling by $e^{-\rho y}$ the contribution of any finite subset tends to zero. Evenness then gives the first inequality of (4).

### Propagation and recovery of the original density

Since $j$ is odd, $V_y(T)<0$ for large $y$. Combining (3) and (4) gives
$$
 \liminf_{y\to\infty}\frac{-V_y(T)}{V_y(0)}\ge\cos\rho .
$$
Use the normalized coefficients of $V_y$ as probability weights on the integers. In the corresponding complex $L^2$ space viewed as a real Hilbert space, multiplication by $-e^{inT}$ is an isometry. The angle between the constant unit vector and its image is at most $\rho+o(1)$. The triangle inequality for angles, applied to successive images, gives
$$
 \liminf_{y\to\infty}\frac{(-1)^m V_y(s_m)}{V_y(0)}
 \ge\cos(m\rho)>0 \qquad(m\rho<\pi/2). \tag{5}
$$
This forces singularities. The kernel producing $V_y$ is $(-1)^j$ times the $2j$-th derivative of $K_y$. On any set a positive distance from zero this derivative is exponentially small up to a polynomial in $y$. For a function $C^{2j}$ near $s_m$, localize with a smooth cutoff, move all derivatives to the localized function and use $\int K_y\,dm=y^{-2}$. The result at $s_m$ would be $O(y^{-2})$, impossible in (5).

To transfer (5) to $f$, use a local renewal identity on the **line**. For $0<t<\pi$,
$$
 p(t)= f(t)-\int f(t+u)\,d\mu(u),\qquad
 f(t)=p(t)+\int_{(0,T-t]} p(t+u)\,dU(u),
 \qquad U=\sum_{l\ge1}\mu^{*l}.
$$
All convolutions defining $U$ are unwrapped, and $p$ is zero past $T$ on the line. The renewal measure restricted to $[0,T]$ is finite and absolutely continuous, since $\mu^{*l}([0,T])\le e^T(\int e^{-u}d\mu(u))^l$. Iterating the first equation gives the second, with vanishing remainder since $f$ is bounded. An integral with negative upper endpoint is interpreted as zero.

Near a fixed $s=s_m>0$ one may replace the variable range by $[0,T-s+\epsilon]$ for sufficiently small $\epsilon>0$ and use the periodic $p$ in this integral. Indeed the additional arguments are above $T$ but below $\pi$ for $|t-s|<\epsilon$, after choosing $2\epsilon<\pi-T$ and $\epsilon<s$. The resulting correction is a convolution with an integrable density. Its Fourier multiplier tends to zero, so applying the kernel producing $V_y$ to that correction gives $o(V_y(0))$ by the negligible weight of every fixed finite set. The localized equality suffices because the differentiated kernel is exponentially small away from zero. Thus the same obstruction to $C^{2j}$ holds for $f$ at $s$.

## 6. What this predicts for piecewise smooth curves

If $f$ has finitely many smooth pieces extending through their endpoints, let $k$ be its first derivative jump order away from zero. By section 4 and the [earlier integration-by-parts proof](drift-knots.md), $k$ is odd and $n^{k+1}P(n)$ is a nonzero nonnegative-in-the-limit exponential sum plus $o(1)$. Its mean is positive, since the limiting mean square is positive, the sequence is bounded and $P(n)\ge0$. Hence $k+1=2j$, so **$k\equiv1\pmod4$**. In particular a cubic leading jump is excluded.

At every specified $s_m$, the jump in the $k$-th derivative really occurs. More precisely write $[p^{(k)}]_0$ for the right minus left jump at zero. Then
$$
 [p^{(k)}]_0<0,\qquad
 (-1)^m\frac{[f^{(k)}]_{s_m}}{[p^{(k)}]_0}\ \ge\ \cos(m\rho).
$$
Indeed $p$ is piecewise smooth by splitting the convolution integrals at the finitely many breakpoints. Its derivatives through order $k-1$ are continuous by the absolute Fourier bound. Its $2j$-th distributional derivative consists of an integrable function and the indicated jumps as point masses. Convolution with $K_y$ at a fixed point picks out the mass there to leading order, with kernel peak $\pi/y$ and exponentially small tails off zero after scaling by $y$. In the normalization $dm$, a derivative jump of size $b$ contributes $b/(2\pi)$ times a unit point mass. Thus $yV_y(s)\to(-1)^j[p^{(k)}]_s/2$. The positive constant term of the high-frequency expansion just noted makes the limit at zero strictly positive. The renewal correction has no such jump by the multiplier argument of section 5. Apply (5).

These results are conditional on full contact. No assertion is made that the actual density is piecewise smooth or that $j=1$.

## 7. Background and reproduction

The sampling argument and the finite-negative-index argument specialize classical methods. See [Eremenko and Novikov, section 2](https://arxiv.org/pdf/math/0301060#page=6) for the Cartwright–Levinson zero theorem, [Reiffenstein](https://arxiv.org/abs/2108.10746) for interlacing of meromorphic Herglotz functions and [de Snoo, Winkler and Wojtylak](https://arxiv.org/abs/1011.2081) for the related one-negative-square setting. The particular product, parity allocation and locations derived for this extremal measure are candidates for further review. No historical priority claim is intended.

[Interlace.lean](Interlace.lean) checks eight finite or algebraic statements, including the divided difference, moment cancellation, the negative-coordinate test and the cosine propagation inequality for any finitely weighted probability. The last proof expands a sum of squares for three phases and iterates. The infinite series, complex analysis, distributional arguments and application to the optimizer are hand proofs.

Run **python3 -W error -B drift_interlace.py** with NumPy 2.2.5. The [script](drift_interlace.py) solves three grids using [drift_fft.py](drift_fft.py), then loads the [integer witness](drift-witness.txt.gz) for 131072 nodes. It tests a finite analogue on an even grid of size $n$ and spacing $h=2\pi/n$. Keep probability nodes $0,\ldots,N$ and impose contact by setting the first $N+1$ values of $E$ to zero before reflection. Use the resulting $P_n$ and set
$$
 F_n(z)=J_h-\frac{4\sin^2(\pi z/n)}{h^2}\frac1n
       \sum_{l=0}^{n-1} E(lh)e^{-iz(lh-\pi)},\qquad
 J_h=\frac{2D(\pi-h)}{nh^2}.
$$
Here $D$ is formed using the grid multipliers. With $h_j=-(-1)^j P_n(j) F_n(j)$ the identity tested is
$$
 -\frac{\pi P_n(z)F_n(z)}{\sin\pi z}
 =\frac{\pi}{n}\sum_{j=0}^{n-1}h_j\cot\frac{\pi(z-j)}n .
$$
Indeed the product is even of trigonometric degree at most $n/2$ in $hz$. The difference has removable poles, is periodic and bounded on the cylinder including both imaginary ends, and is odd. This explains the test independently of optimality.

At five test points the maximum absolute discrepancy stayed below $2\times10^{-14}$ in these runs. There were no negative residues among the positive orders with $P_n(j)>10^{-8}$ below the Nyquist frequency. At the finest grid the signed ratios in the discrete version of (5) with $j=1$ and $y=\sqrt n$ were about $.9891,.9611,.9219$ at the first three folds. Values at finite resolution can fall below the asymptotic comparisons. The code reports the unmodified contact residuals and the negative fraction of the spectral weights from numerical infeasibility. These are exploratory checks. Contact was imposed in the finite identity, and the corner test presupposes a value of $j$. Neither is proof of those hypotheses.
