# The optimum has several genuine failures of smoothness, even with gaps

A single infinitely differentiable formula for the optimal turn density is impossible. In fact there are **at least five interior points without a smooth neighborhood**, whether or not its support is connected. This improves the [earlier analyticity conclusion](drift-knots.md). Analyticity can fail even for a curve whose derivatives of all orders exist and are continuous. The obstruction here is stronger.

The reason involves two nonnegative functions which cannot be positive at the same place. Shift one of them slightly and measure its overlap with the other. If both were separated by a sufficiently smooth transition, the overlap would vanish faster than every power of the shift. We show that its second derivative is locally given by a Fourier series whose high coefficients have one sign. Such a series cannot vanish to all orders.

## 1. Statement

Use the [directed network problem](drift-proof.md) and the notation of [the interlacing argument](drift-interlace.md). The maximizing probability has density $f$ for $dm=dt/(2\pi)$, supported in $[0,T]$, with $T<\pi$ and a positive initial interval of length exceeding $.91\pi$. Fix any optimal summable dual with even nonnegative slack $E$. Set
$$
 b=f+\check f=2g,\qquad p=b-f*\check f,\qquad P(n)=\widehat p(n)\ge0 .
$$
Here $b$ names a function, separate from the sine moments. The functions $b,p$ have continuous representatives and absolutely summable Fourier coefficients. We have $bE=0$ everywhere. The sequence $P(n)$ has infinitely many positive terms.

**Proposed theorem.** The integer
$$
 j=\min\{l\ge1:\sum_{n\in\mathbb Z}n^{2l}P(n)=\infty\}
$$
exists without the full contact assumption. Set $m=2j-2$. Then $p$ is $C^m$ on the circle, and $f$ is $C^m$ off zero. Define
$$
 Z=\overline{\{b>0\}}\cap\overline{\{E>0\}} .
$$

1. Some point of $Z$ in $(0,\pi)$ has no $C^{2j+2}$ neighborhood for $f$. There are at least five distinct such failures of $C^{2j+2}$ in $(0,T)$, counting all locations there. If there are only finitely many failures in $(0,T)$, at least six points in $(0,T]$ that fail this test are rational multiples of $\pi$, including at least one in $Z$.
2. If $Z$ is countable then $j$ is odd. More generally the same holds if $b^{(m)}$ is locally Hölder of exponent greater than $1/2$ near $Z$.
3. In particular for finitely many smooth pieces admitting smooth one-sided extensions through the ends, the leading jump in a derivative away from zero has order $1\bmod 4$. There are at least five internal jumps at that order. Full contact gives the stronger conclusion of [actual first derivative jumps](drift-residues.md) in that case.

Here a neighborhood of $T$ uses the continuation by zero on the right. No assertion is made that $Z$ is countable, that $j=1$ always, or that the optimizer has only finitely many pieces.

## 2. A local Fourier formula for the overlap

Form
$$
 Q(x)=\int E(t)b(t+x)\,dm(t)\ge0,\qquad Q(0)=0 .
$$
On some open interval about zero there are bounded real even coefficients $\gamma_n\to C=u_1/\pi>0$ with
$$
 Q''(x)=-\sum_n \gamma_n P(n)e^{inx}. \tag{1}
$$
This identity is needed only near zero. The global Fourier coefficients of $Q''$ can differ.

First replace $b$ by $p$. From the dual decomposition and complementary slackness,
$$
 \widehat{E''}(n)=\lambda_n-C-J(-1)^n-\widehat r(n),\qquad \lambda_n P(n)=0 .
$$
The coefficients of $E''$ are bounded, $r\in L^2$, and the seam term contributes $-Jp(\pi+x)$, identically zero near zero. Therefore the term from $p$ has (1) with $\gamma_n=C+\widehat r(n)$, by the absolute convergence of the series.

It remains to show that replacing $p$ by $b$ introduces just a multiplier tending to zero. Write $a=b-p=f*\check f$. On the positive half-circle the [renewal identity](drift-interlace.md) gives
$$
 a(v)=\int_0^T p_{\rm line}(v+u)\,dU(u),\qquad
 U=\sum_{l\ge1}\mu^{*l},\quad \mu=f\,dm .
$$
The measure on the right uses line convolution, with its restriction to $[0,T]$ finite and absolutely continuous. The unwrapped function $p_{\rm line}$ is zero for arguments greater than $T$. To verify the formula, iterate $f(v)=p_{\rm line}(v)+\int f(v+u)d\mu(u)$ for $v>0$ with zero extensions above $T$. The remainder is bounded by $\|f\|_\infty e^T(\int e^{-u}d\mu(u))^l$, which tends to zero and also bounds the series of interval masses up to a constant.

Here is a cutoff detail to avoid a spurious wrap at $\pi$. Choose a smooth $\chi$ supported in $(0,\pi)$ equal to one throughout a small neighborhood of $[L_*,T]$, where $L_*$ is the endpoint of the initial interval of zeros of $E$. That interval satisfies $.91\pi<L_*\le T$ by [the two type bounds](drift-interlace.md). We may take the support of $\chi$ bounded away from zero and with upper end slightly above $T$. Only the regions selected by $\chi(t)$ and $\chi(-t)$ contribute to the pairing of $E''(t)$ with $a(t+x)$ for sufficiently small $|x|$, by the supports. On the first region write
$$
 a(t+x)=\int_0^T \psi(t+u)\,p(t+u+x)\,dU(u)
$$
using a smooth function $\psi$ on the line equal to one up through $T+\epsilon$ and zero from $\pi-\epsilon$ onwards, with $3\epsilon<\pi-T$ and $|x|<\epsilon$. In its transition region both the unwrapped and the periodic functions vanish. Outside that region the cutoff selects exactly the unwrapped contribution.

For the resulting second derivative the coefficient multiplying $P(n)e^{inx}$ is
$$
 d_n=\int_0^T e^{inu}
       \langle E'',\chi(t)\psi(t+u)e^{int}\rangle\,dU(u) .
$$
Pairings use the $dm$ convention. The inner functions of $u$ are uniformly bounded and uniformly Lipschitz, since $E''$ has bounded Fourier coefficients and the cutoffs and their $u$ derivatives have uniformly summable Fourier coefficients in $t$. Two integrations by parts in $t$ suffice. This family is precompact in uniform norm. The Riemann–Lebesgue lemma for the integrable density of $U$, followed by a finite uniform approximation, gives $d_n\to0$. Reflection gives the conjugate coefficient on the other region. To justify the pairing itself one can first test against a smooth function of $x$ supported in the allowed interval. The expansion after integration in $x$ then converges smoothly, and the bounded coefficient estimates give the claimed continuous series. This proves (1).

## 3. Finite order is forced

If all the moments in the definition of $j$ were finite then $p$ would be smooth by Fourier differentiation and $b$ smooth off zero by renewal. Since $b$ vanishes on the open set $\{E>0\}$, every derivative of $Q$ would vanish at zero. But (1) would then give
$$
 \sum_n n^{2l}\gamma_n P(n)=0\qquad (l=0,1,\ldots).
$$
All sufficiently large terms have one sign. One positive term outside the finite set of negative terms eventually outweighs every negative term combined, by taking $l$ large enough. This contradiction proves existence of $j$. Absolute Fourier convergence through order $m$ and the same renewal formula give the stated $C^m$ regularity.

For a sharper location observation, a function with an absolutely convergent Fourier series and eventually nonnegative coefficients cannot be $C^{2j}$ near zero if the moment of order $2j$ diverges. Remove the finite exceptional polynomial. Apply the $j$-th power of $2I-\tau_h-\tau_{-h}$ at zero, where $\tau_h$ translates by $h$, and divide by $h^{2j}$. Local $C^{2j}$ bounds this quotient, while Fatou applied to the nonnegative multipliers $(2-2\cos nh)^j/h^{2j}$ makes its lower limit infinite. Apply this to $-Q''$. If $f$ were $C^{2j+2}$ in neighborhoods of all positive points of $Z$, then $b$ would be that smooth near the support of $E$, vanishing in neighborhoods of its other points. Compactness gives the same order of differentiability for $Q$ near zero. This proves the claimed obstruction on $Z$.

## 4. Counting actual singularities of the original density

Here the distinction between the singularities of $p$ and those of $f$ matters. Convolution could in principle add singularities at differences of singular points. The following localization keeps track of $f$ itself.

Use the packets $K_N=e^{iNt}\cos^{2N}(t/2)$ and $H_N=p*K_N$ of [the analyticity proof, sections 2–5](drift-knots.md). Infinitely many $N$ have $P(N)\ge N^{-2j-5/4}$, since otherwise the moment of order $2j$ would converge. The largest coefficient $M_N$ of $H_N$ is at least a constant times $N^{-2j-7/4}$ by the central binomial estimate. Choose a maximizing index $n_N$, so $n_N/N\to1$ by exponential concentration. Pass to a distributional limit of $e^{-in_Nt}H_N/M_N$. Its Fourier coefficients $w(l)$ satisfy $0\le w\le1$ and $w(0)=1$.

At any point $v\in(0,\pi)$ use the renewal identity on a sufficiently small neighborhood to write
$$
 b(t)=p(t)+\int_0^A p(t+u)\,dU(u).
$$
Here $A=\max(0,T-v+\epsilon)$ for small enough $\epsilon$ and there is no wrap, using $T+2\epsilon<\pi$. The integral term on the right defines a global periodic function with coefficients $P(n)o(1)$ as $|n|\to\infty$. Its packets divided by $M_N$ tend to zero in distributions after modulation, by the uniform bound on the normalized coefficients and the vanishing multiplier at $n_N+l$. The equality need only hold locally since the kernel is exponentially small away from zero. The same argument applies by reflection on the other half. Near $\pi$ the function $p$ vanishes outright.

Where $f$ is $C^{2j+2}$ on the positive half, localize $b$ with a smooth cutoff. Its Fourier coefficients are $O(|n|^{-2j-2})$. The binomial multiplier has total mass one and exponentially small mass below $N/2$. Thus the resulting packets are $o(M_N)$ uniformly on a smaller neighborhood. Consequently the limiting distribution is supported on zero and the two signs of the actual $C^{2j+2}$ failures of $f$ in $(0,T]$.

If there are infinitely many such failures the interior count follows. Otherwise the distribution is supported on finitely many points. It is a sum of point masses as its Fourier coefficients are bounded. As in the linked proof, the nonnegative sequence $w$ then has a periodic part $v$ given by retaining its rational frequencies. The odd-distance exclusion for $1,3,5,7,9$ and the limiting dual interpolation pass to $v$ by averaging on progressions. The cyclic zero count and Vandermonde argument of sections 4–5 there require at least thirteen distinct frequencies for $v$. Besides zero this means at least six pairs of rational multiples of $\pi$. At most one positive location is $T$.

To check the common boundary assertion, average the shifted multiplier limits on the same progressions. Explicitly, let $d(l)=\lim_N(\lambda_{n_N+l}-C)$ after a further subsequence. As Fourier coefficients of a distribution these values have physical support inside $\operatorname{supp}E$, since $\widehat r(n_N+l)\to0$ and the seam point $\pi$ already belongs to that support. This follows by testing the modulated distributions $E''$ and seam point mass against smooth functions and using bounded coefficients. Average $d(l+qh)$ over $0\le h<H$ and pass to a limit for an even common period $q$ of all rational frequencies of $w$. The limit is a periodic sequence $d_0$ retaining that support property. It equals $-C$ at every residue where $v>0$, since the original $w$ is nonzero at a density-one set on each such progression, as proved by the trigonometric-polynomial argument in the linked note. The period mean of $d_0 v$ is $-C$ times the strictly positive mean of $v$. Therefore the two sequences have a common frequency up to sign by finite Fourier orthogonality. This point belongs to $\operatorname{supp}E$ and is a rational singular point of $b$. It belongs also to $\operatorname{supp} b$, as the complement is open with $b=0$. Neither zero nor $\pi$ lies in both. Reflection gives the required positive point of $Z$.

## 5. The parity of the first divergent moment

By (1) the function $Q$ is $C^{2j}$ locally. All its derivatives through order $m=2j-2$ vanish at zero by disjointness and differentiating $b$ there. The next derivative vanishes by evenness. We claim
$$
 Q^{(2j)}(0)=0 \tag{2}
$$
under either extra hypothesis in part 2 of the theorem.

Choose a smooth cutoff equal to one near $\operatorname{supp}E$ and zero near zero, and let $u$ be its product with $b^{(m)}$. The function $u$ has absolutely summable Fourier coefficients. Indeed on a neighborhood of each point away from zero the derivative equals that of a function obtained from $p$ by adding an integral of translates against a fixed finite measure as in section 4, with reflection as necessary. Use a finite smooth partition of unity and the absolutely summable coefficients of $p^{(m)}$. Also $u=0$ on $\operatorname{supp}E$ by continuity. Differentiating $Q$ through order $m$ and transferring the last two derivatives to $E$ now gives $Q^{(2j)}(0)=\langle E'',u\rangle$. One can check the transfer by expanding the localized convolution. Its second derivative series converges absolutely by the bounded coefficients of $E''$.

If $Z$ is countable, the distribution $u E''$ has bounded Fourier coefficients by convolution, and support in $Z$. Indeed it vanishes outside $\operatorname{supp} b$ by the cutoff definition, and outside $\operatorname{supp}E$ by approximating $u$ in the absolutely summable coefficient norm with trigonometric polynomials. If its support were nonempty it would have an isolated point by the Baire theorem for a countable compact set. Localize with a smooth cutoff around that point. The localized distribution has bounded coefficients, so is just a point mass. Its mass is zero by the shift averaging argument in [the boundary estimate](drift-defect.md). Explicitly, for $v$ the localized $u$ and $x$ the isolated point, the mean of the first $N$ coefficients of $vE''$ multiplied by $e^{inx}$ has absolute value at most
$$
 2\|\widehat {E''}\|_\infty\sum_l|\widehat v(l)|\min(1,|l|/N),
$$
since $v(x)=0$. This tends to zero, contradicting isolated support.

If $u$ is locally Hölder of exponent $\alpha>1/2$ near $Z$, first localize near $Z$ with a smooth cutoff. This leaves the pairing unchanged by the same support argument. Reduce $\alpha$ to at most one if needed. Cut out an $\epsilon$-neighborhood of $\operatorname{supp}E$ by multiplying by the function zero at distances up to $\epsilon$, one beyond $2\epsilon$ and linear in between. The resulting functions converge uniformly to the localized $u$ with a uniform Hölder bound of exponent $\alpha$, since $u$ vanishes on $\operatorname{supp}E$. For the cutoff error use the bound $O(\epsilon^\alpha)$ in the strip and the cutoff difference at most $\min(1,|h|/\epsilon)$. They therefore converge in the absolutely summable coefficient norm. Indeed on $N\le |n|<2N$ Parseval on the difference of step $1/N$ followed by Cauchy–Schwarz bounds the sum of absolute coefficients by $O(N^{1/2-\alpha})$. Sum dyadically. Each cut-out function pairs to zero with $E''$ since it vanishes on a neighborhood of its support, for instance by smoothing with compactly supported approximate identities. This proves (2).

Now
$$
 Q^{(2j)}(x)-Q^{(2j)}(0)
   =(-1)^{j+1}\sum_n \gamma_n n^{2j-2}P(n)(1-\cos nx).
$$
The sum divided by $x^2$ tends to positive infinity by Fatou on the eventually positive terms. Finitely many other terms give bounded contributions. If $j$ were even, (2) would give a strictly negative top derivative throughout a short right neighborhood of zero. Integrating with the vanishing lower derivatives contradicts $Q\ge0$. This proves part 2.

For finitely many smooth pieces with one-sided smooth extensions there must be a first derivative jump order $k$ away from zero by part 1. The integration-by-parts proof in [section 6 of the analyticity argument](drift-knots.md) applies using finitely many derivatives. In particular $k$ is odd, at least five internal jumps occur at that order, and $n^{k+1}P(n)$ is a nonzero exponential sum plus $o(1)$. Its mean is positive since it is asymptotically nonnegative and has positive mean square. Thus $k=2j-1$. The derivative $b^{(2j-2)}$ is locally Lipschitz off zero by the piecewise extensions. Hence $j$ is odd and $k\equiv1\bmod4$.

## 6. What remains

Full contact is also equivalent to one scalar vanishing condition,
$$
 \int E(t)p(t)\,dm(t)=0 .
$$
Indeed the integral equals $-\int E(t)(f*\check f)(t)\,dm(t)\le0$. The autocorrelation is strictly positive on $0<t<T$. For $t$ in the initial interval of strict positivity this follows by taking small positive arguments in the integral. For $t$ beyond that interval use positive values arbitrarily close to $T$ paired with arguments in the initial interval, since the remaining arc is shorter than that interval. Continuity then gives the equivalence. The sign of $\gamma_n$ at large $n$ controls high derivatives, and does not determine the sign of this scalar beyond the existing weak inequality.

The earlier [spectral synthesis discussion](drift-defect.md) and [frequency counting argument](drift-knots.md) give the background. The finite-difference test, countable-support argument and Hölder cutoff are classical methods. The proposed steps specific to this optimizer are the local formula (1), transferring the packets to the original density, and the resulting restrictions without full contact. These are hand proofs pending independent review. Historical priority remains undetermined.

[Roughness.lean](Roughness.lean) checks the obstruction to simultaneous vanishing of infinitely many moments for an arbitrary eventually one-signed sequence, the complementary-slackness algebra, the common-frequency implication for a finite sum, and two centered-difference identities. The local renewal argument, regularity transfer, spectral synthesis and periodic counting remain hand proofs.
