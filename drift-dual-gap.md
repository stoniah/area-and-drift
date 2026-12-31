# Can there be two different optimal dual certificates?

**If the maximizing law fills a single arc, the summable dual is unique.** The law itself is [already known to be unique](drift-unique.md) without that assumption. The dual gives weights to the different Fourier tests. The assertion here concerns all those weights, even those tending to zero. A second result needs no connectedness assumption. The frequencies of the **unused** tests are a complete system on a complementary arc of a particular length.

Use the [circle optimization](drift-nonattainment.md) with its unique maximizing law $\mu$. Its support starts at zero and ends at $T<\pi$ on the positive semicircle. The strictly slack indices are
$$
 S=\{j\ge1:\ |1-\widehat\mu(j)|<1\}.
$$
Write $m(dt)=dt/(2\pi)$ on the circle. Use no mass at zero in the list of dual multipliers, which is indexed by the positive integers.

## 1. Completeness right up to the endpoints

**Claim.** On any closed interval of length $2(\pi-T)$ the linear span of $e^{ijt}$ for $j\in S\cup(-S)$ is uniformly dense in the continuous complex functions. In particular no constant frequency is needed.

Indeed, reflect $\mu$ to $\check\mu$ and form the signed measure
$$
 \sigma=\mu+\check\mu-\mu*\check\mu .
$$
It is supported in $[-T,T]$, has mass one and has Fourier coefficients $1-|1-\widehat\mu(j)|^2$. They vanish off $\{0\}\cup S\cup(-S)$. The measure has a continuous density. For instance its nonzero-order coefficients lie between zero and twice the cosine coefficients of $\mu$, which are summable by [the structure argument](drift-structure.md). Lift the continuous density to $[-T,T]$ on the line and set it to zero elsewhere. It is still continuous, vanishing at both endpoints since $T<\pi$.

Translate the testing interval to $[T,2\pi-T]$. Suppose a finite complex measure $\nu$ supported there annihilates the stated exponentials. Its circular convolution with $\sigma$ has no nonconstant Fourier coefficients. On the line their convolution has a continuous density supported on $[0,2\pi]$. Its periodization is constant and the density vanishes at both endpoints. Thus the constant is zero and the line convolution vanishes everywhere. Its Fourier transform is the product of two entire functions. The first is one at zero, so the second vanishes identically. Hence $\nu=0$. Duality for continuous functions proves the claim.

The argument is an elementary application of the line convolution principle. For related issues about wrapping on a circle see [A. A. and A. I. Komech, 2013](https://www.mat.univie.ac.at/~komech/articles/KK-Titchmarsh2013.pdf). Here continuity at the two meeting endpoints allows equality of the total lengths with a full period, even though we left out the constant mode. We have not proved that a longer interval is impossible.

## 2. A reflected random walk determines the multipliers on the support

For a summable optimal dual $a_j\ge0$ put
$$
 W(x)=\sum_{j\ge1}a_j\cos(jx),\qquad
 (K w)(x)=\int w(|x-t|)\,d\mu(t),\qquad 0\le x\le T .
$$
This operator takes continuous functions on $[0,T]$ to continuous functions there. $W$ is even with $W(0)=\Gamma$. Since $\widehat\mu(j)=c_j-i b_j$,
$$
 (I-K)W(x)=\sum a_j[(1-c_j)\cos jx-b_j\sin jx].
$$
The dual upper bound is exact on the support, hence
$$
 (I-K)W(x)=h-\sin x,\qquad h=\sum a_j(1-c_j),\qquad x\in\operatorname{supp}\mu. \tag{1}
$$

Now assume $\operatorname{supp}\mu=[0,T]$. Subtract (1) for two optimal duals to obtain $(I-K)w=d$ everywhere on the interval with $w(0)=0$ and $d$ constant. At a maximum of $w$ the left side is nonnegative, at a minimum nonpositive. Thus $d=0$. At the maximum point $x$ equality with the average implies $w(|x-t|)$ equals the maximum for every $t$ in the support by continuity. In particular take $t=x$ to show that zero is a maximum point. The same holds for the minimum. Thus $w=0$ on $[0,T]$.

By evenness the remaining difference is supported on $[T,2\pi-T]$ on the circle. By complementary slackness its Fourier coefficients at $\pm S$ vanish. Apply section 1 to $w\,dm$ to conclude $w=0$ everywhere. Its cosine coefficients give equality of the two duals.

**A quantitative interior step.** The transition law from any $x\in[0,T]$ dominates a fixed positive multiple of Lebesgue measure on $[T/4,T/3]$. Indeed for $y$ in this interval take $t=x-y$ if $x\ge y$, $t=x+y$ otherwise. Both choices lie in $[0,3T/4]$, and their images for the two branches have disjoint interiors. The density bound on this shorter initial interval follows from [the parity certificate](drift-parity.md), since $3T/4<.91\pi$. Thus there is $\alpha>0$ with
$$
 \operatorname{osc}(K w)\le (1-\alpha)\operatorname{osc}(w).
$$
Subtract the same subprobability of mass $\alpha$ in every row to see this. Under connectedness, iteration of (1) gives a convergent reconstruction on the interval,
$$
 W(x)=\Gamma-\sum_{j=0}^\infty\left[(K^j\sin)(x)-(K^j\sin)(0)\right].
$$
The tail from $j=N$ is bounded by $(1-\alpha)^N/\alpha$ as $\sin$ takes values in $[0,1]$ there. The extension from the interval using completeness is qualitative.

This is a hand proof. The summable dual is the one obtained by disk separation, with the normalization in the linked proof. The unknown connectedness assumption enters when using (1) on an entire interval. Outside the support of the optimizing law, (1) becomes an inequality and its difference need not agree for two duals. Unconditional uniqueness of the dual remains open here.

[ArcParity.lean](ArcParity.lean) checks the common interval geometry, a scalar extremum comparison under common mass, and the finite telescoping identity. Fourier completeness and the operator argument are outside Lean.

## 3. A scalar test for full contact, without assuming connectedness

There is a way to test whether a summable optimal dual gives equality of its supporting inequality throughout $[0,T]$. Write
$$
 M_1=\int t\,d\mu(t),\qquad H(x)=\mu([x,T]),\qquad
 R(x)=h-\sin x-(I-K)W(x).
$$
Here $h=\sum a_j u_j$ from (1), $R\ge0$ and $R$ vanishes on the support. Then
$$
 \boxed{h M_1-u_1=\int_0^T H(x)R(x)\,dx\ \ge0.} \tag{2}
$$
In particular **at most one** summable optimal dual can have $h=u_1/M_1$, whether or not the support has holes. If there are multiple duals, at least one must give strict inequality. If every dual gives strict inequality, the support has a gap. Equality is a statement about contact, which by itself does not establish that the optimizing probability charges every open subinterval.

The calculation uses the classical invariant tail measure of a reflected random walk. See [Peigné and Woess, Lemma 4.2(c)](https://arxiv.org/pdf/math/0612306#page=8) and the earlier references there. An elementary proof is useful here. For continuous $w$ set $J(s)=\int_0^s w(x)\,dx$ on $[0,T]$ and extend oddly. For two independent angles $s,t$ of law $\mu$,
$$
 \int_0^T H(x)K w(x)\,dx
   =\mathbb E\int_0^s w(|x-t|)\,dx
   =\mathbb E[J(t)+J(s-t)]
   =\mathbb E J(t)=\int_0^T H(x)w(x)\,dx.
$$
The antisymmetric term cancels. Integrating the definitions of $H$ and $R$ now gives (2) since $\int H(x)\sin x\,dx=1-\mathbb E\cos t=u_1$. As $H>0$ on $[0,T)$, equality forces $R=0$ throughout the closed interval by continuity. The proof in section 2 then applies to any two certificates satisfying equality.

### A finite diagnostic

On a grid of spacing $d$ with $T=Nd<\pi$ replace each integral from zero to $s$ by the trapezoidal sum of step $d$, giving half weights at the endpoints and zero when $s=0$. The splitting at $t$ in the proof remains exact since $t$ is a grid point. A finite cosine profile $W$ and $h=(I-K)W(0)$ therefore satisfy
$$
 \mathbb E\operatorname{trap}_{[0,s]} R
 =h M_1-\frac d2\cot(d/2)\,u_1 .
$$
Indeed the trapezoidal sum for sine telescopes after multiplication by $2\tan(d/2)$. This identity only needs the grid law and the definition of $R$. Exact optimality is unnecessary.

[The diagnostic](tail_check.py) verifies the finite walk identity on rational inputs and evaluates the large grid witness, which has no internal missing node between its first and last positive weights. It also checks the consistency of the actual dual with the moment directions in floating point. Rounding and the small primal-dual gap mean that the saved pair need not satisfy the exact slack equations. A dense grid of positive entries with residuals near zero does not prove connectedness, dual convergence or contact in the continuum.

Run **python3 -W error -B tail_check.py** with NumPy and the [main witness](drift-witness.txt.gz). [ArcParity.lean](ArcParity.lean) checks finite antisymmetric cancellation and the scalar implication from (2). The integral identity and its application are hand proofs.
