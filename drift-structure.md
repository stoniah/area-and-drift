# Extremizers live on one side of the circle

**New restrictions.** All maximizing probabilities give zero mass to the lower semicircle. In fact their densities, measured against normalized arc length, have a positive jump up at zero, are continuous on the rest of the circle, and vanish near $\pi$. Their nonzero side is the restriction of a continuous even function with an absolutely convergent cosine series and nonnegative coefficients. Every sufficiently long block of consecutive positive integers contains an active disk. A connected contact interval reaching the end of the support would imply uniqueness. Connectedness remains open here. A [different argument](drift-unique.md) gives uniqueness and sharp stability without it.

These are hand arguments using [the analytic dual and dimension proof](drift-nonattainment.md). Only the quantitative gap at $\pi$ below uses the [two checked witnesses](drift-checks.md). The sign, density near zero and active frequency conclusions do not need the computer-assisted enclosure.

## 1. A global bound for the odd part

Use the notation of the dimension proof. For a maximizer $\mu$, let $z_k=u_k+i b_k$ and $c_k=1-u_k=\int\cos(ks)\,d\mu(s)$. The nonnegative dual multipliers satisfy $\sum a_k=\Gamma$. Write
$$
 A(t)=\sum a_k u_k(1-\cos kt),\qquad B(t)=\sum a_k b_k\sin kt,\qquad
 R(t)=A(t)+B(t)-\sin t .
$$
Each $u_k\ge0$. Every maximizing probability is supported on the zeros of $R$ and all agree on the moments with $a_k>0$.

Divide the paired translation inequality $\sum a_k c_k(1-\cos kt)\le\Gamma(1-\cos t)$ by $1-\cos t$ and apply Fatou as $t\to0$. This gives
$$
 \sum k^2 a_k c_k\le\Gamma,\qquad
 \sum k a_k|b_k|\le\sqrt{\Gamma\sum k^2 a_k b_k^2}
 \le\sqrt2\Gamma<0.91,
$$
using $b_k^2\le2c_k$ and $\Gamma\le2/\pi$. In particular $B$ is continuously differentiable. For $0\le t\le\pi$, the sine addition formula gives $|\sin kt|\le k\sin t$. Thus
$$
 R(-t)\ge A(t)+(1-\sqrt2\Gamma)\sin t.
$$
This excludes the entire open lower semicircle. More generally, for **every** feasible probability $\nu$ of deficit $\delta$,
$$
 \int_{-\pi}^0|\sin t|\,d\nu(t)\le\delta/(1-\sqrt2\Gamma).
$$

The first dual multiplier is positive by the checked probability $\rho$ satisfying all but the first disk with $y(\rho)>0.63567$. Indeed integrate $R$ against $\rho$. For $k>1$ the dual pairings are at most one, and for $k=1$ the pairing is at most two. Hence $a_1\ge y(\rho)-\Gamma>0.002$. Also $u_1=\sqrt{1-\Gamma^2}>0.77$. Consequently $A(\pi)\ge2a_1u_1>0$. More explicitly $R(t)\ge a_1u_1(1-\cos t)-(1+\sqrt2\Gamma)\sin t$ on the upper semicircle. This excludes $[\pi-10^{-3},\pi]$ even by these coarse bounds.

## 2. Density, slope and a real sequence formulation

The dimension proof gives a bounded density $f$ for $\mu$ with respect to $dt/(2\pi)$. Integrating Fejér kernels centered at zero gives
$$
 1+2\sum_{k=1}^N(1-k/(N+1))c_k\le\|f\|_\infty.
$$
As $c_k\ge0$, the cosine moments are summable. The even part of $f$ therefore agrees almost everywhere with the continuous function
$$
 g(t)=1+2\sum_{k\ge1}c_k\cos kt,\qquad g\ge0.
$$
Use the representative $f=2g$ on $(0,\pi)$ and zero on $(-\pi,0)$. We have $g(0)\ge1$ and $g$ vanishes near $\pi$. In particular $R(t)=0$ throughout a nonempty interval $[0,\eta]$.

With $H_\mu(t)=\int R(s+t)\,d\mu(s)$, the odd part is $B(t)-c_1\sin t$ by direct integration and complementary slackness. The paired translation bound makes $H_\mu(t)=O(t^2)$, so $B'(0)=c_1$. On $|t|<\eta$ we have
$$
 A(t)=\sin|t|-B(|t|),\qquad A(t)=u_1|t|+o(|t|).
$$
The cusp alone precludes a finite dual certificate at the exact optimum.

This gives a countable formulation with nonnegative variables. Maximize
$$
 b_1=\frac2\pi-\frac4\pi\sum_{j\ge1}\frac{c_{2j}}{4j^2-1}
$$
over summable $c_j\ge0$ with $g\ge0$ and $b_k^2\le 2c_k-c_k^2$, where
$$
 b_k=I(k)+\sum_{j\ge1}c_j[I(k+j)+I(k-j)],
 \qquad I(l)=\begin{cases}2/(\pi l)&l\text{ odd},\\0&l\text{ even}.\end{cases}
$$
Indeed these are the sine moments of $2g$ restricted to the positive half. Every such sequence gives a feasible probability, and we just proved this representation for every maximizer. The support constraint is stronger than positivity of an arbitrary trigonometric moment sequence. For comparison, [Turán's problem on groups](https://arxiv.org/abs/math/0312218) fixes the support of a positive definite function and optimizes its integral. Our support is free, the disk constraints also couple its sine moments, and the objective differs.

## 3. Upper bound on multipliers and bounded gaps of active disks

Here is a local Fourier argument. Fourier coefficients use normalized circle measure. Take an even smooth function $\psi$ supported in $(-\eta,\eta)$, with $\psi(0)>0$, $\widehat\psi(j)\ge0$ and $\widehat\psi(0)>0$. For instance convolve a nonnegative smooth bump of half the support with its reflection. Write $M(N)=\sup_{j\ge N}a_j$.

In the sense of distributions, $A'$ has sine coefficients $j a_j u_j$ and on this interval equals $\operatorname{sgn}(t)(\cos t-B'(t))$. Testing against $\psi(t)\sin(nt)$ gives
$$
 \tfrac12\sum_{j\ge1} j a_j u_j
 [\widehat\psi(n-j)-\widehat\psi(n+j)].
$$
The second sum is $O(n^{-2})$ by rapid decay and summability. The first is nonnegative and contains the $j=n$ term. Since $u_n\to1$ by absolute continuity, it controls $n a_n$ for large $n$. On the other hand the Fourier coefficients of $\psi\operatorname{sgn}$ are $O((1+|l|)^{-1})$ by integration by parts on each half. Expanding $B'$ in its absolutely convergent cosine series, the terms with $j<n/2$ and the single $\cos t$ contribute $O(1/n)$. For the others, Cauchy–Schwarz bounds the contribution by a constant times
$$
 \left(\sum_{j\ge n/2} j^2 a_j b_j^2\right)^{1/2}
 \left(\sum_{j\ge n/2}\frac{a_j}{(1+|n-j|)^2}\right)^{1/2}
 \le C\sqrt{M(\lfloor n/2\rfloor)} .
$$
Hence $N^2 M(N)\le C_1+C_2 N\sqrt{M(N/2)}$ on large dyadic $N$, by taking the supremum of the estimate for $a_n$ over $n\ge N$. Iteration gives a uniform bound, since $x\mapsto C_1+2 C_2\sqrt{x}$ maps a sufficiently large bounded interval into itself. Thus $a_n=O(n^{-2})$.

Now $B''\in L^2$ since $(b_j)\in\ell^2$ and $j^2 a_j$ is bounded. Locally $A''$ is $2u_1$ times the point delta at zero in the ordinary real-variable derivative convention plus an $L^2$ function. This follows by differentiating the signed expression for $A'$ on both sides and using its jump. Consequently
$$
 \frac12\sum_{j\ge1}j^2 a_j u_j
 [\widehat\psi(n-j)+\widehat\psi(n+j)]
 =\widehat{\psi A''}(n)\ \longrightarrow\ \frac{u_1}{\pi}\psi(0)>0 .
$$
The factor $1/\pi$ accounts for the Fourier normalization. The tails $|n-j|>L$ and the sum with argument $n+j$ are uniformly small for large $L,n$, by boundedness and summability of $\widehat\psi$. Thus there exist $L$ and $\varepsilon>0$ such that each sufficiently large $n$ has some $j$ within $L$ of $n$ with $j^2 a_j\ge\varepsilon$. All such $j$ have $|z_j|=1$. This does not imply that every large frequency is active.

## 4. A uniqueness test

Let $l$ be the supremum of the supports of **all** maximizing probabilities in $[0,\pi]$. If $R$ vanishes on $[0,l]$, the maximizer is unique. In particular connectedness of the closure of the union of the supports suffices.

For two optimal densities let $h$ be their difference, extended by zero to the real line off $[0,l]$. Every frequency of the absolutely convergent series for $R$ integrates to zero against $h$ because the active moments agree, including the first. Thus $\int h(s)R(s-t)\,ds=0$ for all $t$. For $0<t<l$ only $s<t$ can contribute under the stated hypothesis. This is the ordinary convolution of $h$ with $R(-t)\mathbf1_{[0,l]}(t)$ on $(0,l)$. The latter factor has left support endpoint zero by Section 1. [Titchmarsh's convolution theorem, as stated by Ransford, Theorem 1.1](https://arxiv.org/pdf/2011.05420#page=1) forces $h$ to vanish almost everywhere on $(0,l)$. No circular convolution support theorem is assumed.

**Limit of this test.** A disconnected support could have internal intervals where $R$ is strictly positive. The Volterra reduction would then fail. A numerical interval of contact on a grid is insufficient to exclude this scenario.

[ArcSupport.lean](ArcSupport.lean) checks the finite sine estimate, its weighted form, the scalar barrier argument and the scalar iteration step. The infinite-dimensional arguments, the bounded-gap conclusion and the conditional uniqueness result are hand proofs.
