# Why no finite network attains the sharp constant

A larger network can get closer to the limit. **The best possible gap in dimension $n$ has order $1/n^2$, even with arbitrary edge weights and without a normality assumption.** There is no finite equality example. On the circle the optimizer must spread its mass with bounded density. The argument uses no numerical value of the constant.

This is a hand proof. [Gap.lean](Gap.lean) checks several scalar steps, including the translated identity per frequency, the one-sided estimate under scalar hypotheses and the final dimension inequality. The conventions and the two directions of the reduction are in [the circle proof](drift-proof.md). Throughout, the circle has period $2\pi$, distances are in radians and $m$ denotes normalized arc length. Write
$$
 z_k(\nu)=\int(1-e^{-iks})\,d\nu(s),\qquad y(\nu)=\int\sin s\,d\nu(s).
$$
A probability is feasible when $|z_k|\le1$ for every $k\ge1$. Let $\Gamma$ be the maximum of $y$ and $\delta=\Gamma-y(\nu)$. Let $\Gamma^{w}_n$ and $\Gamma^{\rm op}_n$ be the suprema of skew norm divided by complex numerical radius and spectral norm respectively for nonzero real $n$ by $n$ matrices with nonpositive off-diagonals and positive semidefinite symmetric part.

**Theorem.** For $n\ge2$,
$$
 \frac1{65536n^2}\le\Gamma-\Gamma^{w}_n
 \le\Gamma-\Gamma^{\rm op}_n\le\frac{\pi^2}{2n^2}.
$$
The last estimate uses only circulant stochastic examples $B=I-P$. For any feasible $\nu$,
$$
 \nu(\{0\})^2\le4096\delta,\qquad
 \nu([a-r,a+r])\le512(r+\delta/r)
 \quad(0<r\le1/16).
$$
In particular all maximizing measures have bounded Lebesgue density. Each assigns zero mass to $[-3/8,0]$. The constants in the lower gap and the local bounds are conservative.

## 1. Two elementary bounds and a summable dual

We have $1/2\le\Gamma\le2/\pi$. For the lower bound use equal mass at $0,\pi/2$. For the upper bound integrate the absolutely convergent cosine series
$$
 |\sin s|=\frac2\pi-\frac4\pi\sum_{k\ge1}\frac{\cos(2ks)}{4k^2-1}.
$$
Every cosine moment is nonnegative by feasibility. In particular $\sqrt2\Gamma<91/100$.

Fix a maximizer $\mu$, write $z_k=z_k(\mu)=u_k+i b_k$. There exist $a_k\ge0$ with $\sum a_k=\Gamma$, vanishing unless $|z_k|=1$, such that the continuous function
$$
 R(s)=\sum_{k\ge1}a_k[u_k(1-\cos ks)+b_k\sin ks]-\sin s
$$
is nonnegative everywhere and zero on the support of $\mu$.

**Proof of dual existence.** First enforce just the first $N$ disks and call the optimum $g_N$. These optima decrease to $\Gamma$ by nested compactness. In finite dimensions the compact convex set of joint values $(z_1,\ldots,z_N,y)$ of all probabilities is disjoint from the open product of the open unit disks and $(g_N,\infty)$. A separating linear form on the compact side, bounded above by its infimum on the open side, has strictly positive last coefficient. A negative one would make the infimum infinite below, and a zero one is impossible by testing the origin from the point mass at zero. Normalize the last coefficient to one and write the other terms as $-\sum\operatorname{Re}(\overline{v_k}z_k)$. Testing all point masses gives
$$
 \sin s\le c_N+\sum_{k=1}^N\operatorname{Re}(\overline{v_k}(1-e^{-iks})),\qquad
 c_N=g_N-\sum_{k=1}^N|v_k|\ge0
$$
where the last sign follows at zero.

Extend the vectors by zeros and take a subsequence converging coordinatewise to $v$ with $\sum|v_k|\le\Gamma$. To avoid assuming convergence in norm, rewrite the constant on the right as $g_N-\sum(|v_k|-\operatorname{Re}v_k)$ and keep the oscillatory terms separate. Integrate against any nonnegative trigonometric polynomial of mean one. Only finitely many oscillatory terms survive. Fatou's inequality on the nonnegative losses gives an upper bound on the limiting right side using the limiting coordinates. Translated Fejér kernels now recover the pointwise inequality for the continuous series with $c=\Gamma-\sum|v_k|$. Integrating against $\mu$ forces equality and $v_k=|v_k|z_k$ at every nonzero dual coordinate, by equality in the disk bound.

Finally $0$ belongs to the support of every feasible probability. Its integral against the Fejér kernel centered at zero is at least one by the cosine moments, and that kernel tends uniformly to zero away from any neighborhood of zero. Thus equality at zero forces $c=0$. Set $a_k=|v_k|$. This proves the assertion. The same dual works simultaneously for every maximizer.

## 2. A translated test and a one-sided linear bound

For any feasible $\nu$ put $H_\nu(t)=\int R(s+t)\,d\nu(s)$. By nonnegativity it is nonnegative even though the translated probability may be infeasible. Set $e_k=1-\operatorname{Re}(\overline{z_k}z_k(\nu))\ge0$. Direct integration gives $\sum a_ke_k=\delta-H_\nu(0)\le\delta$ and
$$
 \frac{H_\nu(t)+H_\nu(-t)}2=
 \Gamma-y(\nu)\cos t
 -\sum a_k(1-u_k)(1-\cos kt)-\sum a_ke_k\cos kt .
$$
Indeed the mean of the two translated $k$th tests before pairing with $z_k$ is $1-\cos(kt)+z_k(\nu)\cos(kt)$. In particular
$$
 \sum a_k(1-u_k)(1-\cos kt)\le\Gamma(1-\cos t)
 \quad\text{by taking }\nu=\mu,
 \qquad
 H_\nu(-t)\le\Gamma t^2+4\delta .
$$

Since $b_k^2\le2(1-u_k)$, Cauchy–Schwarz and $\sin^2 x\le2(1-\cos x)$ give
$$
 \left|\sum a_k b_k\sin kt\right|
 \le2\sqrt{\Gamma\sum a_k(1-u_k)(1-\cos kt)}
 \le2\Gamma\sqrt{1-\cos t}\le\sqrt2\Gamma|t|.
$$
The cosine part of $R$ is nonnegative because $u_k\ge0$. For $0\le t\le3/8$,
$$
 R(-t)\ge\sin t-\sqrt2\Gamma t
 \ge(1-t^2/6-91/100)t\ge t/16 .
$$
This explains the missing interval on the negative side of an optimizer. There is no differentiation of an infinite series here.

## 3. Atoms, arbitrary arcs and dimension

Put $p=\nu(\{0\})$. Then $pt/16\le H_\nu(-t)\le t^2+4\delta$ for $0\le t\le3/8$. Take $t=p/32$ to give $p^2\le4096\delta$. For $0<h\le1/8$, shift by $-2h$. The whole interval $[-h,h]$ moves into $[-3h,-h]$ so
$$
 \nu([-h,h])\le64(h+\delta/h).
$$
To move the bound to any center, symmetrize $\nu$ by averaging with its reflection. This symmetrization dominates $\nu/2$ and has nonnegative Fourier coefficients. Its convolution with the periodic tent $(1-|s|/h)_+$ is maximized at zero, since the tent also has nonnegative summable Fourier coefficients. The tent is at least $1/2$ on the half-size arc. With $h=2r$ this gives the claimed arbitrary-center estimate. When $\delta=0$, domination on intervals implies domination by a constant times Lebesgue measure, including at the origin.

For the matrix claim normalize $w(B)=1$ and choose a unit vector $x$ giving nonnegative imaginary score $y=\|\operatorname{skew}B\|$ (allow zero). In the [forward construction](drift-proof.md) put $s_i=|x_i|$, $d=\sum B_{ii}s_i^2$ and $q=\sum_{i\ne j}(-B_{ij})s_i s_j$. Then $q\ge y$ and the origin atom has mass $p\ge1-d$. The crucial dimension estimate uses $C=I-\operatorname{sym}B\succeq0$:
$$
 y\le q\le s^TCs=1-d+q
 \le\left(\sum_i s_i\sqrt{C_{ii}}\right)^2\le n(1-d).
$$
The penultimate inequality follows from the two-by-two principal minors. Hence $4096\delta\ge y^2/n^2$. If $y\ge1/4$ this gives the stated result, and otherwise $\delta\ge1/4$. The other inequalities follow from $w(B)\le\|B\|$ and the circle interpolation construction. Whenever the interpolation lower estimate for the score is nonpositive the upper estimate on the gap is immediate.

## What this characterizes and what remains

For a fixed optimal dual, feasibility together with support inside the zero set of $R$ and the prescribed moments $z_k(\nu)=z_k$ whenever $a_k>0$ is necessary and sufficient for optimality. More generally
$$
 \int R\,d\nu+\frac12\sum a_k|z_k(\nu)-z_k|^2\le\delta .
$$
Indeed $\int R\,d\nu+\sum a_ke_k=\Gamma-y(\nu)$, and each squared difference is bounded by $2e_k$ on active coordinates. This is a joint support and moment estimate.

See [further restrictions](drift-structure.md). A [separate proof](drift-unique.md) gives uniqueness and stability. The explicit density, the exact active frequencies and the leading constant in the dimension gap remain to be determined. The analytic argument is independent of the large grid certificate. Priority is unverified.
