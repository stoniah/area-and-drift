# How much positivity does the directed-network bound use?

The [network reduction](drift-proof.md) picks a probability on the circle. Its sine average cannot exceed $\Gamma\simeq0.633545252$. What if a small amount of negative mass is allowed on the upper semicircle? This is a relaxation of the Fourier problem. The signed measures need not describe networks.

**An exact transition.** With negative mass budget
$$
 b_*=\frac{1-\sqrt{1-4/\pi^2}}2
$$
the maximum reaches the elementary ceiling $2/\pi$. Even a single negative site at $\pi$ suffices. As the budget approaches this threshold from below the remaining difference is of **cubic order**. An almost costless move reflects mass from near $\pi$ to near zero, keeping its sine contribution. A smaller correction covers all the even Fourier tests.

**A contact test.** Restricting the location of negative mass makes this a test of the unperturbed optimum. The maximum stays exactly $\Gamma$ if and only if a dual supporting inequality is tight throughout the permitted arc. This provides a way of refuting full contact by a finite witness. It does not decide the actual contact endpoint.

## 1. The signed problem

Use finite real measures $\nu$ of mass one and $z_j(\nu)=1-\int e^{-ijt}\,d\nu=1-c_j+i s_j$. Require $|z_j|\le1$ at every integer $j>0$, equivalently $c_j^2+s_j^2\le2 c_j$. For $0<L\le\pi$ and $b\ge0$, allow negative part of mass at most $b$ supported on $[0,L]$. Equivalently
$$
 \nu=(1+b)\rho-b\sigma
$$
for probabilities $\rho$ on the circle and $\sigma$ on that arc. Unused budget can be represented by common mass. Compactness gives a maximum $G_b(L)$ of $s_1$.

Write $H=2/\pi$. The absolutely convergent cosine series of $|\sin|$ gives the exact deficit identity
$$
 \delta=H-s_1
 =\sum_{j\ge1}\frac{4c_{2j}}{\pi(4j^2-1)}
       +2\int_{\pi<t<2\pi}|\sin t|\,d\nu(t). \tag{1}
$$
Both terms are nonnegative. At equality the open lower half has mass zero and all even nonconstant moments vanish by the disks. Reducing the measure modulo $\pi$ therefore gives uniform probability by Fourier uniqueness. On $(0,\pi)$ this forces $dt/\pi$. There can be only two opposite endpoint atoms. Thus every maximizer attaining $H$ is
$$
 \nu_*=\mathbf1_{(0,\pi)}\,dt/\pi + c(\delta_0-\delta_\pi).
$$
For each odd $j$ its moments are $c_j=2c$, $s_j=H/j$. The first disk is the strongest, giving $b_*\le c\le1-b_*$. Necessarily $c\le b$ and $L=\pi$. These conditions suffice. This classifies every equality case.

## 2. A lower bound for the deficit

We prove for $0\le b<b_*$ and every $L$ that
$$
 H-G_b(L)\ \ge\ (b_*-b)^3/64 . \tag{2}
$$
Fix a feasible law. For $\delta\ge1/2$ this is immediate and zero deficit has been excluded. For smaller $\delta$ put $h=\delta^{1/3}$ and define a continuous $\pi$-periodic function on $[0,\pi]$ by
$$
 g(t)=\cos t+2(1-(\pi-t)/h)_+.
$$
It majorizes cosine on the upper semicircle by at most two. At $t=\pi+x$ in the lower half, $\cos t-g(t)\le0$ for $x\le\pi/2$. For $x>\pi/2$ the difference is at most $2\min(1,(\pi-x)/h)\le\pi|\sin t|/h$. Accounting also for negative mass on top gives
$$
 c_1\le 2b+\int g\,d\nu+\frac{\pi\delta}{2h}.
$$
The mean of $g$ on a period is $h/\pi$. Its Fourier coefficients $g_j$ at frequencies $2j$ satisfy
$$
 \sum_{j\in\mathbb Z}4j^2|g_j|^2
  =\frac1\pi\int_0^\pi |g'|^2
  \le 1+\frac8{\pi h}\le4/h .
$$
They are absolutely summable by Cauchy. By (1) and the disk inequalities,
$\sum_{j>0}(c_{2j}^2+s_{2j}^2)/j^2\le2\pi\delta$.
Pairing the positive and negative frequencies and applying Cauchy gives
$$
 \int g\,d\nu\le h/\pi+2\sqrt{\pi\delta/h}.
$$
Meanwhile $c_1\ge1-\sqrt{1-s_1^2}\ge 2b_*-\delta$, since $x\mapsto1-\sqrt{1-x^2}$ has slope at most one for $0\le x\le H$. Combining,
$$
 2(b_*-b)\le \delta+h/\pi+2\sqrt{\pi\delta/h}+\pi\delta/(2h)\le 8h .
$$
This proves (2). The bound is intentionally loose far from the transition.

## 3. Matching order by a reflection

Take $d=b_*-b\in(0,.01]$, $m=2d$, $h=\pi m$ and $\eta=4m$. Begin with the upper uniform law and atoms $b(\delta_0-\delta_\pi)$. From its uniform part move each $t=\pi-x$, $0<x<h$, to $x$ with fraction $1-\eta$ and to zero with fraction $\eta$. The moved mass is $m$. Only the site $\pi$ has a negative atom.

Let $C,S$ be the uniform means of $\cos(jx),\sin(jx)$ for $0<x<h$. Then $S^2\le1-C^2$. For even $j$,
$$
 c_j=m\eta(1-C),\qquad s_j=m(2-\eta)S .
$$
Since $(1-C)^2,S^2\le2(1-C)$ and $\eta^2+(2-\eta)^2\le4$, the squared moment is at most $8m^2(1-C)=2c_j$. For odd $j$,
$$
 c_j=2b+m((2-\eta)C+\eta),\qquad s_j=H/j-m\eta S.
$$
At one, $C\ge1/2$ and $S\ge0$, so $2b_*\le c_1<1$ and $0<s_1\le H$. The disk holds. For odd $j\ge3$, the bounds $.11<b_*<.12$, $m\le.02$ give $.16\le c_j\le.28$ and $|s_j|<.23$, sufficient for the disk. Hence
$$
 H-G_b(\pi)\le m\eta\, h/2=16\pi d^3 . \tag{3}
$$
This uses only $\sin x\le x$ for the final loss. The lower bound (2) also applies when only $\pi$ is allowed for the negative part, so the cubic order is sharp in both variants.

## 4. A criterion for full dual contact

For a summable complex sequence $v=(v_j)_{j\ge1}$ put
$$
 R_v(t)=\sum_{j\ge1}\operatorname{Re}\big(\overline v_j(1-e^{-ijt})\big)-\sin t ,
 \quad m_v=\min_{\mathbb T}R_v,\quad M_v(L)=\max_{[0,L]}R_v .
$$
Here $m_v\le0\le M_v(L)$ by evaluation at zero. Then
$$
 G_b(L)=\min_v\left[\sum |v_j|-m_v+b(M_v(L)-m_v)\right]. \tag{4}
$$
In particular for **any single** $b>0$, equality $G_b(L)=\Gamma$ holds exactly when an optimal summable dual for the original problem has $R_v=0$ on $[0,L]$. At the last support point $L=T$ this is precisely [full contact](drift-interlace.md). There is also a sensitivity formula
$$
 \lim_{b\downarrow0}\frac{G_b(L)-\Gamma}{b}
   =\min_{v\text{ optimal at }0}\max_{[0,L]} R_v . \tag{5}
$$
Thus the right slope is either strictly positive or the value stays constant for all budgets.

**Proof.** The upper bound in (4) follows by integrating the definition of $R_v$ against $(1+b)\rho-b\sigma$ and using the disks. With just the first $N$ tests, [finite separation](drift-nonattainment.md) gives equality with a finitely supported $v$. Indeed the allowed joint moments form a compact convex set containing the origin, the strict disk product times the open ray above the maximum is disjoint from it, and the coefficient of the objective must be positive by testing the origin. After normalization the maximum over $\rho,\sigma$ of the objective minus the paired moments is exactly $-(1+b)m_v+b M_v(L)$.

The finite optima decrease to $G_b(L)$ by compactness. Their minimizing sequences of multipliers have sums of moduli bounded by one, since $m_v\le0\le M_v(L)$ and the first disk bounds the objective. Pass to a coordinatewise convergent subsequence. To see the required lower semicontinuity on this ball, write $W_v=R_v-\sum\operatorname{Re}v_j$. The minimized expression becomes
$$
 \sum(|v_j|-\operatorname{Re}v_j)
 -(1+b)\min_{\mathbb T}W_v+b\max_{[0,L]}W_v .
$$
The sum is lower semicontinuous by Fatou. Integrals of $W_v$ against fixed smooth test densities converge by decay of their Fourier coefficients and the uniform bound on the sums of moduli. Take smooth nonnegative densities concentrated near extrema. For the maximum over the arc use densities supported inside it, tending to an endpoint from within if necessary. This proves lower semicontinuity for both remaining terms, including separately the width $M_v(L)-m_v$. Thus a minimizing limit exists.

At $b=0$ equality against the maximizing probability forces $R_v=m_v$ on its support, which includes zero, and $v_j=|v_j|z_j$ whenever $v_j\ne0$, with $|z_j|=1$ there. Thus $m_v=0$ for every minimizing dual at zero budget. The equality criterion follows from (4) by nonnegativity of the width. For (5) take an optimal zero-budget dual of minimum width, which exists by the same compactness argument. Its width bounds the quotient from above. Conversely the width of a minimizing dual at $b$ bounds the quotient from below. Along any sequence $b\downarrow0$ a coordinatewise limit along a subsequence of those duals is optimal at zero by lower semicontinuity and the upper bound. Its width is at most the lower limit along a subsequence realizing the liminf. This proves (5).

### What can be checked on a finite grid?

For $L$ an exact multiple of $2\pi/N$ impose the same signed problem on the $N$ grid points. If the grid value is $g$, then
$$
 g\le G_b(L)\le g+(1+2b)\pi^2/(2N^2).
$$
Indeed, the piecewise linear interpolation in [the circulant argument](drift-proof.md) preserves all disks also for signed measures of mass one. The alias coefficients are independent of the measure and form a probability. The endpoints of the allowed arc are grid points, so the negative support stays inside. Apply the sine interpolation error separately to the two probabilities. If full contact fails for every optimal dual, then for every $b>0$ some rational fraction $L/(2\pi)$ with $L<T$ and some such finite grid have $g>\Gamma$. Otherwise compactness of the zero-budget optimal duals and the lower semicontinuity of the arc widths would supply one vanishing throughout $[0,T]$ by letting the rational endpoints increase to $T$. Conversely a strict grid witness at a **proved** $L\le T$ refutes full contact. No such witness is claimed here.

The contact criterion is an application of convex separation and a one-sided envelope argument. For related sensitivity principles see [Danskin's theorem](https://www-sop.inria.fr/members/Pierre.Bernhard/publications/berrap95.pdf#page=1). The transition, cubic order and contact test are proposed hand results for this Fourier problem. Historical priority remains undetermined.

## 5. Exact discrete ceiling and checks

For even $N\ge4$ with $L=\pi$, the corresponding ceiling and minimum budget to reach it are
$$
 H_N=\frac2N\cot\frac{\pi}{N},\qquad
 b_N=\max\left(0,\frac{1-\sqrt{1-H_N^2}}2-\frac1N\right).
$$
Indeed in (1) the positive multiples of $N$ have cosine moment one. Subtract their compulsory cost. The resulting ceiling equals the uniform grid mean of $|\sin|$, which is $H_N$ by summing sines. Equality requires zero mass on the open lower half and vanishing of every even moment except multiples of $N$. The law folded modulo $\pi$ must be uniform. Thus each interior upper point has mass $2/N$ and the endpoints have weights $1/N+c,1/N-c$ respectively. At odd orders $1\le j<N$ one has cosine moment $2c$ by pairing points and sine moment $(2/N)\cot(\pi j/N)$ by geometric summation. The first disk is again strongest and the stated minimum follows.

[SignedArc.lean](SignedArc.lean) checks eight elementary steps, including all three disk estimates in the reflection argument, the displacement bound, cubic factor and penalty identities. The Fourier analysis, measure compactness, envelope formula and grid proof remain hand arguments. Run **python3 -B -W error drift_signed.py** with NumPy 2.2.5. [This diagnostic](drift_signed.py) checks seven finite grids and computes 100,000 moments of each of four reflected laws directly from interval midpoints and widths. The sample checks cannot prove the infinite constraints.
