# How many jump lengths does an efficient network need?

**There is no uniform finite bound**, even for diagonal caps arbitrarily close to one half. In fact the minimum number of jumps tends to infinity for a full-measure set of ways of approaching this threshold. This concerns the *limiting efficiency problem*. It does not assert an infinite optimizer for a particular interior cap.

Two dominant jump lengths appear near this threshold. A much smaller part of the law must protect against many different frequencies at which those two jumps would point almost exactly the wrong way. We find the precise first correction to the optimal value and a unique limit for the distribution of these additional jumps after weighting and folding. A pair of elementary Fourier series turns the infinite list of tests into a sharp inequality.

## 1. Statement

The [global network inequality](drift-global.md) uses the line optimum $C(M)$, the maximum of $\int (2x-x^2)\,d\sigma$ among positive measures of mass at most $M$ with
$$
 \left|\int(1-e^{-itx})\,d\sigma(x)\right|\le 1\qquad(t\in\mathbb R).
$$
Use the **continuous** [envelope parametrization](drift-resonance.md) for all sufficiently small $r>0$,
$$
 \sin s=r\sin(rs),\qquad 5\pi/6<s<\pi,\qquad
 D=\cos(rs)-\cos s,\quad M=M(r)=1/D,\quad E=M(1-r^2).
$$
Use the phase $\xi=1/r-1\bmod 2$ and the even two-periodic functions
$$
 d(x)=\operatorname{dist}(x,2\mathbb Z),\qquad b(x)=d(x)(2-d(x)),\qquad
 \Phi(\xi)=2\sum_{m\ge1}\frac{b(m\xi)}{m^4}.
$$

**Theorem.** As $r\downarrow0$,
$$
 \boxed{\quad \frac{E-C(M)}{M r^6}=\Phi(1/r-1)+o(1).\quad} \tag{1}
$$
This describes the leading gap on the whole interval between consecutive two-jump solutions. It sharpens the order estimate $E-C=O((M-1/2)^3)$. For every sequence with $\xi\to\xi_0$ modulo two, draw $X$ from an optimizer divided by its mass $M$. Set $U=(X-1)/r$. Then $U$ converges in law to equal masses at $\pm1$, and the following finite measures on the nonnegative axis converge weakly:
$$
 \boxed{\quad
 \mathbb E\left[\frac{(U^2-1)^2}{r^2}\delta_{|U|}\right]
 \ \longrightarrow\
 \sum_{n\ge1}\frac{2 b(n\xi_0)^2}{n^2}\,\delta_{1-d(n\xi_0)} .\quad} \tag{2}
$$
Both conclusions about the law hold also for feasible full-mass measures supported on a fixed compact set with score deficit $o(r^6)$ from $C(M)$. The sign of an individual additional jump relative to the center $1$ is lost in (2).

If $\xi_0/2$ has reduced denominator $q$, every such sequence eventually requires at least $2+\lfloor q/2\rfloor$ distinct jumps. For irrational $\xi_0$ the number tends to infinity. In particular with $r=1/(2j+1+\xi_0)$ the unboundedness holds for every fixed irrational phase. Conversely the [odd](drift-resonance.md) and [even](drift-even.md) exact solutions are consistent with $q=1,2$ respectively.

## 2. A tight family of weighted measures

Write the probability law as $\sigma/M$, and put $Y=X-1$. The upper certificate at $s$ gives the identity
$$
 \Delta:=\frac{E-\int(2x-x^2)\,d\sigma}{M}
 =\mathbb E B_r(Y)+\lambda\big[D-\mathbb E(\cos(sY)-\cos s)\big],\tag{3}
$$
where
$$
 \lambda=\frac{2r}{s\sin(rs)},\qquad
 B_r(y)=y^2-r^2+\lambda(\cos(sy)-\cos(sr)).
$$
Both terms are nonnegative by the disk at $s$ and the [envelope proof](drift-resonance.md). On a fixed compact interval $B_r(y)/(y^2-r^2)^2$ is bounded below by a positive constant for small $r$, extending across the double zeros. Near $(r,y)=(0,0)$ this ratio tends to $\pi^2/12$. Indeed $B_r$ is the Taylor remainder after the linear term in the variable $y^2$ of $\lambda\cos(s\sqrt{y^2})$ about $r^2$. Away from zero its limit before division is $y^2-2(1-\cos(\pi y))/\pi^2>0$.

For an optimizer, $X$ is in $[-1,3]$ and $\Delta=O(r^6)$ by the odd secants in the envelope proof. The same order holds under the stated near-optimality assumption. Hence
$$
 \mathbb E(U^2-1)^2=O(r^2),\qquad
 \mathbb E(U^2-1)=\Delta/r^2=O(r^4).
$$
The second estimate is an identity from the objective. Equal limiting weights follow also for near optimizers. The complex disk and (3) make the component perpendicular to its test direction $O(r^3)$, so $\mathbb E\sin(sY)=-\sin s+O(r^3)$, by multiplying the defect by $e^{is}$. Thus $\mathbb E U=O(r)$ using the bounded third absolute moment.

The measures $\nu_r$ on the left of (2) have bounded total mass. First extract a subsequential limit $\nu$ on the compactification $[0,\infty]$. We will rule out mass at infinity by matching costs. In particular
$$
 \liminf \Delta/r^6\ge(\pi^2/12)\nu([0,\infty)) . \tag{4}
$$
This follows by restricting (3) to bounded $|U|$ and exhausting the finite axis.

## 3. Necessary constraints from remote frequencies

Fix $m\ge1$. Choose an integer $l$ with $l+m$ odd and $|\delta|=|l-m/r|$ smallest. Then $|\delta|=1-d(m\xi)$. At $t=\pi l$ the real-part test gives
$$
 \mathbb E[1-\cos(m\pi(U-1)+\pi r\delta U)]\ge2-D
 =\pi^2 r^2/2+O(r^4).
$$
The linear term in the angle increment has expectation $O_m(r^3)$ since
$$
 u\sin(m\pi(u-1))=\tfrac{m\pi}{2}(u^2-1)+O_m((u^2-1)^2)
$$
on the real line by matching value and derivative at $\pm1$. The quadratic coefficient $\mathbb E[U^2\cos(m\pi(U-1))]$ tends to one by the fourth moment bound. The cubic remainder is $O(r^3)$. Consequently the limiting measure satisfies
$$
 \int K_m\,d\nu\ge b(m\xi_0),\qquad
 K_m(u)=\frac{2[1-\cos(m\pi(u-1))]}{\pi^2(u^2-1)^2},\quad
 K_m(1)=m^2/4,\quad K_m(\infty)=0. \tag{5}
$$
These are continuous functions on the compactification. We used the evenness of their numerators on the full real axis.

## 4. Solving the limiting problem

Two absolutely convergent Fourier series, obtained by integration twice and four times on $[0,2]$, are
$$
 b(x)=\frac4{\pi^2}\sum_{n\ge1}\frac{1-\cos(n\pi x)}{n^2},\qquad
 b(x)^2=\frac{48}{\pi^4}\sum_{n\ge1}\frac{1-\cos(n\pi x)}{n^4}. \tag{6}
$$
It follows that
$$
 \frac{24}{\pi^2}\sum_{m\ge1}K_m(u)/m^4
 =\frac{b(u-1)^2}{(u^2-1)^2}\le1
$$
on the finite axis, with equality precisely on $[0,1]$. At one this follows by the series for $K_m(1)$ or dominated convergence. For $1<u<2$, $b(u-1)=(u-1)(3-u)<u^2-1$, and for $u\ge2$ the inequality is strict as well. The sum is zero at infinity. Integrate and use (5). Combined with (4) this gives the lower bound $\Phi(\xi_0)$ on $\liminf\Delta/r^6$.

The candidate $\nu_*$ on the right of (2) is supported on $[0,1]$. Its $K_m$ integral is exactly $b(m\xi_0)$ by the first series in (6). Terms with $b(n\xi_0)=0$ vanish in both expressions. Thus its mass equals $12\Phi(\xi_0)/\pi^2$.

Equality in the mass bound forces support on $[0,1]$ for the finite part and equality in every test. There is only one possible finite part. Indeed, put $K_0=0$ and take $K_{m+1}-2K_m+K_{m-1}$ for $m\ge1$. This equals $2K_1(u)\cos(m\pi(u-1))$, including at one. Thus all cosine moments of $K_1\nu$ on $[0,1]$ are prescribed, including its mass. Polynomials in $\cos(\pi(u-1))$ are dense there, and $K_1$ is continuous and strictly positive.

## 5. Realizing the bound along rational phases

The difficult point in translating (5) back is that the original disks apply at **every real frequency**. We first keep a rational phase $x$ fixed with $x/2$ of reduced denominator $q$. Take $h=1/(2j+1+x)$, $j\to\infty$. Write $u_n=1-d(nx)$. On $[0,1]$ put weights
$$
 w_n=2(1+\sqrt h)h^2/n^2\quad(n\ge1)
$$
at $u_n$ and the remaining weight at one. There are only finitely many distinct locations. Let $V$ have this distribution. Conditionally on $V$, take the jump $X=1\pm hV$ with probabilities $(1\mp hV)/2$. The defect per unit mass is
$$
 Z(t)=1-e^{-it}(A(t)+iB(t)),\quad
 A=\mathbb E\cos(hVt),\qquad B=\mathbb E[hV\sin(hVt)] .
$$
We show the maximum of $|Z|$ is at its first peak $s_h$ near $\pi$ for all large $j$. Its value is
$$
 D_h=A(s_h)-\cos s_h,\qquad \sin s_h=B(s_h),\qquad
 s_h=\pi-\pi h^2+O(h^4),\qquad D_h=D(h)+O(h^4).
$$
The expansions and the unique local peak follow by the derivative formula
$$
 (|Z|^2)'=2\mathbb E[(1-h^2V^2)\cos(hVt)]\,(\sin t-B(t)).
$$
Here $V=1$ except with probability $O(h^2)$ and $\sin t-B(t)$ is strictly decreasing near $\pi$.

The period $q\pi/h$ is exact since $q u_n\equiv q\bmod 2$ and $q/h\equiv q\bmod 2$. At any global maximum the modulus is at least $2-O(h^2)$. Consequently $ht=m\pi+O(h)$ by $|B|\le h$, $A=\cos(ht)+O(h^2)$. Reducing by periods, take $m\in\{0,\ldots,q-1\}$. The first factor in the derivative is bounded away from zero there, so $\sin t=B(t)=O(h^2)$, using $\sin(ht)=O(h)$ on the dominant term. Thus $t=l\pi+O(h^2)$ with $l+m$ odd and $\delta=l-m/h=O(1)$. At this critical point the modulus equals $|A-\cos t|$, giving
$$
 |Z(t)|=2-\frac{\pi^2h^2}{2}\big[\delta^2+(1+\sqrt h)b(mx)\big]+O_x(h^3). \tag{7}
$$
Indeed expand the main cosine at $m\pi$. For all the added terms use their value at $ht=m\pi$ with error $O(h)$ before multiplication by the total $O(h^2)$ weight, then use (6). The constants are uniform with $x$ fixed.

As $\delta^2\ge 1-b(mx)$, the extra factor $1+\sqrt h$ excludes all $m\ne0$, for which $b(mx)>0$ on this finite list. For $m=0$ only $l=\pm1$ can maximize, giving the asserted peak and its conjugate. For $q=1$ all added weights already coincide with the main one, so the same argument applies.

Use mass $M_h=1/D_h$, and define $r$ by $M(r)=M_h$. Since $M(r)=1/2+\pi^2r^2/8+O(r^4)$ with analytic dependence on $r^2$, $r=h+O(h^3)$. The first peak lies within $O(h^4)$ of $s(r)$. Hence the test slack in (3) is $O(h^8)$ by Taylor expansion of the projection of $Z$ at $s(r)$ in the rotating direction $-e^{-it}$, namely $A(t)-\cos t$, stationary at $s_h$. For the term $\mathbb E B_r(Y)$, the main atom $|Y|=h$ contributes $O(h^8)$. The remaining terms have total weight $O(h^2)$ and $|Y|\le h$. Uniform Taylor expansion and summability therefore give
$$
 \Delta/r^6\ \longrightarrow\ \frac{\pi^2}{12}
 \sum_{n\ge1}\frac{2(1-u_n^2)^2}{n^2}=\Phi(x).
$$

## 6. Interpolation and the support conclusion

Let any sequence of $r$ have phase converging to $\xi_0$, choosing real representatives tending to it. Choose fixed rational phases $x_-<\xi_0<x_+$ arbitrarily close. In each period use the two constructions of section 5 with the corresponding integer $j$. Their actual caps bracket $M(r)$ eventually, since the phase offsets are fixed and the constructed shifts in $r$ are only $O(r^3)$. The width in caps is at most $O(r^3(x_+-x_-))+O_{x_\pm}(r^4)$. Mixing is feasible. The function $E$ has bounded second derivative in the cap at $1/2$ by analyticity in $r^2$. Thus the interpolation penalty divided by $M r^6$ has limsup at most a fixed constant times $(x_+-x_-)^2$. Taking the rational phases to $\xi_0$ gives the matching upper bound by continuity of $\Phi$. This proves (1).

The uniform positive lower bound for $B_r(y)/(y^2-r^2)^2$ on the fixed support from section 2 now excludes escape of weighted mass to infinity. Indeed bound the ratio near $y=0$ from below by $\pi^2/12-\epsilon$ and everywhere else by a fixed smaller positive constant. On the compactified axis pass to the limit first with any fixed finite cutoff in $|U|$ and then let it tend to infinity. Any escaped mass would cost extra above the matched lower bound. This proves (2) by the uniqueness argument in section 4.

For rational $\xi_0/2$ there are $\lfloor q/2\rfloor$ distinct points in (2) having positive weight, all strictly below one. For irrational phase there are infinitely many, dense in $[0,1]$. Take disjoint neighborhoods of any finite subset below one. Weak convergence forces positive weight in each eventually. Two further jumps are needed near $U=\pm1$ by the unweighted convergence. This proves the claimed support bounds.

## 7. The slope jumps of the phase profile

At every irrational phase the derivative is the absolutely dominated series
$$
 \Phi'(x)=-8\sum_{m\ge1}\frac{\{mx/2\}-1/2}{m^3}.
$$
Here braces denote fractional part. Each summand of the original series is Lipschitz with constant $4/m^3$, so the one-sided derivatives also pass term by term. At $x/2=p/q$ in lowest terms the derivative jumps **up** by $8\zeta(3)/q^3$ since exactly the multiples of $q$ have a jump. These are familiar features of [Davenport series, Durand and Jaffard, sections 1–2](https://arxiv.org/pdf/1205.2343). Equivalently, on the real line in distributions,
$$
 \Phi''=-4\zeta(2)\,dx+
 8\zeta(3)\sum_{q\ge1}\ \sum_{\substack{p\in\mathbb Z\\(p,q)=1}}q^{-3}\delta_{2p/q}.
$$
This follows by summing the piecewise quadratic second derivatives, with locally finite variation since $\sum m/m^3$ converges. The Fourier identities in section 4 are the periodic Bernoulli expansions [DLMF 24.8.1](https://dlmf.nist.gov/24.8#E1).

In particular a worst phase for the leading loss exists by continuity and **must be irrational**. More quantitatively, at a maximum $x$ and a reduced rational phase $y=2p/q$,
$$
 |x-y|\ge\frac{\zeta(3)}{\zeta(2)q^3}.
$$
Indeed follow the line in the direction of $y$ for a distance $2a$ with $a=|x-y|>0$. The initial derivative is zero. Integrating the second derivative gives an increase at least $-8\zeta(2)a^2+8\zeta(3)a/q^3$, retaining only the jump at $y$. This proves the bound. The assertion concerns the leading profile, with no uniqueness claim for its maximizers.

The jumps of a limiting profile alone would allow smooth transitions at finite scale. The [corner-width argument](drift-corners.md) separately constructs actual corners accounting for their full leading size.
