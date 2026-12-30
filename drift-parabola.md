# A sharp parabola for directed networks

**What slows a rotation down?** Let a normalized network have complex numerical value $x+iy$. The vertical coordinate measures rotation and the horizontal coordinate measures dissipation. The norm bound alone does not force any dissipation. The sign of the edge weights forces at least $\pi y^2/4$, even if the dimension is unlimited. Circulant networks approach this precise coefficient. There is also an explicit positive fourth-order correction.

## 1. Statement

Let $B$ be real with nonpositive off-diagonal entries and positive semidefinite symmetric part. Put $w(B)=\sup_{\|v\|=1}|v^*Bv|$ using complex vectors. Then for every unit vector $v$,
$$
  \boxed{\quad |\operatorname{Im}(v^*Bv)|^2
  \ \le\ \frac{4}{\pi}\, w(B)\operatorname{Re}(v^*Bv).\quad} \tag{1}
$$
The inequality is strict at nonzero imaginary part. The coefficient is sharp even for eigenvalues of balanced directed circulant Laplacians and even with the spectral norm in place of $w$. Thus (1) also controls generator eigenvalues after changing the sign and using the stationary inner product for chains with a strictly positive stationary law.

Write $C=2/\pi$ and normalize to $w(B)\le1$. In the [closed numerical region](drift-proof.md) put $h=|y|/C$ and $c=1/6-C/8$. The stronger estimate is
$$
  2x\ \ge\ C h^2+\frac{(cC-2/81)h^4}{1-ch^2} . \tag{2}
$$
In particular, at each small height the left endpoint satisfies
$$
 x_{\min}(y)=\frac{\pi}{4}y^2+O(y^4).
$$
[The next term oscillates](drift-oscillation.md). Its upper limit is explicit. The constant $C$ solves a different extremal problem from the maximum height $\Gamma$. No numerical certificate for $\Gamma$ enters this hand proof.

## 2. A sharp moment inequality on the line

For a probability $\mu$ on $\mathbb R$ use
$$
 z(t)=\int (1-e^{-itx})\,d\mu(x).
$$
Assume $|z(t)|\le1$ for every real $t$. If $m_j=\int x^j\,d\mu(x)$ and the second moment is finite, then
$$
 2m_1-m_2\le C,\qquad m_1^2\le C m_2. \tag{3}
$$
There is a unique probability attaining the first bound. For $a=\pi/2$, its density on $0<x<2$ is
$$
 f(x)=\frac{a}{2}\,(2-x)\frac{J_1(a\sqrt{x(2-x)})}{\sqrt{x(2-x)}}. \tag{4}
$$
It is zero outside. The equality cases for the second bound with $m_2>0$ are all its nonzero real dilations. Indeed the constraints survive arbitrary dilation, and maximizing $2s m_1-s^2m_2$ in $s$ gives the ratio. An optimizer of the first must have $m_1=m_2=C$.

### Realizing the bound

Use the elementary identity
$$
 \int_0^r J_0(a\sqrt{r^2-s^2})\cos(ts)\,ds
 =\frac{\sin(r\sqrt{t^2+a^2})}{\sqrt{t^2+a^2}} .
$$
For example average $\exp(i r(t u_3+a u_1))$ on the unit sphere in three dimensions. Rotating the axis gives the right side divided by $r$. Conditioning on the uniform third coordinate and using the angular integral of $J_0$ gives the left side divided by $r$. The identity extends to complex parameters by power series.

Put $U=\sqrt{t^2+a^2}$. Differentiate in $r$ at 1 for $\cos U$ and integrate by parts for $it\sin U/U$ using the equivalent integral on $[-1,1]$ with $e^{its}/2$. Their sum is
$$
 e^{it}-\frac a2\int_{-1}^1 e^{its}(1+s)
     \frac{J_1(a\sqrt{1-s^2})}{\sqrt{1-s^2}}\,ds .
$$
Multiplying by $e^{-it}$ shows that (4) has
$$
 z(t)=e^{-it}\left(\cos U+it\,\frac{\sin U}{U}\right).
$$
Here $z(0)=0$ gives mass one. The density is positive inside by the alternating series for $J_1(v)$, whose first two terms $v/2-v^3/16$ have positive sum for $0<v\le a$. For real $t$,
$$
 |z(t)|^2=1-a^2(\sin U/U)^2,\qquad
 z(t)=it/a+t^2/(2a)+O(t^3)\quad(t\to0).
$$
Thus the law is feasible with both moments equal to $C$. Its positive contacts are precisely
$$
 b_j=j\pi,\qquad t_j=\sqrt{b_j^2-a^2},\qquad
 w_j=z(t_j)=(-1)^j e^{-it_j},\qquad j=1,2,\ldots .
$$

### A matching upper bound

Set
$$
 \lambda_j=\frac{4b_j^2}{a(b_j^2-a^2)^2},\qquad
 D(x)=\sum_{j\ge1}\lambda_j
 \operatorname{Re}\big(\overline{w_j}(1-e^{-it_jx})\big).
$$
We will prove
$$
 \sum_j\lambda_j=C,\qquad D(x)\ge 2x-x^2,
 \quad\text{with equality exactly on }[0,2]. \tag{5}
$$
Integration immediately proves (3). The series converges absolutely and uniformly.

The key is a positive change of frequencies. Start with
$$
 H(r)=r\sin(ar)/a-\cos(ar)/a^2.
$$
Its even period-two extension $H_0$ from $[0,1]$ has Fourier expansion
$$
 H_0(r)=\sum_{j\ge1}(-1)^j\lambda_j\cos(b_jr).
$$
Indeed the mean vanishes. For the other coefficients apply $-a^{-1}\partial_a-a^{-2}$ to $2(-1)^j a\sin a/(a^2-b_j^2)$ before evaluating at $\pi/2$. Evaluating at 1 gives the asserted sum of weights.

On $0\le r\le2$ define
$$
 (Tf)(r)=f(r)+ar\int_0^r
 \frac{I_1(a\sqrt{r^2-s^2})}{\sqrt{r^2-s^2}}f(s)\,ds .
$$
This bounded operator preserves inequalities since the kernel is nonnegative by its power series. In the sphere identity replace $a$ by $ia$ and differentiate in $r$. This gives
$$
 T[\cos(bs)]\,(r)=\cos(r\sqrt{b^2-a^2}).
$$
Applying $-a^{-1}\partial_b-a^{-2}$ at $b=a$, holding the operator fixed, yields $TH(r)=r^2-1/a^2$. The derivative at $b=a$ is interpreted by the power series. On $[0,1]$ we have $TH_0=TH$. For $r=1+u$, $0<u\le1$,
$$
 H(1+u)-H(1-u)=2u\cos(au)/a+2\sin(au)/a^2>0.
$$
Hence $TH_0<TH$ on $(1,2]$, with strictness already from the identity term.

For $r=|x-1|\le2$ the very definition of $D$ gives
$$
 D(x)=(TH_0)(1)-(TH_0)(r)\ \ge\ 1-r^2.
$$
For $r>2$, $D(x)\ge-2C>-3>1-r^2$. This proves (5).

### Why the law is unique

Any other optimum gives equality in (5) almost surely and in every supporting disk inequality, since all $\lambda_j>0$. Hence it is supported in $[0,2]$ and has the displayed values $w_j$. The centered transform $F(t)=\int e^{-it(x-1)}d(\mu-\mu_*)(x)$ of the difference from (4) vanishes at $\pm t_j$ and has a double zero at zero by equality of masses and means. Divide by the entire function $\sin(\sqrt{t^2+a^2})/\sqrt{t^2+a^2}$ whose zeros are simple and precisely $\pm t_j$.

The quotient is entire and at most linear in growth. Indeed on $|t|=(N+1/2)\pi$ one has $\sqrt{t^2+a^2}=t+O(1/|t|)$ with the branch near $t$. The modulus of the sine is bounded below by a fixed positive multiple of $e^{|\operatorname{Im}t|}$ for large $N$. For imaginary part of modulus at least one use the hyperbolic sine bound, and for smaller imaginary part the real part is within $O(1/N)$ of a half-integer multiple of $\pi$. Meanwhile $|F(t)|\le2e^{|\operatorname{Im}t|}$. The maximum principle and Cauchy estimates give a polynomial of degree at most one. Its double zero forces it to vanish. Fourier uniqueness finishes the argument.

## 3. Passing from integer to real tests

By the [phase reduction](drift-proof.md), $x+iy$ comes from a probability on angles $\theta\in[-\pi,\pi]$ with
$$
 x=\mathbb E(1-\cos\theta),\qquad y=\mathbb E\sin\theta,\qquad
 |\mathbb E(1-e^{-ik\theta})|\le1\quad(k\in\mathbb Z).
$$
Reflect if needed so $y\ge0$. Every cosine moment is nonnegative, so the Fourier series
$|\sin\theta|=2/\pi-(4/\pi)\sum_{j\ge1}\cos(2j\theta)/(4j^2-1)$ gives $y\le C$. Thus $h=y/C\le1$. The case $h=0$ is immediate.

Linear interpolation of $e^{-it\theta}$ between consecutive integers in $t$ costs at most $\theta^2/8$ by the second derivative bound. Apply a real unit functional to the complex error to use the scalar bound. Convexity of the disk then gives, for every real $t$,
$$
 |\mathbb E(1-e^{-it\theta})|\le1+\mathbb E\theta^2/8.
$$
Testing at $t=t_j/h$ and summing gives
$$
 h^2\mathbb E D(\theta/h)\le C h^2(1+\mathbb E\theta^2/8). \tag{6}
$$
We need to offset the interpolation error. The following inequality does so pointwise up to a small fourth-order term. For $0<h\le1$, $|\theta|\le\pi$, set $F_h(\theta)=2h\sin\theta-2(1-\cos\theta)$. Then
$$
 h^2 D(\theta/h)-F_h(\theta)\ \ge\
 \frac{h\theta^2}{6}\min(|\theta|,h)
 \ \ge\ \frac{h^2\theta^2}{6}-\frac{2h^4}{81}. \tag{7}
$$
The second step uses $\max_{0\le u\le1}u^2(1-u)=4/27$.

* On $0\le\theta\le2h$, (5) makes the difference $2h(\theta-\sin\theta)-\theta^2+2(1-\cos\theta)$. Taylor bounds give at least $h\theta^3(1/3-\theta^2/60-\theta/(12h))$. For $u=\theta/h\le1$ the parenthesis exceeds $1/6$. For $1\le u\le2$ the concave function $u/3-u^3/60-u^2/12$ is at least $1/6$ by the two endpoint values.
* Write $w_j=e^{i\delta_j}$ with $\delta_j=b_j-t_j=a^2/(b_j+t_j)\in(0,\pi/2)$. Then $t_j\sin\delta_j\le a^2/2$. Discarding the nonnegative cosine part in each summand gives $D(-v)\ge-(\pi/4)v$ for $v\ge0$. Also $D(2+v)=D(-v)$ by symmetry. On $2h\le\theta\le\pi$, $F'_h(\theta)\le-2h$ since $\tan(\theta/2)\ge h$ up to the endpoint. Thus the difference increases from its lower bound at $2h$ by at least $(2-\pi/4)h(\theta-2h)$. This covers $h^2(\theta^2-4h^2)/6$ since $2-\pi/4>\pi/3$.
* For $\theta=-v$, $0\le v\le\pi/2$, the contribution $2h\sin v$ covers $(\pi/4)hv$ by concavity. Moreover $2(1-\cos v)\ge4v^2/\pi^2\ge h^2 v^2/6$. For $\pi/2\le v\le\pi$ use $\delta_j\le a^2/\pi=\pi/4$, so $\cos\delta_j\ge1/2$ and $D(-v)\ge-C/2$. This suffices since $(4/\pi^2-1/6)v^2\ge 1-\pi^2/24>C/2$.

Combining (6) and (7) gives
$$
 2x\ge C h^2+c h^2\mathbb E\theta^2-2h^4/81 .
$$
Use $\mathbb E\theta^2\ge2x$ and rearrange to get (2). The correction is positive since $cC>2/81$.

## 4. Sharpness

Take $X$ with the density (4) and angles $\theta=sX$ modulo $2\pi$. The $k$th disk follows from the real test at $ks$. As $s\downarrow0$, $y=C s+O(s^3)$ and $2x=C s^2+O(s^4)$. Analyticity and the positive derivative at zero realize every small height and give the claimed expansion. Approximate each law by the feasible circulant grids of the phase reduction, to errors $o(s^2)$ in both coordinates. This proves sharpness for finite spectra in the supremum sense. Their norms are at most one. Replacing the unit upper bound by their actual norms can only increase the extremizing ratio.

## 5. Comparisons and checks

[Chruściński et al., Eqs. (40), (41) and (46)](https://arxiv.org/pdf/2504.07903#page=9) normalize classical generators using the maximum escape rate $\nu$, half their induced column-sum norm in the column convention. Uniformization gives the familiar eigenvalue disk $y^2\le 2\nu x-x^2$ for the sign-reversed generator. Their angular bound is $|y|\le x\cot(\pi/n)$ in dimension $n$. These bounds and (1) use different information. For example, on a directed cycle of even length with rate one, $w(B)=2$ in the stationary space while $\nu=1$. The escape-rate disk is stronger there. In the circulant sequence proving sharpness in (1), the numerical radius tends to one and the escape rate can be taken to tend to one, so (1) gives a strictly smaller coefficient at small $x$. To see the rate claim, choose the grids fine enough at each fixed $s$ that the stay-put mass tends to zero, using absolute continuity. The radius claim follows from (1) and the limiting ratio. [Cameron, Robertson and Wiedemann](https://thomasrcameron.com/pubs/RNR.pdf#page=3) study the numerical range restricted to the orthogonal complement of constants. For the nonzero circulant eigenvalues used here the corresponding Fourier vectors are already in that subspace.

Integral operators changing the frequency by a constant shift of its square are classical. See, for instance, [Kravchenko and Torba, §3.3](https://arxiv.org/pdf/1111.4449#page=17) for a related constant-potential kernel. The sphere integral above avoids relying on sign conventions in those kernels. The proposed contributions are the matching probability and supporting series, the sharp network inequality and the [failure of a fourth-order expansion](drift-oscillation.md). Priority remains unverified.

[Parabola.lean](Parabola.lean) checks thirteen statements. These include the Taylor estimates and the resulting polynomial loss on $0\le\theta\le2h$, the last algebra in (2) given the averaged inequalities, and two ingredients of the fourth-order argument. The analytic identities, dual construction, remaining angle intervals, integration and compactness arguments are hand proofs. Run **python3 -W error -B parabola_check.py** with NumPy 2.2.5 and SciPy 1.15.3 for [floating-point checks](parabola_check.py) of the transform, the supporting series, the pointwise angle estimates and the signed perturbation. No numerical output is used as a proof.
