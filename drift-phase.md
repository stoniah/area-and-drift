# The complete fourth-order oscillation of the left edge

There is a single explicit function of inverse height governing the next correction to the [sharp parabola](drift-parabola.md). It is almost periodic. Its range is determined exactly, and computing it to a prescribed accuracy only requires minimizing a **one-variable convex function**. This explains the [previously observed nonconvergence](drift-oscillation.md).

## 1. Statement

Normalize the complex numerical radius to at most one. In the closed unrestricted [network region](drift-proof.md) let $x_{\min}(y)$ be the least dissipation at rotation $y$. Write
$$
 a=\pi/2,\quad C=1/a,\quad K=(\pi^2+6)/(3\pi^3),\quad
 E(h)=\frac{2x_{\min}(Ch)-Ch^2}{h^4}.
$$
For $j=1,2,\ldots$ set
$$
 b_j=j\pi,\quad t_j=\sqrt{b_j^2-a^2},\quad
 P_j=a^2/b_j^2,\quad d_j=P_j(1-P_j),\quad
 \lambda_j=4b_j^2/(a t_j^4).
$$
Let $\rho(u)$ be distance to the nearest integer. The periodic $C^1$ function
$$
 f_P(u)=\tfrac12\left((1-P)\rho(u)^2-(\rho(u)-P/2)_+^2\right)
$$
increases from zero to $P(1-P)/8$ across each positive half-period. Define
$$
 L(v)=\min_{\alpha\in\mathbb R}
 \left(C\alpha^2+\sum_{j\ge1}\lambda_j f_{P_j}((v-\alpha)t_j)\right).
$$

**Theorem.** As $h\downarrow0$,
$$
 \boxed{ E(h)=K-L(1/h)+o(1). }\tag{1}
$$
In particular
$$
 \boxed{\liminf E(h)=\frac1{2\pi},\qquad \limsup E(h)=\frac{\pi^2+6}{3\pi^3}.} \tag{2}
$$
All intermediate values occur as subsequential limits. Along a sequence tending to zero the upper endpoint is reached precisely when $t_j/h$ tends to an integer modulo one for every fixed $j$. For the lower endpoint replace integer by half-integer. No rate for the little-oh in (1) is asserted.

The proof below is analytic. It uses the [explicit limiting law and supporting function](drift-parabola.md) and [convergence of rescaled steps](drift-oscillation.md). The hard points are that a noninteger frequency test can be estimated from its neighbors, and that perturbations at different contacts must respect the prescribed height. A scalar change of scale accounts for that coupling.

## 2. A scalar maximization

At one contact use a variable $B$ for the tangential change. For $0<P<1$, $d=P(1-P)$, put
$$
 \Phi_P(B,u)=\min_{\tau\in\mathbb Z-u}
 \frac{d\tau^2-2(1-P)B\tau-B^2}{2}
 =-\frac{B^2}{2P}+\frac d2\,\rho(u+B/P)^2 . \tag{3}
$$
Completing the square proves the second expression. One has
$$
 \max_B\Phi_P(B,u)=f_P(u),\qquad B_{\rm opt}=f'_P(u).
$$
Indeed for $0\le u\le1/2$ retain just $\tau=-u$ and $1-u$. For $u\le P/2$ the first quadratic is largest at $B=(1-P)u$ and the nearer integer in (3) is zero. For $P/2\le u\le1/2$ the two quadratics meet with opposite or zero slopes at $B=P(1/2-u)$, where the nearest integers tie. These candidates also solve the full problem. Use reflection and periodicity elsewhere. A change of variable gives
$$
 \Phi_P(B,u)-sB=\Phi_P(B+sP,u-s)+Ps^2/2 . \tag{4}
$$

For any phases $u_j$ modulo one define
$$
 \mathcal L(u)=\min_\alpha\left(C\alpha^2+\sum_j\lambda_j f_{P_j}(u_j-\alpha t_j)\right).
$$
This is continuous on the product of circles by uniform tail control and boundedness of minimizing $\alpha$. The minimum exists by coercivity. Using telescoping,
$$
 \sum_j t_j^{-2}=2/\pi^2,\qquad
 \sum_j\lambda_j t_j^2 P_j/2=C. \tag{5}
$$
The objective is convex since $f_P(u)+Pu^2/2$ is convex. In fact it is strictly convex. Any interval of $\alpha$ contains a subinterval on which some $(u_j-\alpha t_j)$ lies strictly within $P_j/2$ of an integer, by $t_j\to\infty$. The corresponding compensated summand is strictly convex there. Hence the full convex sum has no affine interval.

We will use the identity
$$
 \mathcal L(u)=
 \sup_{\substack{B\ \text{finitely supported}\\ \sum_j\lambda_j t_j B_j=0}}
 \sum_j\lambda_j \Phi_{P_j}(B_j,u_j). \tag{6}
$$
For the upper bound apply (4) with $s=\alpha t_j$ and sum. For the reverse, take the minimizer and set
$$
 B_j=f'_{P_j}(u_j-\alpha t_j)-\alpha t_j P_j .
$$
Termwise differentiation is valid since $|f'_P|\le P/2$. Stationarity and (5) give the required zero sum. These $B_j$ attain equality by (4) and are square summable. Truncate and correct the first entry to restore the constraint. This converges in $\ell_2$ because $(\lambda_j t_j)$ is square summable. The objective converges too by (3), since $\lambda_j/P_j$ is bounded and $\sum\lambda_jd_j<\infty$. Thus finite sequences suffice.

## 3. Necessity of the correction bound

Pass to an arbitrary sequence $h\downarrow0$ on which the phases $t_j/h$ converge modulo one to $u_j$ for every $j$. Take minimizing circle laws at height $Ch$. For an arbitrary fixed real $\alpha$ put $1/s=1/h-\alpha$. Write $X=\theta/s$ using $-\pi\le\theta\le\pi$, and let $\nu_s$ be its law. It converges in $W_2$ to the Bessel law $\mu_*$ by the [profile theorem](drift-oscillation.md), since $s/h\to1$ and $E(h)$ is bounded. Write
$$
 z_s(t)=\int(1-e^{-itx})d\nu_s(x),\quad z(t)=\int(1-e^{-itx})d\mu_*(x),
 \quad w_j=z(t_j)=(-1)^je^{-it_j}.
$$
Convergence is locally uniform through two derivatives, by truncation and uniform integrability of squares. The available disks have frequencies $ks$, $k\in\mathbb Z$. Interpolating between them gives $|z_s(t)|\le 1+O(s^2)$ uniformly, with constant controlled by $\mathbb E X^2/8$.

Use the earlier $D$ and $F_s(\theta)=2s\sin\theta-2(1-\cos\theta)$. Set $G_s(X)=D(X)-F_s(sX)/s^2$. The [pointwise loss estimate](drift-parabola.md) gives $G_s\ge0$. Also
$$
 \mathbb E D(X)\le C+O(s^2),\qquad
 \mathbb E F_s(sX)/s^2
   =C-C(1-h/s)^2-h^4 E(h)/s^2
   =C-s^2(E(h)+C\alpha^2)+o(s^2).
$$
Thus $\mathbb E G_s=O(s^2)$ and, by restricting to compact subintervals of $(0,2)$ as in the oscillation proof,
$$
 \liminf \mathbb E G_s/s^2\ge K . \tag{7}
$$
The real deficits in the contact directions obey
$$
 \sum_j\lambda_j|\operatorname{Re}(\overline{w_j}z_s(t_j))-1|=O(s^2). \tag{8}
$$
In fact their signed sum is controlled by the preceding expectations and their positive excesses are uniformly $O(s^2)$.

### Recovering one derivative from the even data

For every fixed $j$,
$$
 \operatorname{Re}(\overline{w_j}(z_s'-z')(t_j))=
 \operatorname{Im}(\overline{w_j}(z_s-z)(t_j))+O_j(s^2). \tag{9}
$$
To verify this let $r=x-1$. Subtract the term at the right from that at the left. What remains is $(-1)^j$ times the integral of $r\sin(t_jr)$ against $\nu_s-\mu_*$. We show this is $O_j(s^2)$.

First the expected distance of $X$ outside $[0,2]$, with the distance set to zero inside, is $O(s^2)$. Indeed on any bounded interval $G_s(x)=D(x)-(2x-x^2)+O(s^2)$ uniformly. The limiting excess vanishes inside and grows at least linearly just outside both endpoints by the explicit positive difference $H(1+v)-H(1-v)$ in the [supporting series proof](drift-parabola.md). Further out use strict positivity on compact sets and $G_s(x)\ge-2C-2|x|+4x^2/\pi^2$.

Now on $0\le r\le1$ the function $r\sin(t_jr)$ equals $Tg(r)$ with $g(r)=(t_j/b_j)r\sin(b_jr)$. This follows by differentiation of the cosine identity for the operator $T$ in the parabola proof. Subtract $q\cos(ar)$ from $g$ to give it mean zero on $[0,1]$. Its ordinary cosine series then has coefficients $c_l=O_j(l^{-2})$ by two integrations by parts. Applying $T$ gives
$$
 r\sin(t_jr)=q+\sum_{l\ge1} c_l\cos(t_l r),\qquad |r|\le1 .
$$
The series on the right is bounded everywhere and Lipschitz near $|r|=1$. Indeed up to $|r|=2$ it is obtained by applying $T$ to the even periodic reflection of a smooth function, plus $q$. This reflection is Lipschitz and the integral kernel and its first derivatives are bounded by the power series on that triangle. Outside $|r|\le1$ the replacement therefore costs at most a constant times the expected distance just estimated. For the series itself use (8), as $|c_l|\le C_j\lambda_l$. This proves (9).

### Neighboring disk tests

For a fixed $j$ put
$$
 \overline{w_j}z_s(t_j)=1+s^2 A+i s B.
$$
Both $A$ and $B$ stay bounded by (8) and the uniform interpolated disk bound. From the explicit $z$ one has
$$
 \overline{w_j}z'(t_j)=-iP_j,\qquad
 \operatorname{Re}(\overline{w_j}z''(t_j))=-P_j .
$$
The second identity follows also from $(|z|^2)''(t_j)=-2d_j$. At a sampled frequency $t_j+s\tau$, for bounded $\tau\in\mathbb Z-t_j/s$, Taylor expansion using (9) gives
$$
 |z_s(t_j+s\tau)|^2
  =1+s^2\left[2A+2(1-P_j)B\tau+B^2-d_j\tau^2\right]+o(s^2). \tag{10}
$$
Consequently $\limsup A\le f_{P_j}(u_j-\alpha t_j)$. Indeed the minimizing integer in (3) stays bounded relative to $t_j/s$ since $j$ is fixed and $B$ is bounded. The upper bound on $A$ is uniform over all $j$ by interpolation, so summability yields
$$
 \limsup \frac{\mathbb E D-C}{s^2}\le\sum_j\lambda_j f_{P_j}(u_j-\alpha t_j).
$$
Combining with (7) and the expectation of $F_s$ gives
$$
 \liminf E(h)\ge K-C\alpha^2-\sum_j\lambda_j f_{P_j}(u_j-\alpha t_j).
$$
Minimizing the subtracted expression proves $\liminf E(h)\ge K-\mathcal L(u)$.

## 4. Building the perturbations

Fix a finitely supported $B$ as in (6). We will realize all its contributions through an arbitrary fixed index $J$ containing its support. The terms omitted tend to zero when $J$ grows. Use the same subsequence with phases tending to $u$.

### Tangential change at order one

There is a signed density $\sigma$ on $[0,2]$, odd about 1, with total mass and first moment zero and
$$
 (-1)^j\int\sin(t_j(x-1))d\sigma(x)=B_j
$$
for every $j$. For any test $g$ put $g_o(r)=(g(1+r)-g(1-r))/2$. Use
$$
 (S_o f)(r)=f(r)-a\int_0^r
 \frac{vJ_1(a\sqrt{r^2-v^2})}{\sqrt{r^2-v^2}} f(v)\,dv .
$$
Integration by parts in the sphere identity gives
$S_o[\sin(tv)]\,(r)=t\sin(r\sqrt{t^2+a^2})/\sqrt{t^2+a^2}$.
Define
$$
 \int g\,d\sigma=\int_0^1
 \left(\sum_{j\le J}2(-1)^j B_j(b_j/t_j)\sin(b_j r)\right)
 (S_o g_o)(r)\,dr .
$$
Sine orthogonality gives the desired values. Since $S_o[v]\,(r)=\sin(ar)/a$, the first moment is
$$
 -2\sum_j B_j b_j^2/t_j^3=-(a/2)\sum_j\lambda_j t_j B_j=0.
$$
The density is smooth on the two closed half-intervals by Fubini with a smooth kernel. It vanishes at both outer endpoints, by the sine factors at 1 and the vanishing integration length there. It also vanishes at the center since the kernel has a factor $v$. Thus it is bounded in absolute value by a constant times the Bessel density, which vanishes only linearly at the right endpoint and is positive up to the left endpoint from inside. Its transform and the derivative of its transform are $O((1+|t|)^{-2})$ by integration by parts twice, including possible one-sided derivative jumps.

### Radial change at order two

Set $A_j=\Phi_{P_j}(B_j,u_j)$ for $j\le J$ and zero otherwise. Choose $\beta>0$ arbitrarily small. We can find a bounded symmetric signed density $\psi$ of mass zero supported on a compact subinterval of $(0,2)$ with
$$
 \left| -(-1)^j\int\cos(t_j(x-1))d\psi(x)-A_j \right|<\beta/4
 \quad\text{for all }j .
$$
Use the even operator $S$ in [Section 3 of the oscillation proof](drift-oscillation.md) against the test weight $\sum_{j\le J}-2(-1)^j A_j\cos(b_jr)+q$. Choose the constant $q$ to make the weight orthogonal to $\cos(ar)$, ensuring mass zero. The cosine identity gives the prescribed values exactly before truncation. Approximate in total variation as in that proof. Since $\psi$ is symmetric and has mass zero, its first moment also vanishes.

Use
$$
 \mu_h=(1-\beta h^2)\mu_*+\beta h^2\delta_0+h\sigma+h^2\psi .
$$
This is a probability for small $h$. Choose a scale $\ell=h+O(h^3)$ such that $\theta=\ell X_h$ has $\mathbb E\sin\theta=Ch$, where $X_h$ has law $\mu_h$. This follows by the mean value theorem since at $\ell=h$ the error is $O(h^3)$ and the derivative tends to $C>0$ uniformly near zero. In particular $t_j/\ell$ has the required limiting phase for each fixed $j$.

### All sampled disks hold

Write $Z_h(t)$ for the moment function of $\mu_h$, $z_\sigma(t)=-\int e^{-itx}d\sigma$ and likewise for $\psi$. At a fixed contact the first-order change in the rotated moment is $iB_j$ by symmetry. Its derivative has real part $B_j$ by oddness, exactly as in (9). The second-order real part is at most $A_j-3\beta/4$. Thus (10) with scale $h$ gives strict slack for sampled frequencies within bounded multiples of $h$ of a fixed contact, since $\ell/h\to1$ and the limiting offsets belong to $\mathbb Z-u_j$. This uses $A_j\le\Phi_{P_j}(B_j,u_j)$ also for $j>J$, where $B_j=0$.

For completeness, near any fixed contact at distance $r$ the unperturbed squared modulus is at most $1-c_j r^2$ for some $c_j>0$. The linear perturbation to the squared modulus is $O_j(h r)$ because it is tangential at the contact. Remaining terms are $O_j(h^2)$ uniformly there. Thus any violations approaching a fixed contact would be within bounded multiples of $h$, already excluded. On compact sets away from the contacts the unperturbed inequality is uniformly strict.

To control **unbounded frequencies**, for $t$ large and positive take $r$ to be the distance to the nearest $t_j$. The defect formula and $\partial_t\sqrt{t^2+a^2}\to1$ imply
$$
 |z(t)|\le 1-c r^2/t^2,\qquad
 |z_\sigma(t)|\le C_1 r/t^2,\qquad |z_\psi(t)|\le\beta/4.
$$
Here $c>0$ is fixed. The second bound uses zero samples beyond $J$ and the derivative decay above. The third follows from the Riemann–Lebesgue lemma. For small $h$ this gives
$$
 |Z_h(t)|\le 1-3\beta h^2/4+
   \big(-c r^2/2+C_1 h r\big)/t^2\le 1
$$
by taking the fixed frequency cutoff large enough. Conjugation handles negative frequencies. This covers all samples $t=k\ell$.

### Cost at the prescribed height

Both the mass and the first moment of $\sigma$ vanish. Oddness then gives zero second moment as well. Write $H_\psi=\int(2x-x^2)d\psi$. By (5) of the parabola proof,
$$
 |H_\psi-\textstyle\sum_j\lambda_j A_j|\le \beta C/4 .
$$
Taylor expansion on the common bounded support, with $\ell=h+O(h^3)$, gives
$$
 \frac{2x-y^2/C}{h^4}=K-H_\psi+\beta C+o(1).
$$
Indeed the unperturbed first and second moments both equal $C$, and the linear change of $m_2-m_1^2/C$ at that law is minus the integral of $2x-x^2$ against the change in law. Let $\beta\downarrow0$, then $J\to\infty$ and use (6). This proves $\limsup E(h)\le K-\mathcal L(u)$ on the chosen subsequence.

Every sequence has a subsequence with convergent phases. Continuity of $\mathcal L$ therefore proves (1) with an error going to zero along all $h\downarrow0$.

## 5. The range and the two exact limits

One has
$$
 0\le \mathcal L(u)\le\sum_j\lambda_jd_j/8
 =\frac{1}{2a}\sum_j(t_j^{-2}-b_j^{-2})
 =\frac2{\pi^3}-\frac1{6\pi}.
$$
The first equality case requires all phases zero since $\alpha$ must then be zero. Attaining the upper bound requires every phase to be a half-integer by taking $\alpha=0$ in the minimum. Conversely, if all are half-integers the derivative vanishes at zero and convexity makes this the minimum. Compactness gives the two asserted sequence criteria.

These simultaneous phases can be approached. For each fixed finite list write $t_j=a\,m_j\sqrt{D_j}$ with $D_j$ squarefree and $m_j$ an **odd** positive integer, since $4j^2-1$ is odd. Distinct squarefree radicals are linearly independent over the rationals. For instance the products of distinct square roots of primes form a basis in the multiquadratic field. The standard induction adjoins one prime at a time. If its square root were already present it would be a simultaneous eigenvector of all previous sign changes, hence proportional over the rationals to one basis monomial, contradicting prime factorization. The continuous flow in the distinct coordinates $va\sqrt{D_j}$ is therefore dense modulo one. Equivalently, every nonconstant character has time average zero, which proves uniform distribution by trigonometric approximation. Visit small boxes near all zeros or all halves at arbitrarily large times, and then use a diagonal sequence. Repeated radicals cause no conflict since the multipliers are odd. Subtracting the upper value from $K$ proves (2). Continuity of $L$ gives all intermediate subsequential limits. It is uniformly almost periodic by uniform approximation with the finite-dimensional torus minima, using the summable tails of the series.

The result concerns the boundary **in the closure over all finite network sizes**. It does not determine the boundary at a fixed size, at a prescribed finite coloring parameter, or for heights bounded away from zero.

## 6. Reproduction and comparisons

The tail of the objective past $N$ is at most $1/(9\pi^3 N^3)$ uniformly in the phases and the shift. Indeed $\lambda_jd_j/8=a/(2b_j^2t_j^2)\le1/(3\pi^3j^4)$. Minimizing the truncated objective with the original quadratic term gives an underestimate with the same error bound.

[EdgePhase.lean](EdgePhase.lean) checks eight statements including the exact maximin in Section 2 for the fundamental half-period over all integer offsets, the shift identity, expansion of the second-order coefficient and the high-frequency square bound. The analytic passage to the limit and the infinite-dimensional perturbations are hand proofs. Run **python3 -W error -B edge_phase.py** with NumPy 2.2.5 and SciPy 1.15.3. The [script](edge_phase.py) checks the finite compensated saddle at random phases, the tail estimate and the odd density in physical coordinates. It evaluates the limiting function. Its printed fourth-order values are predictions from the theorem and do not involve solving the circle problem at a fixed height.

For context [Shapiro](https://optimization-online.org/wp-content/uploads/2008/07/2028.pdf) surveys discretization and optimality in semi-infinite programming with a finite-dimensional decision variable. Here the decision is a probability law, the active frequencies go to infinity and their relative offsets matter. [Krenedits and Révész](https://www.renyi.hu/~revesz/PtwLCA_JAT.pdf) study pointwise extremal problems for supported positive definite functions on groups. Our measure has an additional disk constraint at each tested frequency. These comparisons do not settle priority.
