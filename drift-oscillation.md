# The left boundary has no constant fourth-order term

The parabola describes the minimum dissipation at small angular velocity. A natural next step would be a Taylor expansion of the boundary. **The normalized fourth-order error does not converge.** Which integer Fourier tests fall close to a preferred sequence of real frequencies matters even in the closed region over all network sizes.

Use the notation of [the sharp parabola](drift-parabola.md), including $C=2/\pi$, $a=\pi/2$, the continuous law $\mu_*$ of (4), its frequencies $t_j$, multipliers $\lambda_j$ and supporting function $D$. Let $x_{\min}$ refer to the unrestricted closed region. Put
$$
 E(h)=\frac{2x_{\min}(Ch)-C h^2}{h^4},\qquad
 K=\frac{\pi^2+6}{3\pi^3}.
$$
Then
$$
 0<cC-2/81\ \le\ \liminf_{h\downarrow0} E(h)
 \ <\ \limsup_{h\downarrow0} E(h)=K,
 \qquad c=1/6-C/8. \tag{1}
$$
This is a hand proof. [The full phase formula](drift-phase.md) now gives the exact lower limit and resolves the oscillation at arbitrary sequences of heights.

## 1. The unique profile at small scales

For **any** sequence in the region with $y>0$ and $y^2/(2x)\to C$, let $\theta\in[-\pi,\pi]$ have any realizing angle distribution from the circle reduction. Set $h=y/C$. Then
$$
 h\to0,\qquad \mathcal L(\theta/h)\longrightarrow\mu_* \text{ in } W_2 .
$$
Here convergence means weak convergence together with convergence of second moments. This applies also to the phase-weighted distributions of nearly optimal networks.

Indeed the quartic bound in the linked proof forces $h\to0$, and $2x/h^2\to C$. We have $\mathbb E\theta^2\le(\pi^2/4)2x$ by the chord bound. Write $u=\theta/h$ and
$$
 G_h(u)=D(u)-F_h(hu)/h^2 .
$$
The linked inequalities (6) and (7) give $G_h\ge0$ on $|hu|\le\pi$ and $\mathbb E G_h(u)\to0$. Also
$$
 G_h(u)\ge-2C-2|u|+4u^2/\pi^2
$$
there. Hence the second moments outside a fixed sufficiently large interval go to zero. The laws are tight and every subsequential weak limit has convergence of both moments. The disk interpolation estimate shows that each such limit satisfies all real tests. The function $F_h(hu)/h^2$ converges locally uniformly to $2u-u^2$ and has absolute value at most $2|u|+u^2$. Its expectation goes to $C$. Thus every limit is the unique maximizer in (3) of the linked proof. This proves the assertion.

## 2. Nearly simultaneous integer contacts

Write $m_j$ for moments of $\mu_*$. Substitution into the formula for $z$ gives
$$
 z(s)=iCs+Cs^2/2-4i s^3/\pi^3+
 (1/(6\pi)-3/\pi^3)s^4+O(s^5),\qquad
 K=m_3/3-m_4/12 .
$$
The feasible angle laws $sX$, $X\sim\mu_*$, have $h=y/C=s+O(s^3)$ and $2x-y^2/C=K s^4+O(s^6)$, by parity. All small $h$ occur. Thus $\limsup E\le K$.

Choose $h\to0$ so that for each fixed $j$, the distance from $t_j/h$ to the nearest integer tends to zero. This uses simultaneous recurrence for each finite list and a diagonal choice. For example take $1/h$ to be an integer return time for the rotation by the first $N$ coordinates modulo one, within $1/N$ and at least $N$. Such times follow by partitioning the torus into boxes and subtracting two arbitrarily far apart visits to the same box.

At each height use a minimizing probability, which exists by compactness. Its profile converges as in Section 1. If $\eta_j$ is the fractional part of $t_j/h$, the interpolation estimate at that frequency costs only $\eta_j(1-\eta_j)\mathbb E\theta^2/2$. Consequently
$$
 \mathbb E D(u)\le C+
 \tfrac12\mathbb E\theta^2\sum_j\lambda_j\eta_j(1-\eta_j)=C+o(h^2)
$$
by summability. On compact subintervals of $(0,2)$ we have
$$
 G_h(u)/h^2\longrightarrow u^3/3-u^4/12
$$
uniformly, since $D(u)=2u-u^2$ there. Nonnegativity on the rest, weak convergence, and continuous cutoffs increasing to the interior give
$$
 \liminf\mathbb E[G_h(u)/h^2]\ \ge\ K .
$$
There is no endpoint mass. Since $\mathbb E F_h(\theta)/h^2=C-h^2 E(h)$, this forces $\liminf E(h)\ge K$ along the chosen sequence. It proves equality for the upper limit.

## 3. Freeing the first contact

We need a signed perturbation whose centered cosine transform changes just the first contact. The same change of frequencies supplies one. Replace $a$ by $ia$ in the operator $T$ of the linked proof, obtaining
$$
 (Sf)(r)=f(r)-ar\int_0^r
 \frac{J_1(a\sqrt{r^2-s^2})}{\sqrt{r^2-s^2}} f(s)\,ds,
 \quad S[\cos(ts)]\,(r)=\cos(r\sqrt{t^2+a^2}).
$$
Define a symmetric signed measure about $x=1$ on $[0,2]$ by
$$
 \int g(x)d\psi_0(x)=
 \int_0^1(2\cos(\pi r)-2/3)\,(Sg_e)(r)\,dr,
 \qquad g_e(s)=(g(1+s)+g(1-s))/2.
$$
It has a bounded density by Fubini with a continuous kernel. Its mass is zero since $S1=\cos(ar)$ and $\int_0^1 \cos(\pi r)\cos(ar)dr=1/(3a)$. Its centered transform $V_0(t)=\int e^{-it(x-1)}d\psi_0(x)$ is real and equals 1 at $t_1$, zero at every other $t_j$, by cosine orthogonality. Consequently
$$
 \int (2x-x^2)d\psi_0=\int D\,d\psi_0=\lambda_1 .
$$
The sign follows from the factor $-(-1)^j$ for the centered cosine in $D$.

Set $\beta=\lambda_1/(4C)$. Approximate $\psi_0$ in total variation by a bounded symmetric density $\psi$ of mass zero supported on a compact subinterval of $(0,2)$. Truncate the endpoints and correct the lost mass with a fixed symmetric interior bump. We can ensure
$$
 H=\int(2x-x^2)d\psi>\lambda_1/2,\qquad
 |V(t_j)|<\beta/4\quad (j\ge2),
$$
where $V$ is the centered transform of $\psi$. This is uniform in $j$ since the integrands in the transform have modulus one.

Take $s=t_1/(N+1/2)$ and, for a sufficiently small fixed $\epsilon>0$, set
$$
 \mu_s=(1-\epsilon\beta s^2)\mu_*+\epsilon\beta s^2\delta_0+
          \epsilon s^2\psi .
$$
For all large $N$ this is a probability because the base density is bounded below on the support of the perturbation. Use the law of the angle $sX_s$, $X_s\sim\mu_s$. We check all the disks. At $t=ks$ the new moment is
$$
 (1-\epsilon\beta s^2)z(t)-\epsilon s^2 e^{-it}V(t).
$$

* Near $t_1$, $|z(t)|\le 1-d(t-t_1)^2$ for some $d>0$ by the simple sine zero in the defect formula. Every sample is at least $s/2$ away. Choose $\epsilon\|\psi\|_{\rm TV}<d/4$.
* For sufficiently large $t$ and near every remaining positive contact we have $|V(t)|\le\beta/2$ by the Riemann–Lebesgue lemma and continuity. The factor $1-\epsilon\beta s^2$ suffices there.
* The remaining nonnegative frequencies lie in a compact set with uniform strict slack. Negative frequencies follow by conjugation.

Thus the circle law is feasible even though a real test has been relaxed. Taylor expansion with uniformly bounded support gives
$$
 h_s=y_s/C=s+O(s^3),\qquad
 2x_s-y_s^2/C=s^4\big[K-\epsilon(H-\beta C)\big]+O(s^6).
$$
The subtracted number is strictly positive. Minimization at these same heights proves the strict separation in (1). The positive lower bound follows directly from (2) of the linked proof.

## What this leaves open

The law in Section 1 controls the leading term for all near-extremizers of the ratio. At the next order an integer sampling effect survives the limit over network size. The [phase formula](drift-phase.md) identifies the minimizing spacings and gives the full fourth-order asymptotic. The boundary away from the origin remains open here. No statement about priority follows from this argument.
