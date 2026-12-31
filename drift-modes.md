# Can optimal jumps of bounded length have different laws?

In the [network extremum](drift-proof.md) the **angle** distribution is unique. An angle $t$ can represent an actual jump $t$ or $t-2\pi$. Is there any freedom left if we bound the jump by one turn in either direction and test every real frequency?

There is a mechanism for producing alternatives. List the positive integers where the optimal disk inequality is strict. Each **even distance** between successive entries gives a possible perturbation. The first three entries are $3,5,7$, so there are at least two such distances. Combining two perturbations cancels their least smooth part.

* **Unconditionally**, this produces nonzero perturbations of the centered construction which preserve every real-frequency disk inequality, for small amplitudes of either sign. At this stage the splitting of the density is allowed to be signed.
* **If the density is positive inside its arc and does not have deep troughs near the end**, as quantified in (4), the perturbed splittings are probabilities. Then there are infinitely many distinct optimal laws with jumps bounded by $2\pi$. This condition on the density is unproved.
* In the converse direction, under the separate full-contact hypothesis every such probability is determined by one real coefficient per even distance. In particular with finitely many even distances this is a finite-dimensional inverse problem. Not every choice of coefficients need give a probability or pass the disk tests.

The [previous exclusion](drift-reach.md) still applies. These perturbations do not decide if a smaller bound on the jump is possible.

## 1. Angles, jumps and a linear inverse

Use $dm(t)=dt/(2\pi)$ on the line. Let $f\,dm$ be the [unique optimal angle law](drift-unique.md) represented on $[0,T]$, $T<\pi$. Use the right limit at zero, so $f$ is continuous on the closed interval, $f(0)>0$, $f(T)=0$. Extend by zero off the interval. Use hats for transforms with sign $e^{-izt}$, checks for reflection and line convolution with $dm$. Set
$$
 Z=1-\widehat f,\qquad
 p=f+\check f-f*\check f,\qquad P(z)=1-Z(z)Z(-z)=\widehat p(z).
$$
Use the continuous representative of $p$ at zero. It is even and supported in $[-T,T]$. We have $P(0)=1$ and $P(n)\ge0$ at integers. The positive slack orders $S=\{n\ge1:P(n)>0\}$ start at $3,5,7$ by [the residue bounds](drift-residues.md). There are infinitely many.

For any actual optimal jump $X$ with $|X|\le2\pi$ and $|1-\mathbb E e^{-itX}|\le1$ at every real $t$, its reduction modulo $2\pi$ must give this $f$. There are no atoms. Write $h(t)=f(t)\mathbb E[X\mid X\bmod 2\pi=t]$. The density assigned to $t-2\pi$ is
$$
 g(t)=(t f(t)-h(t))/(2\pi),\qquad 0\le g\le f.
$$
The rest goes to $t$. Thus the conditional first moment determines the full splitting, and $h=0$ gives the [centered interpolation](drift-tails.md). If $H=\widehat h$, the change in the function $1-\mathbb E e^{-izX}$ relative to the centered splitting is
$$
 B(z)=\frac{e^{2\pi iz}-1}{2\pi}H(z).
$$

Write $P_X(t)=1-|1-\mathbb E e^{-itX}|^2$. At every integer
$$
 P_X(n)=P(n),\qquad P_X'(n)=Q(n),\qquad
 Q(z)=-i[H(z)Z(-z)-H(-z)Z(z)]. \tag{1}
$$
In particular $Q(n)=0$ on every active disk. The real odd entire function $Q$ is $-i\widehat q$ for
$$
 q=h-\check h-h*\check f+\check h*f
$$
supported on $[-T,T]$. On the positive interval the equation is
$$
 q(t)=h(t)-(Kh)(t),\qquad
 (Kh)(t)=\int_0^{T-t}\big[h(t+s) f(s)-f(t+s)h(s)\big]\,dm(s). \tag{2}
$$

**The inverse in (2) exists and is bounded on $L^2[0,T]$.** The kernel is bounded and thus gives a compact operator. If $q=0$, the meromorphic function $H/Z$ is even by (1). In the closed lower half-plane $Z$ is zero only at zero, by positivity of the angle and absolute continuity. That zero is simple by the positive first moment, so evenness makes this potential pole removable. By symmetry there are no other poles. The transform of an integrable density on $[0,T]$ tends uniformly to zero as $|z|\to\infty$ in the closed lower half-plane, by approximation by step functions. Hence the entire quotient tends to zero in both half-planes and vanishes by Liouville's theorem. This proves injectivity and the compact operator alternative gives the claim.

The inverse also works on the space of $C^2[0,T]$ functions vanishing at both ends. In fact $K$ preserves these endpoint values, and
$$
 (Kh)'(t)=\int_0^{T-t}\big[h'(t+s) f(s)+f(t+s) h'(s)\big]\,dm(s)
$$
when $h$ vanishes at both ends. In the second term change variables before differentiating. Differentiating once more gives the same integral as for $K$ applied to $h''$, plus
$[-h'(T)f(T-t)-h'(0)f(t)]/(2\pi)$.
The integrals of translated $f$ against bounded functions form an equicontinuous family by continuity of translations in $L^1$. The endpoint terms range over a bounded subset of a finite-dimensional space on bounded input sets. Thus $K$ is compact also in this space, and the same injectivity argument applies.

## 2. Constructing perturbations

For consecutive $m,n\in S$ with $n-m$ even, there are an odd number of intervening integers. Each forces a zero of $P$. Since $P$ is positive at both ends, count multiplicities to find an additional real zero $\omega\in(m,n)$, possibly an extra copy at an integer. Set $\lambda=\omega^2$. Then
$$
 Q_\lambda(z)=\frac{zP(z)}{z^2-\lambda}
$$
is entire and still vanishes at every active integer. It is $-i\widehat{q_\lambda}$ for the odd extension of
$$
 q_\lambda(t)=\int_t^T \cos(\omega(s-t))p(s)\,ds,\qquad 0\le t\le T .
$$
This integral uses ordinary $ds$. At zero its value is $\pi P(\omega)=0$. At $T$ both it and its first derivative vanish. The extension solves $q_\lambda''+\lambda q_\lambda=-p'$ distributionally, giving the transform identity with the indicated sign.

Choose finitely many distinct such $\lambda$, and real coefficients $a_\lambda$ summing to zero. Set $Q=\sum a_\lambda Q_\lambda$ and likewise $q$. The common term $-p'$ cancels, so $q''=-\sum a_\lambda\lambda q_\lambda$ is continuous. By (2) the unique $h$ is $C^2$ on the closed interval and zero at the ends. Distinct modes are linearly independent by dividing out $zP(z)$ and taking residues of the remaining rational functions. In particular choosing coefficients $1,-1$ at the first two gaps gives $h\ne0$.

### Every real-frequency constraint survives

Let $Z_0$ denote the response of the centered lift and let $P_0=1-|Z_0|^2$. We perturb it to $Z_0+\epsilon B$ with $B$ as in section 1. The interpolation identity gives
$$
 P_0(t)\ \ge\ \sum_{j\in\mathbb Z}
 \operatorname{sinc}^2(\pi(t-j)) P(j),\qquad
 \operatorname{sinc}(x)=\sin(x)/x .
$$
This follows by convexity of squared modulus. For nearest integer $n$, $r=t-n$, the terms at zero and $n$ show
$$
 P_0(t)\ge c\left(P(n)+r^2/(1+n^2)\right). \tag{3}
$$
If $n=0$, the same term bounds both, adjusting the constant.

Write $D(t)=-2\operatorname{Re}(B(t)\overline{Z_0(t)})$. At $n$, $D(n)=0$, $D'(n)=Q(n)$. Integrating twice by parts in $H$ and its first two derivatives gives $|B^{(j)}(t)|\le C/(1+t^2)$ for $0\le j\le2$. The moments are bounded for the centered lift, so $D''$ obeys the same estimate. Also $|Q(n)|\le C P(n)/(1+|n|)$ by the explicit formula, including the removable zeros at active integers. Taylor's inequality now yields
$$
 |D(t)|+|B(t)|^2\le C'\left(P(n)+r^2/(1+n^2)\right).
$$
Consequently $P_0+\epsilon D-\epsilon^2|B|^2\ge0$ on the entire real line for both signs of sufficiently small $\epsilon$. Every integer moment is unchanged. The estimate holds uniformly over bounded coefficient sets in any of these finite spans.

### When the splitting is positive

Here is a sufficient condition,
$$
 f(t)>0\quad(0\le t<T),\qquad
 \int_t^T f(s)\,ds\le C f(t)\quad(t\text{ close to }T). \tag{4}
$$
For instance, eventual monotonic decrease to zero suffices for the tail inequality. From (2) and the formulas above,
$$
 |q(t)|\le C\int_t^T f(s)\,ds,\qquad
 |h(t)|\le C'\int_t^T f(s)\,ds+C''\int_t^T |h(s)|\,ds .
$$
For the first bound use $|p(t)|\le f(t)+\|f\|_\infty\int_t^T f(s)\,dm(s)$ for $t>0$. Iteration of the second bound or the integral Grönwall inequality gives $|h(t)|\le C'''\int_t^T f(s)\,ds$. Near zero $h(t)=O(t)$ since $h(0)=0$. Combining with (4) and compactness in the middle gives $|h(t)|\le C t f(t)$. Since $t<\pi$, this ensures $0\le t f(t)-\epsilon h(t)\le 2\pi f(t)$ for all small $|\epsilon|$. We have genuine probabilities with the optimal score. If there are $d$ such gaps we obtain at least $d-1$ independent directions for finite $d$, and arbitrarily many for infinite $d$.

## 3. Why only even gaps occur under full contact

Assume a [summable optimal dual](drift-nonattainment.md) has zero slack throughout $[0,T]$. Use the [interlacing proof](drift-interlace.md) and [positive residues](drift-residues.md). In their notation $F$ is even, entire, bounded on the line and of type $\pi-T$. At each $n\in S$ one has $F(n)=(-1)^{n+1}\beta_n$ with $0<c\le\beta_n\le C$. Set
$$
 \mu_n=n^2\beta_n P(n),\qquad
 G(w)=\sum_{n\in S}\frac{\mu_n}{n^2-w},\qquad
 -\frac{\pi P(z) F(z)}{\sin\pi z}=-\frac2zG(z^2).
$$
The last identity uses the cancellation of the sum of the signed residues including zero under full contact. We have $\sum_{n\in S}\mu_n/n^2<\infty$ and $\sum_{n\in S}\mu_n=\infty$. The latter uses divergence of the second slack moment under this assumption. There is one simple zero $\lambda$ of $G$ between each successive pair of squared slack orders. In an odd-length gap the additional zero at $\sqrt\lambda$ belongs to $F$, and in an even-length gap to $P$. Gap lengths always refer to the original orders.

For any admissible probability on $[-2\pi,2\pi]$ attaining the maximum,
$$
 \sum_{n\in S}\frac{Q(n)^2}{P(n)}<\infty . \tag{5}
$$
Indeed $0\le P_X(t)\le 2\operatorname{Re}\mathbb E e^{-itX}$. The right side is integrable since the jump has bounded density and the real transform is nonnegative. Integrate first against $e^{-\epsilon t^2}$ and use the Gaussian integral to bound the result by a constant times the density bound, then use monotone convergence. The transform of $P_X$ has compact support by the bounded jumps. Convolving with a Schwartz function whose Fourier transform is one on that support recovers $P_X$. Differentiating the smoothing kernel twice therefore gives $\sum_n M_n<\infty$, $M_n=\sup_{|t-n|\le1}|P_X''(t)|$, since the translated local suprema of a Schwartz function have uniformly bounded sum. At a positive sample, nonnegativity in the downhill direction implies $s|Q(n)|\le P(n)+M_n s^2/2$ for $0\le s\le1$. Use $s=|Q(n)|/M_n$ when this is at most one with $M_n>0$, else $s=1$, to give $Q(n)^2\le4P(n)(P(n)+M_n)$. The integer slacks are summable. This proves (5).

Put $v_n=Q(n)/(nP(n))$ for $n\in S$, so $v\in\ell^2(\mu)$. The samples of $Q$ are absolutely summable by Cauchy. Critical sampling of $QF$ gives
$$
 -\frac{\pi Q(z)F(z)}{\sin\pi z}
   = -2\sum_{n\in S}\frac{\mu_n v_n}{n^2-z^2}. \tag{6}
$$
Indeed both sides have the same residues by (1), including zero residue at zero. After cancellation the difference is bounded outside fixed small disks about integers by the exponential type bounds and absolute summability. The maximum principle fills the disks. The constant is zero on letting $z=iy$, $y\to\infty$, since $Q(iy)=o(e^{Ty})$ by the integrable kernel $q$. This last argument matters since the quotient is even.

### A compact self-adjoint operator

On the real Hilbert space $\ell^2(\mu)$ let $D$ multiply by $1/n^2$, put $u_n=1/n^2$, and define
$$
 K_0=D-u\otimes u/G(0).
$$
This is compact and positive by Cauchy. Its kernel is zero since equality in that Cauchy inequality would require a constant sequence and the total weight is infinite. No diagonal entry of $D$ can be an eigenvalue of $K_0$, since the corresponding coordinate equation forces orthogonality to $u$, then support at that one coordinate, an impossibility for a nonzero vector. Solving the remaining eigenvalue equations gives an orthogonal basis by the compact spectral theorem,
$$
 e_\lambda(n)=\frac1{n^2-\lambda},\qquad
 K_0 e_\lambda=\lambda^{-1}e_\lambda,\qquad G(\lambda)=0.
$$
For example $\langle u,e_\lambda\rangle=(G(\lambda)-G(0))/\lambda$. Conversely every positive eigenvalue has this form by solving the equation coordinate by coordinate.

At a zero of $F$ the left side in (6) vanishes. At an intervening integer this still holds because $Q$ already vanishes there. Thus $v$ is orthogonal to every $e_\lambda$ from an odd gap. Write $v=\sum a_\lambda e_\lambda$ over the even gaps. Pairing this expansion against $1/(n^2-w)$ gives
$$
 \boxed{Q(z)=zP(z)\sum_{\lambda\ {\rm from\ even\ gaps}}
          \frac{a_\lambda}{z^2-\lambda}} . \tag{7}
$$
To see the factor, the pairing of $e_\lambda$ is $(G(w)-G(\lambda))/(w-\lambda)$. Divide (6) by the corresponding formula for $P$ away from zeros and poles. The expansion is in Hilbert norm before taking the pairing, so the scalar division is valid at each such point. Recover exceptional values by continuation of the left side. Equations (1)–(2) give uniqueness of the splitting from these coefficients.

This is a necessary representation. To use it in reverse one needs an odd transform with the stated interval support and an inverse satisfying both positivity and the real disk tests. Section 2 gives a class where those checks can be made.

## 4. Verification and open cases

The two new ingredients for this application are the perturbations with cancellation and the identification of their possible coordinates by parity. Rank-one perturbation theory and critical sampling are classical. For background see [Liaw on rank-one perturbations](https://arxiv.org/abs/1009.1353). Historical priority is undetermined. Neither (4) nor full contact has been established here.

[LiftModes.lean](LiftModes.lean) checks seven scalar and finite identities, including the derivative estimate and the rank-one spectral calculation. The operator, Fourier and probability arguments are hand proofs.

Run **OPENBLAS_NUM_THREADS=1 python3 -B -W error drift_modes.py** with NumPy 2.2.5 and SciPy 1.15.3. The [script](drift_modes.py) smooths the existing integer witness by linear interpolation, treating the origin as a half weight, then uses trapezoidal meshes to solve (2) for the first two predicted extra zeros. At 1,024 subintervals the proxy zeros are about 3.8171 and 6.9646. The maximum sampled transform error away from removable poles is below $3\cdot10^{-6}$. The sample disks passed at the tested noninteger frequencies for both perturbation signs. The origin weight in this diagnostic includes the residual mass missing from the off-origin entries. The proxy uses rounded inputs. It cannot certify (4), the locations of the limiting zeros or the continuum disk inequalities.
