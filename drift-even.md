# An infinite family with exactly three optimal jump lengths

For a directed network with a bound on the fastest exit and a norm bound, how should jumps be distributed for the best ratio of squared rotation to dissipation? At the [odd resonances](drift-resonance.md) exactly two jump lengths are optimal. At the even indices the optimal distribution has a third jump filling the gap. This extra jump keeps a second Fourier peak from exceeding the norm bound.

At the first such cap,
$$
 M_2=(3+2\sqrt2)/8,\qquad C(M_2)=(1+\sqrt2)/4.
$$
The three masses are $3/8,\ M_2-1/2,\ 1/8$ at lengths $1/2,1,3/2$. This gives an explicit solution beyond the largest two-jump cap $3\sqrt3/8$. The mechanism is rigid. For **every sufficiently close but different cap**, three or fewer jumps cannot be optimal. This last assertion is about a neighborhood of each even resonance, without a uniform size claim.

## 1. Statement

Recall the real-line problem behind the [sharp global rotation bound](drift-global.md). Maximize $\int (2x-x^2)\,d\sigma$ over positive measures of mass at most $M$ with
$$
 \left|z(t)\right|\le1,\qquad z(t)=\int(1-e^{-itx})\,d\sigma(x),\qquad t\in\mathbb R .
$$
Denote the answer by $C(M)$. Take an even integer $N\ge2$ and set $r=1/N$. Define
$$
 \cot(s/2)=\frac{r\sin(rs)}{3-\cos(rs)},\qquad
 5\pi/6<s<\pi,\qquad R=rs,\qquad
 a=\frac{1-\cos s}{3-\cos R},\qquad M_N=\frac{1}{2a}.
$$
Then
$$
 \boxed{C(M_N)=M_N-\frac{1}{2N^2}} .
$$
The unique optimizer is
$$
 \sigma=\frac{1+r}{4}\delta_{1-r}
       +(M_N-\tfrac12)\delta_1
       +\frac{1-r}{4}\delta_{1+r}. \tag{1}
$$
The function $C$ has a strict corner at $M_N$. These are hand proofs. They use no computed value of the universal skew bound.

The defining equation has a unique solution on the stated interval. At $5\pi/6$ the left side exceeds $1/4$, while the right side is at most $1/4$. At $\pi$ the inequality reverses. The derivative of the left side is at most $-1/2$, and the derivative of the right side is $r^2(3\cos(rs)-1)/(3-\cos(rs))^2\ge-1/16$. In particular
$$
 \sin s=ar\sin R,\quad 1-a+a\cos R-\cos s=2a,\quad
 1/(2-r)<a<1 . \tag{2}
$$
For $N\ge4$ the lower bound follows from $a>(1+\sqrt3/2)/(3-1/\sqrt2)>4/5$. For $N=2$, put $c=\cos R$. The equation is $c(3-c)=(1-c^2)/2$, hence $c=3-2\sqrt2$ and $a=4c>2/3$. Thus $1/2<M_N<1$.

## 2. Feasibility at every frequency

Divide $z$ by $M_N$ for (1) and write
$$
 Z(t)=1-e^{-it}(1-a+a\cos(rt)+iar\sin(rt)).
$$
The absolute value is even and $2N\pi$-periodic. We prove that its only maxima on $[0,N\pi]$ are $s$ and $N\pi$, both of height $2a$. The complex values there are respectively $-2a e^{-is}$ and $2a$, by (2) and the parity of $N$. The derivative factors as
$$
 (|Z|^2)'=2(1-a+a(1-r^2)\cos(rt))(\sin t-ar\sin(rt)).
$$
Up to $s$ both factors are strictly positive in the interior. Use $rt\le t$ up to $\pi/2$ and monotonicity on $[\pi/2,s]$.

At a zero of the first factor, the modulus of the subtracted term in $Z$ is at most $ar$. Indeed the square of that modulus is the convex quadratic
$(1-a+av)^2+a^2r^2(1-v^2)$ in $v=\cos(rt)$, at its minimum, so is at most its value at $v=-(1-a)/a$. Thus $|Z|\le1+ar<2a$. At any interior zero of the second factor after $s$,
$$
 |Z|=|\cos t-(1-a+a v)|
 \le\sqrt{1-a^2r^2+a^2r^2v^2}+|1-a+av|.
$$
The right side is strictly convex on $[-1,\cos R]$ and has value $2a$ at both ends. This proves the claim. Both maxima are nondegenerate. In the derivative formula the second factor has negative derivative at $s$ and positive derivative at $N\pi$, where the first factor is negative since $a>1/(2-r)>1/(2-r^2)$.

## 3. The two-frequency upper bound

Consider the disk tests at $s$ in direction $-e^{-is}$ and at $N\pi$ in direction one. Their integrands are
$$
 L(x)=\cos(s(x-1))-\cos s,\qquad K(x)=1-\cos(N\pi(x-1)).
$$
Set
$$
 \lambda=\frac{2r^2}{R\sin R},\quad
 \mu=\frac{\lambda(1-\cos R)-r^2}{2},\qquad
 h=1-\lambda(1-\cos s).
$$
Here $\mu>0$ by $\tan(R/2)>R/2$ and $h>0$ since $\lambda\le\pi/s^2<1/2$. The claim is
$$
 2x-x^2\le h+\lambda L(x)+\mu K(x) \tag{3}
$$
with equality precisely at $1-r,1,1+r$.

After putting $y=|x-1|/r$ and multiplying the gap by $R\sin R/r^2$, the claim reduces to
$$
 F(y)=R\sin R\,y^2-2(1-\cos(Ry))+b(1-\cos(\pi y))\ge0,\quad
 b=1-\cos R-R\sin R/2>0.
$$
We have $F(0)=F'(0)=F(1)=F'(1)=0$. On $(0,2)$ the third derivative
$$
 F'''(y)=2R^3\sin(Ry)-b\pi^3\sin(\pi y)
$$
has at most one zero. On $(0,1)$ the ratio $\sin(Ry)/\sin(\pi y)$ is strictly increasing by decrease of $v\cot v$. On $[1,2)$ the third derivative is positive. By Rolle, $F'$ has an interior zero between zero and one, so $F''$ has at least two zeros there. This forces exactly one zero of $F'''$, changing from negative to positive, and exactly two zeros of $F''$. In particular $F''(0),F''(1)>0$ with $F''$ strictly positive beyond one up to two. The three zeros of $F'$ already found exhaust the possibilities. This proves strict positivity off zero and one through $y=2$.

For $y\ge2$, drop the last term. The rest has value $4\sin R(R-\sin R)>0$ at two and is increasing there and afterwards, since $\sin(Ry)/(Ry)<\sin R/R$ for $y>1$ and $0<R<\pi/2$. This proves (3), including strict second derivatives at the three contact points.

Integration gives $C(M_N)\le hM_N+\lambda+\mu$. The law (1) has equality in both disk tests and in (3). Its score is $M_N-r^2/2$. Every optimizer must have full mass and be concentrated on the three points. The $N\pi$ disk fixes the sum of the two outer masses at $1/2$. The imaginary part of $e^{is}z(s)$ fixes their difference at $M_N\sin s/\sin R=r/2$. This proves uniqueness.

## 4. Corners

Replace $L$ by $(1-e)L+e L_\pm$, where $L_\pm$ uses the test $s\pm 2N\pi$ in the same direction. For $0<e\ll1$ replace $\lambda$ by $\lambda s/(s\pm 2eN\pi)$ and recompute $\mu,h$ by the formulas in section 3. The test values are unchanged at the three lengths. The weighted first derivatives remain correct by construction. The strictly positive second derivatives of the gap persist on neighborhoods, and the positive lower bound away from these neighborhoods persists by compactness and quadratic growth at infinity. All coefficients stay positive. Thus $C(M)\le h M+\lambda+\mu$ with the new coefficients and equality at the same cap. The two choices of sign give different supporting slopes, a strict corner.

## 5. Why three jumps cease to work immediately on either side

Suppose there were optimizers with at most three jumps at other caps converging to $M_N$. By the [compact support reduction](drift-resonance.md), continuity of $C$ and uniqueness at the limit, their measures converge weakly to (1). Thus there are eventually three distinct atoms with positive limiting weights. Denote the central length by $b_n$. Normalize lengths by dividing all three by $b_n$, preserving all disk inequalities. Write the new lengths as $x+\delta_n$ with $x=(1-r,1,1+r)$, $\delta_n\to0$, $\delta_{n,2}=0$.

**Locking of the ratios.** If $\delta_n\ne0$ along a subsequence take a limit $v$ of $\delta_n/\|\delta_n\|$. For any fixed $t,u$ take integer shifts $2N\pi k_n$ with $2N\pi k_n\|\delta_n\|\to u$. Testing at $t+2N\pi k_n$ and passing to the limit proves the disk bound on the entire phase family $t x+u v$ with the weights (1). At $t=s,u=0$ the projection in direction $-e^{-is}$ is maximal. Differentiating in $u$ gives $(1+r)v_1=(1-r)v_3$. Thus $(v_1,v_3)$ is a nonzero multiple of $(1-r,1+r)$. At $t=\pi$ choose $u$ to move the two outer phases to $(N\pi(1-r),N\pi(1+r))$. These and the central phase $\pi$ are all odd multiples of $\pi$, contradicting $2M_N>1$. Therefore the three lengths are eventually $b_n x$ exactly.

**Locking of the scale.** For these fixed ratios, after using frequency variable $t=b_n$ times the original frequency, the functions $|z|^2$ converge in $C^2$ on the common period. By the strict peaks in section 2 the only possible contact classes up to conjugation are a point $s_n$ near $s$ and the endpoint $N\pi$. Indeed strict concavity in each peak neighborhood gives at most one local maximum there, and reflection fixes the endpoint. Both must occur by [the single-pattern obstruction](drift-rank.md), since there are three distinct jumps.

Use the twice differentiable [dual certificate](drift-rank.md). Its derivative at all three support points equals that of $2x-x^2$. The endpoint tests have zero derivative at the three points. The $s_n$ tests and their aliases have derivative vectors proportional to
$$
 \left(\sin(\gamma+s_n(1-r)),\,\sin(\gamma+s_n),\,\sin(\gamma+s_n(1+r))\right)
$$
with $\gamma=\arg z(s_n)$ in the rescaled frequency variable. The proportionality factor of the sum is nonzero since the target derivative cannot vanish at all three points. The latter is affine in the three lengths, so its centered second difference vanishes. The sine vector's second difference is $2(\cos(rs_n)-1)\sin(\gamma+s_n)$. Hence the central derivative is zero and $b_n=1$.

**Locking of the weights.** The endpoint fixes the outer sum at $1/2$. Dilation optimality gives equality of the first and second moments, so the outer difference is $r/2$. Write $a_n=1/(2M_n)$ for the cap $M_n$ of this optimizer. The central derivative condition implies $e^{is_n}z(s_n)$ is real and, by convergence, negative. Its real and imaginary parts now give the two equations (2) with $s_n,a_n$. By uniqueness these force $M_n=M_N$, a contradiction.

Thus every sufficiently small punctured neighborhood of each even cap requires at least four jumps, or infinite support. In this last statement the neighborhood is chosen separately at each cap.

## 6. The even and odd caps interlace

In the combined sequence $M_2,M_3,M_4,\ldots$ the caps decrease strictly to $1/2$. For the even index $N$, its cap minimizes
$$
 \frac{3-\cos(t/N)}{2(1-\cos t)}
$$
on $[5\pi/6,\pi]$ by the derivative and section 1. For $N\ge4$ evaluate at the preceding odd peak. The displayed fraction decreases strictly on replacing $N-1$ by $N$ at fixed $t$. At $N-1$ it is at most the odd objective $1/(\cos(t/(N-1))-\cos t)$, since their cross-product difference has sign given by $-(1-c)(2-c+\cos t)$ with $c=\cos(t/(N-1))$. This proves $M_N<M_{N-1}$.

For comparison with the next odd cap use $M_{N+1}\le1/(1+\cos(\pi/(N+1)))$ by testing the odd objective at $\pi$. From (2), $\pi-s\le rR$ since $ar\sin R\le\sin(rR)$ by concavity. Thus
$$
 M_N\ge\frac{3-\cos R}{4}\ge\frac12(1+\sin^2 X),\qquad
 X=\frac{\pi N}{2(N^2+1)},\quad Y=\frac{\pi}{2(N+1)}.
$$
For $N\ge4$, $\sin X\cos Y\ge X(1-X^2/6-Y^2/2)>X(1-5/(3N^2))>Y$ by $\pi^2<10$ and $1-Y/X=(N-1)/(N(N+1))$. Thus $\sin X>\tan Y$, giving $M_N>M_{N+1}$. The case $N=2$ follows directly from the two exact values. The limits follow from the formulas.

## 7. Verification and limitations

[EvenJump.lean](EvenJump.lean) checks the main dual inequality including the exact equality set for **all** $0<R<\pi/2$ and $y\ge0$. Its theorem **dual_exact** uses the actual trigonometric expression. The formal proof uses a Wronskian and repeated applications of the mean value theorem. The primal peak argument, conversion to measures, corners, interlacing and isolation are by hand. The [single-pattern argument](drift-rank.md) is also a hand proof with selected formal checks.

Run **python3 -W error -B drift_even.py** with NumPy 2.2.5 and mpmath 1.3.0. The [script](drift_even.py) computes the squared Fourier modulus independently as a Chebyshev polynomial by autocorrelation, locates numerical stationary points, checks both peak classes for selected even indices through 100 and evaluates the primal and dual identities at high precision through 10,000. It does not certify the number of roots by sampling.

The cap is an additional constraint after normalization by numerical radius or operator norm. See [the normalization comparison](drift-resonance.md) with [*Spectral delineation of Markov Generators*](https://arxiv.org/abs/2504.07903). These are limiting jump laws for the optimal efficiency. No finite graph is claimed to attain the ratio at a nonzero rotation. The exact numerical-region support lines and oriented-cycle constructions at the odd caps do not follow from the two-frequency proof here. Classification of all possible three-jump optimizers remains open in this work. Priority is unsettled.
