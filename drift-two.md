# Only odd resonances can have a two-jump optimizer

In the [line problem](drift-resonance.md) for the [global efficiency](drift-global.md), the family of odd resonances exhausts **every** possible two-point optimizer, even allowing unequal weights, arbitrary spacings and negative jumps. Also, the efficiency as a function of the cap is **nondifferentiable at every one** of these caps. Thus there are infinitely many corners accumulating at the threshold $1/2$.

The point here is that failure of an upper certificate at other parameters does not rule out a different two-point solution. We compare every such alternative with simply mixing a resonant law and the one-jump law at $1/2$. This gives a strict improvement unless already at an exact contact.

## 1. Statement and notation

Let $C(M)$ be the maximum of $\int(2u-u^2)\,d\sigma$ over positive measures of mass at most $M$ with
$$
 \left|\int(1-e^{-itu})\,d\sigma(u)\right|\le 1 \quad(t\in\mathbb R).
$$
A maximizing measure uses all its mass, has no mass at zero, and has equal first and second moments. See [the existence and scaling argument](drift-resonance.md). For odd $N\ge3$ use
$$
 r=1/N,\qquad \sin s=r\sin(rs),\quad 5\pi/6<s<\pi,\qquad
 R=s/N,\quad \eta=\pi-s,\quad D=\cos R-\cos s,\quad M_N=1/D.
$$
The unique optimizer at $M_N$ places weights $M_N(1\pm r)/2$ on $1\mp r$, and $C(M_N)=M_N(1-r^2)$. At $M=1/2$ the unique optimizer is $\delta_1/2$.

**Theorem.** For $1/2<M\le1$ every maximizing measure has at least three support points unless $M=M_N$ for an odd $N\ge3$. At each $M_N$, $C'_-(M_N)>C'_+(M_N)$.

## 2. First reductions

One jump cannot work because its largest disk modulus is $2M>1$. Write two jumps as nonzero locations with relative weights $a,b>0$, $a+b=1$. An irrational ratio allows simultaneous arbitrarily close alignment of both phases with $-1$ by density, again impossible. After a common nonzero dilation write the two jumps as relatively prime integers $k,l$. Both odd is impossible at $t=\pi$. Thus their parities differ. Set
$$
 L=l^2/a+k^2/b,\qquad
 D_{a,b}=\max_t |1-ae^{-ikt}-be^{-ilt}|.
$$
Feasibility gives $1/M\ge D_{a,b}$. By optimizing over dilation the best possible score is
$$
 M\frac{(ak+bl)^2}{ak^2+bl^2}=M\left(1-\frac{(k-l)^2}{L}\right).
$$

For a useful phase test put $\phi(u)=1-\cos u$. Whenever real angles satisfy
$$
 (l-k)\gamma+l\alpha+k\beta=(l-k)\pi\pmod{2\pi},
$$
we have
$$
 2-D_{a,b}\le\phi(\gamma)+a\phi(\alpha)+b\phi(\beta). \tag{1}
$$
Indeed solve $kt=\pi-\gamma-\alpha$, $lt=\pi-\gamma+\beta$ modulo $2\pi$. The compatibility relation suffices by coprimality. Project the complex number defining $D_{a,b}$ onto the unit direction $e^{i\gamma}$. This gives $\cos\gamma+a\cos\alpha+b\cos\beta$.

Taking $\gamma=0$, $\alpha=\pi l/(aL)$ and $\beta=\pi k/(bL)$ gives $2-D_{a,b}\le\pi^2/(2L)$. Thus if $|k-l|\ge3$, the score is strictly below $1/2$ because $\pi^2/2<2(k-l)^2$. In particular the opposite-sign case is excluded. We may assume $l=k+1$, $k\ge1$, and write $N=2k+1$.

## 3. The comparison that rules out reweighting

Put $A=l/N$, $B=k/N$, $q=N^2/L\le1$, with $q=1$ only for $a=A,b=B$. At $t=2s/N$ the phase test (1) with $\gamma=\eta$ and $\alpha=\beta=R$ gives $D_{a,b}\ge D$. Thus $M\le M_N$. We prove the stronger bound
$$
 2-D_{a,b}\ \le\ q(2-D), \qquad\text{strict if }q<1. \tag{2}
$$
This suffices. The two-jump score is at most
$$
 M(1-q/N^2)\ \le\ M-\frac{2M-1}{(2-D)N^2},
$$
with equality in the second step only for $q=1$ and $M=M_N$. The expression on the right is affine in $M$ with values $C(1/2)$ and $C(M_N)$ at the two endpoints. Concavity of $C$ gives a feasible competitor with at least this score.

### A phase test depending on the weights

Set
$$
 X=q A/a,\qquad Y=q B/b,\qquad d=X-Y,\qquad
 W=(\pi-q\eta)/N=R+(1-q)r\eta .
$$
Here $AX+BY=1$, so $X=1+B d$, $Y=1-A d$, and $-1/B<d<1/A$. In (1) take $\gamma=q\eta$, $\alpha=WX$, $\beta=WY$. Division by $q$ yields
$$
 \frac{2-D_{a,b}}q\le
 \frac{\phi(q\eta)}q + A f_W(X)+B f_W(Y),\qquad f_W(x)=\frac{1-\cos(Wx)}x .
$$
Write $\Delta_j=AX^j+BY^j-1$. The function
$$
 f_W(x)-W^2x/2+W^4 x^3/24-W^6 x^5/720
$$
is concave for $x>0$. Indeed $f_W(x)=\int_0^W\sin(tx)\,dt$, and the second derivative of the integrand after subtracting its Taylor polynomial through degree five is $-t^2(\sin(tx)-tx+(tx)^3/6)\le0$. Jensen therefore gives
$$
 Af_W(X)+Bf_W(Y)
 \le \phi(W)-\frac{W^4}{24}\left(\Delta_3-\frac{W^2}{30}\Delta_5\right). \tag{3}
$$

The increase from changing the central angles is bounded by
$$
 \frac{\phi(q\eta)}q-\phi(\eta)+\phi(W)-\phi(R)
 \le (1-q)\eta^2(1+r^2)/2 . \tag{4}
$$
For the first difference use $\phi(q\eta)/q=\int_0^\eta\sin(qt)\,dt$. Its derivative in $q$ is at least $\eta^2/2-\eta^4/8$ by the cosine bound. For the second difference use the second derivative bound one and $r\sin R=\sin\eta$. The sum is bounded as claimed since $\eta\sin\eta+\eta^4/8\le\eta^2$ by the fifth-order sine bound and $0<\eta<1$.

### Checking that the gain covers the cost

Assume $q<1$. The following identities and estimate make the comparison elementary.
$$
 1-q=\frac{ABd^2}{1-rd},\quad
 \frac{\Delta_3}{1-q}=(3-rd)(1-rd),\qquad
 \frac{\Delta_5}{\Delta_3}\le U^2+3-\frac{2}{U+2},\quad U=\max(X,Y).
$$
For the first use $q(A/X+B/Y)=1$. For the last subtract the value and linear term at one in $x^5$ and $x^3$. Their remainder ratio is $x^2+3-2/(x+2)$, increasing on the positive axis. We need
$$
 (W/R)^4(3-rd)(1-rd)
 \left(1-\frac{W^2}{30}\frac{\Delta_5}{\Delta_3}\right)
 > 12(1+r^2)\eta^2/R^4. \tag{5}
$$
Equations (3) and (4) then give a strict upper bound $\phi(\eta)+\phi(R)=2-D$ as required.

* For $N\ge5$, $s>3$ since $r\sin(3r)\le3/25<\sin 3$. Also $\eta\le rR$ since $\sin\eta=r\sin R$ and sine is concave up to $R<\pi/2$. The right side in (5) is less than $12(26/25)/9$. On the left $U\le5/2$, the ratio is below 9, $W^2<2/5$, and $rd\le 1/3$. Thus the left side is at least $(16/9)(1-3/25)$, which suffices.
* For $N=3$, $R=\arccos(1/\sqrt3)$ and $0.9553<R<0.9554$, $0.275<\eta<0.276$. These loose rational bounds follow from the alternating Taylor bounds through degrees eight and ten for cosine and $3.14159<\pi<3.14160$. Hence the right side is below $1.222$. We have $W^2<1.1$. If $d<0$, use $U\le3$, ratio at most 12 and $(3-rd)(1-rd)\ge3$. If $d\ge0$, use $U\le3/2$, ratio at most 5. For $0\le d\le6/5$ the product $(3-rd)(1-rd)$ is at least $39/25$. Finally if $d\ge6/5$ that product is at least $5/4$ and $1-q\ge8/15$. Thus $W/R\ge 1+(8/15)(0.095)$, giving a left side greater than $1.24$.

This proves (2) when $q<1$. At $q=1$ it follows from the original resonant calculation.

## 4. Corners by shifting one dual frequency

At $M_N$ the original upper certificate for $f(x)=2x-x^2$ uses the disk at $s$ in direction $w=-e^{-is}$. For either sign let $t=s\pm N\pi$. The alias gives the **same** complex values at the two jumps $x=1\pm r$, since $N(1\pm r)$ is even. For $0\le e\ll1$ combine the two tests with
$$
 L_e(x)=\operatorname{Re}\left(\bar w[1-(1-e)e^{-isx}-e\,e^{-itx}]\right),\qquad
 \lambda_e=\frac{2r}{(s+e(t-s))\sin R}.
$$
At both jumps $L_e=D$ and $f-\lambda_e L_e$ has derivative zero. At $e=0$ these are the only global maxima, with strictly negative second derivative $-2+2R\cot R$. For fixed $N$ small perturbations preserve both strict local maxima by uniform negativity of the second derivative near them. Away from the two neighborhoods use the strict gap on compact sets and the negative quadratic at infinity. Thus the same two global maxima persist. Their common height $h_e=1-r^2-\lambda_e D$ stays positive.

It follows that $C(M)\le h_e M+\lambda_e$ for all caps, with equality at $M_N$. The plus and minus aliases yield slopes strictly on either side of $h_0$. The one-sided derivatives of a concave function enclose every supporting slope, proving the strict corner. Notice that the smooth envelope from [the earlier result](drift-resonance.md) can still touch a corner from above.

## 5. Comparisons and checks

The quantity $D_{a,b}$ is a maximum modulus of a trigonometric trinomial. [Neuwirth, Theorems 1.1 and 7.1](https://arxiv.org/pdf/math/0703236) treats the location and multiplicity of such maxima. The phase constraint in (1) is the corresponding elementary integer compatibility relation. The required comparison here is across different coefficient ratios, using the loss in first-moment efficiency relative to a mixed measure. We have no priority conclusion for this inequality or for its application.

[TwoJumps.lean](TwoJumps.lean) checks the variance, cubic and fifth-power calculations, a comparison of the cost and gain, the affine bound and the final rational margins. The phase argument, trigonometric inequalities, use of Jensen, reductions to the rational bounds and the perturbation giving corners are by hand. Run **python3 -W error -B drift_two.py** with NumPy 2.2.5 and mpmath 1.3.0. The [test](drift_two.py) evaluates the proposed frequencies directly on 1,908 unequal mass splits, including perturbations of size $10^{-12}$ and odd indices up to 501. No sampling is used to infer a universal bound.

The [rational check](window_audit.py) separately verifies the cosine and $\pi$ bounds for $N=3$ with Taylor remainders by alternating series. Run **python3 -S -W error -B window_audit.py** with the standard library.

The [even resonances](drift-even.md) interlace the odd ones and have exactly three optimal jump sizes. The [rank obstruction](drift-rank.md) forces every optimal three-point support onto a common lattice.
