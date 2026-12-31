# Which changes of shape still pass the two-plane trace test?

> **Later result.** The [complete power classification](power-signs.md) addresses the remaining trace question in four dimensions. Statements of open cases below describe this earlier stage.


Two planes are described by their six signed coordinate areas. The [orbit theorem](power-orbit.md) covers the case where a diagonal stretch carries one plane to the other. Such a stretch preserves the ratios between the three complementary products. Here those ratios can change.

Use $p$-unit representatives, with $p_0\le p\le7/5$ and $2^{1-p_0/2}=2p_0-1$. Suppose the signs of corresponding entries agree wherever both are nonzero. We give two partial results for the [scalar atomic inequality](power-trace.md).

1. The adverse sign of the trace correction can be completely excluded as an obstruction in one direction. For a failure, one of the three complementary products at the midpoint must have the sign of the cross pairing $D$ and the other two must have the opposite sign. All three must be nonzero.
2. In that remaining pattern, take the pair singled out by its sign. If **the absolute relative changes in its two entries are equal**, the trace inequality holds. This includes exchanging the two magnitudes in that pair, or changing both by the same factor. No such restriction is made on the other four entries. For example take
$$
 t=(\sqrt x,\sqrt x,\sqrt{1-x},\sqrt{1-x},e^s,-e^{-s}),\qquad
 u=(\sqrt{1-x},\sqrt{1-x},\sqrt x,\sqrt x,e^{-s},-e^s)
$$
and divide both by their common norm. Here $0<x<1$ and $x\ne1/2$. These planes are outside the same positive diagonal orbit. The conclusion applies at arbitrary separation.

This leaves two challenges. One is a scalar inequality involving an unbalanced pair. The other is what happens when corresponding entries have different signs. The two results give no general implication from the projection property to atomicity.

## 1. Midpoint variables

Use the paired coordinates $(12,34),(13,-24),(14,23)$, and $J$ swapping partners. Write $a=p-1$, $b=p/2$, $\theta=a/b$, $k=2^{1-b}$, $\eta=2^{a-1}$, and $j_a$ for signed power. In particular $1/6<a\le2/5$ and $k\le1+2a$. With $g=j_a(t)$, $h=j_a(u)$ set
$$
 m=(t+u)/2,\quad v=(t-u)/2,\quad M=(g+h)/2,\quad H=(g-h)/2.
$$
Write $U=m\cdot M/2$, $V=v\cdot H/2$. Both are nonnegative. Put
$$
 W=(t\cdot g)(u\cdot h)-(g\cdot u)(h\cdot t)
 =16UV-4(m\cdot H)(v\cdot M)\ge16UV .
$$
Indeed $m\cdot H+v\cdot M=0$ by the common norm. The trace condition is $W+DQ>0$, with $D=t\cdot Ju$ and $Q=g\cdot Jh$. For distinct planes $W>0$ by strict Hölder. If $DQ<0$, reverse all three product signs if needed by negating one coordinate per pair simultaneously for both inputs. This leaves $W,DQ$ unchanged. Take $D<0$ and $Q>0$ from now on.

Within each pair write $X=m_i m_{i'}$, $Y=v_i v_{i'}$. Simplicity gives $\sum X=-\sum Y$, where each pair is counted once. Put $y=\sum Y>0$. Then $D=-4y$. Scale both inputs together so that the absolute negative $X$ sum is one. The positive $X$ sum is $1-y$. All formulas for $W$ and $DQ$ scale by the same factor.

At any coordinate let $r=v_i/m_i$, using zero if the denominator vanishes, and write $s$ for the partner ratio. Both have magnitude at most one by the sign assumption. These are the relative changes used in the statement. Define
$$
 A(r)=\tfrac12[(1+r)^a+(1-r)^a],\quad B(r)=\tfrac12[(1+r)^a-(1-r)^a],\quad d(r)=B(r)/r,\quad d(0)=a.
$$
Then $M_i=j_a(m_i)A(r)$ and $H_i=j_a(m_i) B(r)$. We have $\eta\le A\le1$ by concavity and $d\ge a$ by the binomial series. For a pair put
$$
 x=|X|,\qquad h_0=\sqrt{A(r)A(s)},\quad d_0=\sqrt{d(r)d(s)},\quad C=A(r)A(s)-B(r)B(s).
$$
The pair contributions obey
$$
 U_i\ge x^b h_0,\qquad V_i\ge x^b |rs|d_0,\qquad
 Q/2=\sum\operatorname{sgn}(X)x^a C=:L,\qquad Y=Xrs . \tag{1}
$$
This follows by the arithmetic-geometric mean inequality for the two costs separately. If $x=0$ the lower bounds remain valid. By expressing $C$ as the average of $[(1+r)(1-s)]^a$ and $[(1-r)(1+s)]^a$, we have
$$
 C\ge\eta(1-rs)^a\ge\eta(1-\max(rs,0)).
$$
Also $A^2+B^2$ is the mean of $(1\pm r)^{2a}$ and is at most one, so $C\le1$. In particular $L>0$ forces $0<y<1$. Our target is
$$
 2UV> y L . \tag{2}
$$

For $a\le1/3$ we have the useful stronger estimate $C\le h_0^\theta$. Indeed Hölder interpolation between the moments of orders $a$ and $1$ yields $A^2+B^2\le A^{(1-2a)/(1-a)}\le A^\theta$. Apply Cauchy–Schwarz to the two coordinates. For the positive pairs put $z=\sum_{X>0}x^b h_0$. With one positive pair their total contribution to $L$ is at most $z^\theta$. With two it is at most
$$
 R(z)= k^2(z/k)^\theta,\qquad 0\le z\le k(1-y)^b .
$$
Use concavity and $2^{1-\theta}=k^{2-\theta}$.

## 2. At most one positive product

Put $w=\sum_{X<0} x\max(rs,0)\in[0,1]$. Since every $x\le1$, the negative terms in the signed sum of $Y$ have absolute sum at least $w$, giving $V\ge a(y+2w)$ by (1). Also $U\ge z+\eta$ and the negative pairs subtract at least $\eta(1-w)$ from the positive contribution to $L$.

For $a\le1/3$, it suffices to show
$$
 2a(z+\eta)(1+2w)+\eta(1-w)>z^\theta .
$$
This is affine in $w$. At zero use $\max_{z\ge0}(z^\theta-2az)=(1-\theta)(1/p)^{\theta/(1-\theta)}\le5/7<\eta(1+2a)$. At one the corresponding maximum for $z^\theta-6az$ is at most $(5/7)(2/7)^{2/5}<.56<6a\eta$. For $a\ge1/3$ the positive contribution is at most one and both endpoints already exceed one at $z=0$, since $\eta\ge2^{-2/3}$. Thus (2) holds. This proves part 1.

## 3. Two positive products and a balanced remaining pair

The negative pair now has $X=-1$. Write $|r|=|s|=\sqrt q$, $A=A(\sqrt q)$, $d=d(\sqrt q)$. By (1),
$$
 V\ge qd+a|y+rs|(1-y)^{b-1}. \tag{3}
$$
For the positive pairs use $x\le1-y$ and sum their signed $Y$. Furthermore
$$
 d\le a(1-q)^{b-1}\qquad(q<1).
$$
To check this put $\sqrt q=\tanh l$ and use $\sinh(al)\le a\sinh l$. For $y\ge q$ the second term of (3) therefore covers $d(y-q)$, and for $y<q$ the first already exceeds $dy$. Thus $V\ge yd$. When $rs=q>0$, we even have $V\ge yd+aq$ and $y+q\le1-y$. The extra contribution $2Uaq/y$ in (2) covers $2qd^2$ since $U\ge A\ge\eta$, $y\le(1-q)/2$ and $d^2\le a^2/(1-q)$. So in either sign case it suffices to bound the total positive contribution strictly by
$$
 A^2+qd^2+2Ad+2zd. \tag{4}
$$
At $q=0$ a weak bound is enough because $V>ya$ by (3).

For $a\le1/3$, the first three terms of (4) equal $A_{2a}(\sqrt q)+d_{2a}(\sqrt q)$, with the subscript changing the power used in the definitions. Its nonconstant coefficients at $q^l$, $l\ge1$, are
$$
 \binom{2a}{2l}\frac{1+2a}{2l+1}<0 .
$$
Consequently this expression dominates the chord from $1+2a$ to $2^{2a}$. Also $d\ge a(1+c q)$ with $c=(1-a)(2-a)/6$ by the positive series. The inequalities include the endpoint by continuity. The resulting lower bound for (4) is linear in $q$, so compare it to $R(z)$ at both ends.

* At zero, $R(z)-2az\le1+2a$ on $[0,k]$. If $k\ge p$ the difference is increasing there and the endpoint estimate is $k^2-2ak\le1+2a$. If $k<p$ the maximum over $z\ge0$ is $(1-\theta)k^2(k/p)^{\theta/(1-\theta)}\le1-a^2$.
* At one, the unrestricted maximum of $R(z)-2a(1+c)z$ equals
  $$
  (1-\theta)k^2\left(\frac{k}{p(1+c)}\right)^{\theta/(1-\theta)}<2^{2a}.
  $$
  Indeed $k<1.335$, $p(1+c)$ increases for $1/6\le a\le1/3$ by differentiation, and $k/[p(1+c)]<.92$. Thus an upper bound is $(5/7)(1.335)^2(.92)^{2/5}<1.25<2^{1/3}$.

For $1/3\le a\le2/5$ the positive contribution minus $2zd$ is at most $\sum_{X>0}(x^a-2a\eta x^b)$. This scalar summand is increasing and concave on $[0,1]$ since $2\eta b<1$ and $1-a>1-b$. The sum is bounded by $2^{1-a}-2a\eta k<1.08$. But $A^2+qd^2+2Ad\ge2^{2a-1}+2a\eta>1.20$. This proves part 2.

## 4. A smaller inequality to try next

For unequal changes in the unique negative pair, keep $r,s$ with signs. Put $A_1=A(r)$, $A_2=A(s)$, $H_1=B(r)$, $H_2=B(s)$, $h_0=\sqrt{A_1 A_2}$, $v_0=\sqrt{rH_1 sH_2}$ and $C=A_1A_2-H_1H_2$. Set $\sigma=\min(\theta,(1-2a)/(1-a))$. The positive contribution is at most
$$
 R_*(z,y)=2^{1-a-(1-b)\sigma} z^\sigma (1-y)^{a-b\sigma}.
$$
Indeed apply Hölder to the sum of $(x^b h_0)^\sigma x^{a-b\sigma}$ for the two positive pairs, using their own $h_0$. The exponents are nonnegative with sum at most one.

A sufficient inequality for the remaining same-sign pairs is
$$
 y(R_*(z,y)-C) <
 2(z+h_0)a|y+rs|(1-y)^{b-1}
 +2zv_0+h_0v_0+\tfrac12(A_1 sH_2 + A_2 rH_1). \tag{5}
$$
Here $0<y<1$, $0\le z\le k(1-y)^b$, and $|r|,|s|\le1$. To check the reduction expand the product of the two costs in the negative pair before applying any arithmetic-geometric mean. For some $w>0$ the product times four is
$$
 (w A_1+A_2/w)(w rH_1+sH_2/w)
 \ge A_1 sH_2 + A_2 rH_1+2h_0v_0.
$$
The other terms of (5) follow by (1) and the signed sum of positive-pair $Y$ as in (3). Keeping this product estimate matters if one change is much smaller than the other. The right side minus the left is convex in $z$, making minimization over that variable explicit. We have **no proof** of (5) for arbitrary parameters. A failure of this sufficient bound would still have to be checked against the original plane constraints.

## 5. Checks and context

[PowerCenter.lean](PowerCenter.lean) checks eight algebraic steps including the norm identity, affine comparisons and sign compensation. Hölder, binomial series and the reduction to pairs remain hand arguments. With NumPy 2.2.5 run **python3 -W error -B power_center.py**. The [code](power_center.py) checks rational comparisons and tests 200,000 pairs including a block with the adverse singleton sign and a block with exchanged unequal products. The separate search of (5) samples 750,000 configurations, including ones close to saturation. These simulations are evidence only.

Two additional numerical tests show the limits of simpler estimates. Write $T_{ij}=t_i u_j$ and $B_{ij}=(T_{ij}-T_{ji})(j_a(T_{ij})-j_a(T_{ji}))$. Then $W=\sum_{i<j}B_{ij}$. Replacing each $B_{ij}$ by $\sqrt{B_{ij}B_{i'j'}}$ can lose too much, even in the displayed family in the introduction. The script also tests the replacement of $W$ by $4a/p^2$ times the squared Euclidean wedge norm of $j_b(t),j_b(u)$ on a separate pair. In both tests the replacement gives a negative bound while the true gap is positive.

The larger problem is connected to the exponent range discussed in [De Rosa and Tione, Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26) and [De Rosa, Firester and Tsiamis, v2](https://arxiv.org/abs/2609.20459). The [trace paper](power-trace.md) explains the distinct conditions. An inequality on selected pairs gives no regularity theorem for an unrestricted varifold. Novelty has not been established.
