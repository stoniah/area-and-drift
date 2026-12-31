# Sharp trace threshold along the positive diagonal orbits

> **Later result.** The [complete power classification](power-signs.md) addresses the remaining trace question in four dimensions. Statements of open cases below describe this earlier stage.


Numerical minimization of the four-dimensional scalar trace ratio points repeatedly to the same pair of nearby planes. Their coordinates differ only by a positive diagonal change of basis in the ambient space. Here is a result on exactly that class. It reaches the lower endpoint missed by the [general estimate](power-trace.md).

For two distinct planes in four dimensions, assume that one is obtained from the other by a positive diagonal transformation. Then the coordinate $p$-area has **strictly positive scalar atomic gap for every such pair** precisely for
$$
 p_0\le p\le4,\qquad 2^{1-p_0/2}=2p_0-1 .
$$
This quantifier concerns all pairs on the same orbit. It does not settle AC for unrestricted collections of planes when $p_0\le p<7/5$.

## 1. Reductions

The [projection counterexamples](power-window.md) below $p_0$ and above four move the two coordinates in one complementary pair by opposite factors $e^v,e^{-v}$, leaving the other four fixed. This is a diagonal change of the four ambient axes, by multiplying the two axes of the chosen minor by $e^{v/2}$ and the others by $e^{-v/2}$. The resulting strict projection failure within the same orbit implies a strict scalar trace failure there. Indeed for any two rank-two projections the two-plane determinant of the round trip is the product of the two area ratios with signs. For the small perturbations in section 7 of the projection note the determinant exceeds one to second order. The round trip on the initial plane differs from the identity by $O(v^2)$, by differentiating $P^2=P$ to obtain $P P' P=0$. Hence its trace exceeds two, since the determinant of its difference from identity is $O(v^4)$. Only the lower positive range requires proof.

Use signed complementary coordinates as in [the trace theorem](power-trace.md). Take $a=p-1$, $b=p/2$, and write $j_a(x)=\operatorname{sgn}(x)|x|^a$. Throughout
$$
 1/6<a\le 2/5,\quad k=2^{1-b}\le1+2a,\quad
 \theta=a/b,\quad \alpha=\theta/(1-\theta)=2a/(1-a).
$$
The strict lower bound follows from $2^{5/12}>4/3$. For representatives $t,u$ without unit normalization put
$$
 W=\|t\|_p^p\|u\|_p^p-(j_a(t)\cdot u)(j_a(u)\cdot t),\quad
 D=t^\top Ju,\quad Q=j_a(t)^\top Jj_a(u).
$$
The required inequality is $W+DQ>0$, with $W>0$ by strict Hölder.

After scaling one representative the three signed products within pairs are identical for the two planes, since every product scales by the determinant of the diagonal map. Coordinate signs agree. Conversely for nonzero coordinates these two properties specify the same orbit. Indeed opposite changes in the logarithms in each pair are generated independently by the three diagonal transformations described above. If just two products are nonzero, they are opposite and equal in magnitude. In that case $D$ and $Q$ have the same weak sign by monotonicity of $\cosh v$ and $\cosh(av)$ for $v\ge0$. A zero product has a common zero entry and gives no contribution. If all vanish, $D=Q=0$.

Otherwise take products $x,y,-1$ with $x,y>0$, $x+y=1$, reversing all product signs together if necessary. Write $w_1=x,w_2=y,w_3=1$. The two absolute entries in pair $i$ are
$$
 \sqrt{w_i}\,e^{\pm(c_i+d_i)}\ \text{in }t,\qquad
 \sqrt{w_i}\,e^{\pm(c_i-d_i)}\ \text{in }u.
$$
Swap the two entries of a pair if needed to have $d_i\ge0$. Write $d=d_3$ and
$$
 P=\sum_{i=1,2}w_i\cosh(2d_i),\qquad v=\sum_{i=1,2}w_i^a\cosh(2ad_i).
$$
Thus $D=2(P-\cosh(2d))$ and $Q=2(v-\cosh(2ad))$.

## 2. A sign restriction

For $s\ge w>0$ set $B(s,w)=w^a\cosh(a\,\operatorname{arcosh}(s/w))$. Then
$$
 B(s_1+s_2,w_1+w_2)\le B(s_1,w_1)+B(s_2,w_2).
$$
To see this write $s=w\cosh z$. The two partial derivatives satisfy
$$
 0<B_s=a w^{a-1}\frac{\sinh(az)}{\sinh z}\le a 2^{a-1}s^{a-1},
\qquad
 0<B_w=a w^{a-1}\frac{\sinh((1-a)z)}{\sinh z}\le a(1-a)w^{a-1}.
$$
Use limits at zero. For the first bound put $q=e^{-2z}$. It reduces to $(1-q^a)(1+q)^{1-a}\le1-q$, true since $a\le1/2$ and $1+q\le1+\sqrt q$. For the second use convexity of $\sinh$ on the positive half-line. Suppose $s_1\ge s_2$. Increase $s_1$ first and then $w_1$ to the sum values. The total increase is at most
$$
 2^{a-1}(2^a-1)s_2^a+(1-a)w_2^a\le B(s_2,w_2),
$$
by $2^a-1\le a$ and $B(s,w)\ge\max(w^a,2^{a-1}s^a)$. The latter follows from $u^a+v^a\ge(u+v)^a$ applied to $w e^{\pm z}$. This proves subadditivity.

It follows that $v\ge B(P,1)$. Thus the adverse case $DQ<0$ requires $D<0$, $Q>0$, and $d>0$.

## 3. Balancing the entries

Put $U(t)=\sinh t\sinh(at)$ and $V(t)=\cosh t\cosh(at)$. Denote by $U_+,V_+$ the sums of $w_i^b U(d_i), w_i^b V(d_i)$ respectively over $i=1,2$. Then
$$
 W\ge 16(U(d)+U_+)(V(d)+V_+). \tag{1}
$$
In the product expansion defining $W$, index the six entries by $\ell=(i,\pm)$ and put $r_\ell=\pm d_i$, $h_\ell=w_i^b e^{\pm p c_i}$. Grouping ordered indices with their reversals gives
$$
 W=\sum_{\ell,m} h_\ell h_m
 [\cosh(p(r_\ell-r_m))-\cosh((2-p)(r_\ell-r_m))].
$$
The bracket is nonnegative, unchanged on flipping both signs. The arithmetic-geometric mean inequality therefore lowers the sum to its value with every $c_i=0$. At zero the difference of the two squares factors as (1).

In the adverse case $|D|\le4\sinh^2 d$ since $P\ge1$. By (1), dropping $U_+V_+$, it suffices to prove
$$
 v < C+2K V_++2L U_+,\quad
 C=\frac{\sinh((1+2a)d)}{\sinh d},\quad
 K=\frac{\sinh(ad)}{\sinh d},\quad L=\frac{\cosh d\cosh(ad)}{\sinh^2 d}. \tag{2}
$$
Indeed $C=\cosh(2ad)+2U(d)V(d)/\sinh^2d$. Write $E=V_++U_+=\sum_{i=1,2}w_i^b\cosh(pd_i)$. Jensen for the four positive cross products $w_i e^{\pm2d_i}$ gives
$$
 v\le k^2(E/k)^\theta.
$$
Also $U_+\ge (2a/p^2)(E-k)$. This follows from $2U(t)=\cosh(pt)-\cosh((1-a)t)$ by the power series and $\sum_{i=1,2}w_i^b\le k$.

## 4. A scalar inequality with equality approached at the lower threshold

First,
$$
 C+2kK>1+2a+2ka\ge k^2 .
$$
For the strict sign multiply by $\sinh d$ and compare power series. The linear terms agree and each odd degree $m\ge3$ has excess proportional to $(1+2a)^m-(1+2a)-2k(a-a^m)>0$. The weak inequality follows from $k\le1+2a$.

For $E\le k$ we have $C+2K E>1+2a+2aE$ since $K\le a$. To see that the latter dominates $k^2(E/k)^\theta$, if $k\ge1+a$ use the tangent at $E=k$, of slope $\theta k\ge2a$. Otherwise the global maximum of $k^2(E/k)^\theta-2aE$ is $(1-\theta)k^2(k/(1+a))^\alpha\le(1-\theta)(1+a)^2=1-a^2$. This proves (2) in this range since $L>K$.


For $E>k$ and $0<d\le3/2$, we have
$$
 \frac{L}{K}=\coth d\,\coth(ad)\ge\frac{11}{15a},\qquad
 K\ge a\,d/\sinh d\ge 7a/10.
$$
Here $\coth(3/2)>11/10$ and $\sinh(3/2)<15/7$, for example by $e^{3/2}<4.49$ using the exponential series through degree seven and a geometric tail. Hence
$$
 \frac{1+a}{a}\left[K+\frac{2a}{p^2}(L-K)\right]
 \ge \frac{7}{10}\frac{37/15+a^2}{1+a}\ge \frac{3-a}{2}\ge k .
$$
For the middle inequality clear denominators and use $a\le2/5$. The last follows from $2^t\le1+t$ for $0\le t\le1$. In (2), this proves that the extra cost $2K(E-k)+2(L-K)U_+$ covers at least $\theta k(E-k)$, the increment of the tangent bound at $k$.

Finally suppose $d\ge3/2$. We have $C\ge e^{2ad}$ and $K\ge(1-e^{-3a})e^{-(1-a)d}$. Maximizing over $E\ge0$ gives
$$
 k^2(E/k)^\theta-2KE
 \le (1-\theta)k^2\left(\frac{ak}{(1+a)K}\right)^\alpha
 \le e^{2ad}(1-\theta)k^2
 \left(\frac{ak}{(1+a)(1-e^{-3a})}\right)^\alpha .
$$
The last coefficient of $e^{2ad}$ is strictly below one. Indeed $a/((1+a)(1-e^{-3a}))$ increases since $e^{3a}>1+3a+3a^2$. Use $k\le2^{5/12}<1.34$, $\alpha\ge2/5$. For $a\le1/4$ use $1-e^{-3/4}>0.52$, giving a coefficient bounded by $1.29(0.52)^{2/5}<1$. For $a\ge1/4$ use $1-e^{-6/5}>0.69$, giving at most $1.08(0.56)^{2/5}<1$. These rational comparisons follow by fifth powers and the exponential lower series through degree four. This proves (2) and the theorem.

## 5. Scope

This is a hand proof pending independent review. The family of graphs in [De Rosa, Firester and Tsiamis, Remark 2](https://arxiv.org/pdf/2609.20459#page=30) belongs to this class, as do the lower endpoint perturbations in [the projection theorem](power-window.md). The common-product assumption is substantive. Two general planes need not have proportional triples of products, and the proof uses the equality of those products both for balancing and for the sign reduction. No general implication from projection to AC is used.

## 6. Reproduction

[PowerOrbit.lean](PowerOrbit.lean) checks the arithmetic-geometric mean step, several scalar comparisons and the implication of (2) for the trace bound. The hyperbolic, extremal and geometric parts are hand proofs. Run **python3 -W error -B power_orbit.py** with NumPy 2.2.5. The [script](power_orbit.py) checks rational margins exactly and tests the hyperbolic reductions numerically on 360,000 synthetic pairs with both nearly zero and very unequal products. The [separate unconstrained search](trace_search.py) used NumPy 2.2.5 and SciPy 1.15.3 with 120 starts at each of five powers. The computed ratios approach minus one near the lower threshold. Convergence of this local search neither proves global optimality nor certifies the sign at the threshold. The reduction to positive diagonal orbits was motivated by the near equality of the three product ratios in these experiments. Priority has not been established.
