# The scalar atomic condition for an interval of powers

> **Later result.** The [complete power classification](power-signs.md) addresses the remaining trace question in four dimensions. Statements of open cases below describe this earlier stage.


If a parallelogram is measured by the $p$-norm of its six coordinate areas, averaging first variations over several planes in four dimensions cannot imitate the rank of a single plane for
$$
 \boxed{7/5\le p\le4}.
$$
More precisely we prove the **scalar atomic condition** (SAC) on that interval. This settles the entire upper side of the [projection window](power-window.md) for the atomic condition AC in this dimension, since every $p>4$ fails AC. The lower part $p_0\le p<7/5$ is unresolved here, where $2^{1-p_0/2}=2p_0-1$. There is no suggestion that $7/5$ is sharp. The [fourth-power proof in arbitrary dimension](quartic-atomic.md) uses a different argument.

The challenge is to compare the sensitivities of **two** different planes. Each of the two projections already decreases the areas of all other planes throughout the larger projection window. That statement controls determinants. Here we need a trace. The proof uses two estimates. If a pair violates SAC, the six coordinates must be close in a specific sense. For such pairs, group the three complementary pairs of coordinates according to the signs of their contributions. One group controls how far the planes are from intersecting. Only the other group can contribute the dangerous part of the change in gradient.

## 1. Notation and reduction

Use the paired Plücker coordinates $(12,34),(13,-24),(14,23)$ and let $J$ swap partners. Write $i'$ for the partner of $i$. Use unit representatives $t,u$ of two distinct planes, so
$$
 \|t\|_p=\|u\|_p=1,\quad t^\top Jt=u^\top Ju=0.
$$
Write $g_i=|t_i|^{p-2}t_i$, $h_i=|u_i|^{p-2}u_i$, with value zero at zero. Put
$$
 A=g^\top u,\quad B=h^\top t,\quad D=t^\top Ju,\quad Q=g^\top Jh.
$$
For the normalized first-variation projections $P_t,P_u$ the exact SAC gap is
$$
 G=2-\operatorname{tr}(P_tP_u)=1-AB+DQ. \tag{1}
$$
Indeed, represent $t,g$ by skew matrices $T,H_g$ with the actual signed entries in the upper triangle. Differentiating the area under a linear map gives $P_t=-T H_g$. For arbitrary skew matrices one has
$\operatorname{tr}((T H_g)^2)=2(t^\top g)^2-(t^\top Jt)(g^\top Jg)$ by expansion. Polarize separately in $t$ and $g$. The four mixed terms on the left have equal trace by cyclicity and transposition. This gives (1).

Orient $u$ so $A+B\ge0$. With $d=t-u$ put
$$
 L=d^\top(g-h)=2-A-B,\qquad
 0<L\le2,\qquad 1-AB\ge L(1-L/4). \tag{2}
$$
Strict positivity follows by coordinatewise monotonicity. A failure $G\le0$ therefore requires $DQ<0$.

## 2. A uniform bound on the adverse product

For $4/3\le p\le4$, put $c=|1-2/p|\le1/2$. Let $z_i$ be $t_i u_{i'}$ raised to power $p/2$ with sign retained. Then $\sum|z_i|\le1$ by Cauchy. The two numbers $D,Q$ in some order are the sums of signed powers of $z_i$ with exponents $1-c,1+c$. Flip all $z_i$ for this estimate alone so the former sum is positive and the latter negative. Write $r,s$ for the sums of positive and absolute negative entries. There are at most five positive entries, so Jensen and subadditivity give
$$
 -DQ\le (5^c r^{1-c}-s^{1-c})(s^{1+c}-5^{-c}r^{1+c}).
$$
Both factors must be positive, implying $0<r/s<5^{c/(1+c)}<5$. Factor out $s^2$ and hold $r/s$ fixed. The remaining factors both increase with $c$, so substitute $1/2$. By homogeneity take $r+s=1$ for an upper bound. This gives
$$
 -DQ\le\sqrt{rs}(\sqrt5\,s+r/\sqrt5)-s^2-r^2
 \le (1+4s)/(2\sqrt5)-s^2-(1-s)^2 < 1/3 .
$$
For the last inequality replace $\sqrt5$ by $11/5$ and complete the square. In view of (2) and monotonicity up to two, a counterexample must satisfy
$$
 0<L<2/5,\qquad -DQ>9L/10. \tag{3}
$$

## 3. Powers below two

For $7/5\le p<2$, $c=2/p-1\le3/7$. Now $Q$ is the sum with exponent $1-c$. The preceding bound on $r/s$ and $r+s\le1$ give
$$
 |Q|\le (a-1)(1+a)^c,\qquad a=5^{c/(1+c)}.
$$
Indeed maximize $5^c r^{1-c}-s^{1-c}$ at $r/s=a$ after normalizing the sum. Here $a\le5^{3/10}<13/8$ and $(21/16)^{3/7}<57/50$, by integer powers. Consequently $|Q|/2^c<(5/8)(57/50)<(9/5)(p-1)$.

Write $L_i=d_i(g_i-h_i)\ge0$. If $d_i\ne0$, its secant slope
$$
 C_i=(g_i-h_i)/d_i=(p-1)\int_0^1 |u_i+v d_i|^{p-2}\,dv
$$
is at least $(p-1)((|t_i|+|u_i|)/2)^{p-2}$ by convexity of the negative power and the triangle inequality. The possible singularity is integrable. The vector of these average magnitudes has $p$-norm at most one. Hence for a pair with both differences nonzero, $\sqrt{C_i C_{i'}}\ge(p-1)2^c$. Since
$$
 D=-\tfrac12 d^\top Jd=-\sum_{\rm pairs}d_i d_{i'},
$$
we obtain $|D|\le L/(2(p-1)2^c)$ by the arithmetic-geometric mean inequality. This contradicts (3).

## 4. Powers above two

For $2<p\le4$ use the same secant slopes with the integral defining them also at equal entries. Then $L_i=C_i d_i^2$ and
$$
 \sqrt{C_i C_{i'}}\le(p-1)2^{-(p-2)/p}\le 3/\sqrt2<9/4. \tag{4}
$$
Indeed the vector of slopes has $\ell_{p/(p-2)}$ norm at most $p-1$ by the integral and the unit ball property of the segment. The middle expression increases with $p$ by logarithmic differentiation.

Set $\lambda_t=g^\top Jg/2$ and $\lambda_u=h^\top Jh/2$. For the three pairs, indexed once each, put $D_i=-d_i d_{i'}$. We have
$$
 D=\sum D_i,\qquad Q=\lambda_t+\lambda_u+\sum C_i C_{i'}D_i . \tag{5}
$$
Suppose $G\le0$. Call the pairs with $D_iD>0$ the first group. Write $fL$ for their combined contribution to $L$, counting both coordinates. Thus $0<f\le1$.

### 4.1. Cost of the two individual gradients

For each first-group pair,
$$
 -\operatorname{sgn}(D)\lambda_t\le (2/3)\sqrt{C_i C_{i'}} , \tag{6}
$$
and similarly for $\lambda_u$. To check this assume the left side is positive. Write $x\le y$ for the smaller two absolute products of paired entries of $t$, and $z=x+y$ for the largest. All are positive since otherwise $\lambda_t=0$. The largest product has the sign of $\lambda_t$ and the smaller two have the opposite sign. As in the [projection proof](power-window.md),
$$
 |\lambda_t|=z^{p-1}-x^{p-1}-y^{p-1},\qquad
 2(x^{p/2}+y^{p/2}+z^{p/2})\le1 .
$$
For either smaller product $m$ this implies
$$
 |\lambda_t|\le(p-1)x z^{p-2}\le\frac{p-1}{3}m^{(p-2)/2}
$$
by $p\le4$ and $3z^{p/2}\le1$. For the largest,
$$
 |\lambda_t|\le (1-2^{2-p})z^{p-1}\le\tfrac14 z^{(p-2)/2}.
$$

Every slope satisfies $C_i\ge(3/4)|t_i|^{p-2}$. The only loss is for opposite signs with $r=|u_i|/|t_i|\le1$, where $(1+r^{p-1})/(1+r)\ge1-r+r^2\ge3/4$. For the largest product this proves (6) with $1/3$. For a smaller product, $d_i d_{i'}$ has the sign of $\lambda_t$, opposite to $t_i t_{i'}$. Hence at one index $t_i d_i<0$. There $u_i$ has the same sign as $t_i$ and larger magnitude, so $C_i\ge(p-1)|t_i|^{p-2}$. Combining the bounds gives coefficient at most
$$
 \frac{p-1}{3\sqrt{3(p-1)/4}}\le\frac23.
$$
Swapping the planes reverses both differences and preserves their product, giving the other inequality in (6).

Since $|D|\le\sum_{\rm first}|D_i|$, (6) and $2\sqrt{C_iC_{i'}}|D_i|\le L_i+L_{i'}$ yield
$$
 -D(\lambda_t+\lambda_u)\le (2/3) fL. \tag{7}
$$
If the left side is negative, this is automatic.

### 4.2. Cost of the change in gradient

The last sum in (5) can hurt only on pairs outside the first group. Their cost in $-DQ$ is at most $(9/8)|D|(1-f)L$ by (4). If there is any such pair, there are at most four coordinates in the first group. The scalar estimate
$$
 L_i\ge 2^{2-p}|d_i|^p
$$
follows by minimizing the integral defining the slope on an interval of given length, centered at zero. Thus
$$
 |D|\le\tfrac12\sum_{\rm first}d_i^2
 \le\tfrac12 4^{1-2/p}(2^{p-2} f L)^{2/p}
 \le 2\sqrt{fL}.
$$
For the last step use $2^{3-8/p}\le2$ and $fL<1$. With $L<2/5$, the cost is at most $(3/2)\sqrt f(1-f)L$. The same bound holds when all pairs belong to the first group because then the cost is zero.

Adding (7) gives the contradiction
$$
 -DQ/L \le \tfrac23 f+\tfrac32\sqrt f(1-f)
 \le\tfrac23 f+\tfrac34(1-f^2)\le\tfrac34+\tfrac4{27}<9/10 .
$$
The second step uses $2\sqrt f\le1+f$. At $p=2$, $Q=D$ and (1) is immediate. This completes the proof.

## 5. Meaning and limits

A positive average $P$ of the projections, normalized to total mass one, has trace two. If its image were contained in a two-plane $T$, then $\operatorname{tr}(P_T P)=2$ would contradict the strict trace inequality unless the averaging measure were concentrated on $T$. This proves AC and the rank statement. In particular for $p\ge2$ in four dimensions we now have equivalence of SAC, AC, kernel injectivity and the all-plane projection test for these particular areas. We make no such implication for arbitrary integrands.

The comparison concerns the coordinate-minor family in [De Rosa and Tione, Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26) and the general hierarchy in [Jakimiuk, Kolasiński and Leśniak](https://arxiv.org/abs/2607.22782). It leaves the general questions there unresolved. This is a hand proof pending independent review. Priority is unsettled.

## 6. Quantitative consequence and prior work

The proof actually gives $G\ge L/540$. For $L\ge2/5$ use the uniform product bound and $L\le2$. Below $2/5$ the cost divided by $L$ is at most $3/4+4/27$ above power two, and at most $57/64$ below it. The difference $9/10-(3/4+4/27)$ equals $1/540$. This argument uses the estimates whenever $DQ<0$, without assuming an actual failure.

For $7/5\le p\le2$, $L\ge(p-1)\sum_i d_i^2$ since all coordinates have absolute value at most one. For $2<p\le4$ we have $L\ge2^{2-p}\sum_i|d_i|^p$. Normalizing the representatives in Euclidean norm changes distances by at most a fixed factor. For unit Euclidean bivectors the absolute inner product is the product of the two principal cosines. The sum of the two squared principal sines is at most twice one minus twice that product. Thus the gap controls the distance between orthogonal projection matrices to power $\max(2,p)$. Including the two area factors, bounded below on Euclidean unit vectors, preserves this estimate. In particular **USAC holds for $7/5\le p\le2$** in dimension four. For $p>2$ the quadratic exponent is impossible. Compare the plane of $e_1,e_2$ with that of $e_1,e_2+s e_3$. Formula (1) gives $G=|s|^p/(1+|s|^p)$.

[De Rosa and Tione, Theorem 6.1 and Remark 6.4](https://arxiv.org/pdf/2011.09922#page=24) proved AC1, the rank inequality without rigidity, in this dimension for every power. [De Rosa, Firester and Tsiamis, Theorem 1.2 and Remark 2, v2](https://arxiv.org/pdf/2609.20459v2#page=3) established USAC in every dimension in a one-sided range up to two, including $[1.65,2]$ here. They already disprove SAC for every $p>4$. Their specific graphs also give failure of AC by the short calculation in [section 8 of the projection note](power-window.md). The present comparison extends the lower range in four dimensions and supplies a positive result between two and four. This does not decide the corresponding general-dimensional problem.

## 7. Checks

[PowerTrace.lean](PowerTrace.lean) checks eight statements including the scalar reduction, rational margins, the small-pair estimate and the full signed group comparison from the block inequalities for arbitrary finite index sets. The geometry, inequalities for real powers and derivation of the block hypotheses remain hand proofs. Run **python3 -W error -B power_trace.py** using NumPy 2.2.5. The [script](power_trace.py) compares independent cofactor and skew matrix calculations, the gap and intermediate bounds on 24,000 synthetic pairs at each of 13 powers. This floating-point diagnostic cannot certify universal inequalities.
