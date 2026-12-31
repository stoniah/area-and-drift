# Which powers of coordinate area satisfy the atomic condition?

Measure an oriented parallelogram in four dimensions by the $\ell_p$ norm of its six signed coordinate areas. Does an average of the first variations of different planes necessarily have rank greater than two? A single plane always gives rank two. This question tests whether a mixture of tangent planes can imitate a single plane in the first variation.

**Proposed classification on $G(4,2)$.** Let $1<p<\infty$ and define $p_0$ by
$$
 2^{1-p_0/2}=2p_0-1,\qquad p_0=1.167278434\ldots .
$$

| Property | Exactly the following powers |
|---|---|
| A linear projection onto each plane decreasing area on all other planes | $p_0\le p\le4$ |
| Atomic condition AC, exposed condition EC, scalar atomic condition SAC | $p_0\le p\le4$ |
| Quadratic exposed condition QEC, uniform scalar atomic condition USAC | $p_0<p\le2$ |

The first row concerns parallelograms. Contractivity on the entire exterior space for the given norm is a separate question. The coincidence of the first two rows is special to this family. See [a smooth counterexample for other norms](strict-four.md).

Here is the step that completes the table. The [trace formula](power-trace.md) associates to the plane $T$ a projection $P_T$ onto it, normalized so the first variation of log area under a linear velocity $L$ is $\operatorname{tr}(P_T L)$. The strong pairwise test SAC is
$$
 G(T,S)=2-\operatorname{tr}(P_TP_S)>0\qquad (T\ne S).
$$
The [trace theorem](power-trace.md) proves it on $[7/5,4]$. The [orthant theorem](power-orthant.md) gives it on the rest of the proposed range when the two lists of areas admit compatible signs. We prove it below for **all remaining pairs**, including changes of sign in any subset of the six entries.

The proof is computer assisted. The geometric reductions are hand arguments. The last inequalities are checked by integer arithmetic with a separate rational replay. Only selected implications are formalized in Lean. The result remains subject to independent review.

## 1. Why three pairs suffice

Use the [midpoint notation](power-center.md). We give the main identities again since the signs now matter. For unit $\ell_p$ representatives $t,u$, group the six entries into the three pairs
$$
 (12,34),\quad (13,-24),\quad (14,23).
$$
Let $J$ swap partners. The two simplicity equations are $t^\top Jt=u^\top Ju=0$. Write $a=p-1$, $b=p/2$, $\gamma=1-b$ and $j_a(x)=\operatorname{sgn}(x)|x|^a$. We only need $p_0\le p\le7/5$. Put
$$
 m=(t+u)/2,\quad v=(t-u)/2,\quad
 M=(j_a(t)+j_a(u))/2,\quad H=(j_a(t)-j_a(u))/2.
$$
For each pair $i$ with entries $k,l$, set
$$
 X_i=m_km_l,\quad Y_i=v_kv_l,\quad L_i=M_kM_l-H_kH_l,
$$
$$
 U_i=(m_kM_k+m_lM_l)/2,\quad V_i=(v_kH_k+v_lH_l)/2.
$$
Let $U,V,L$ denote the sums of $U_i,V_i,L_i$. Both costs $U,V$ are positive for different planes by strict monotonicity of signed powers. Swap $m,v$ and $M,H$ simultaneously by negating $u$ if needed so $U\ge V$. A pair is **crossed** if $|v_k|>|m_k|$ or $|v_l|>|m_l|$. If there are no crossed pairs, use the orthant theorem.

Write $D=t^\top Ju$ and $Q=j_a(t)^\top Jj_a(u)$. The trace gap multiplied by the product of the $p$th powers of the norms is
$$
 W+DQ,\qquad W=16UV-4(m\cdot H)(v\cdot M)\ge16UV .
$$
Here $m\cdot H+v\cdot M=0$ by equality of the norms. Only $DQ<0$ needs work. We can make $D<0$ and $Q>0$ by changing the sign of one entry in each pair for **both** vectors. Both simplicity equations are preserved. We have
$$
 \sum_i X_i=-\sum_i Y_i,\qquad D=-4\sum_i Y_i,\qquad Q=2L.
$$

Put $\tau=U/V$. The case $1\le\tau\le2$ is elementary. Before any rescaling, $2(U+V)=1$, so $W\ge4\tau/(1+\tau)^2\ge8/9$. We check $-DQ<8/9$. As in [the signed-product estimate](power-trace.md), put $c=2/p-1\le5/7$ and split the six signed powers $j_b(t_k u_{k'})$ into positive and negative parts of total magnitudes $r,s$. Here $k'$ is the partner of $k$. We have $r+s\le1$ by Cauchy–Schwarz. At most five entries are positive. Jensen's inequality for the two powers and subadditivity of the smaller power give
$$
 -DQ\le(5^c r^{1-c}-s^{1-c})(s^{1+c}-5^{-c}r^{1+c}).
$$
Both factors on the right are positive. Normalize $r+s=1$ by homogeneity for an upper bound. The second factor requires $r/s<5^{c/(1+c)}<5$. Factoring out $s^2$ shows both remaining factors increase as $c$ increases up to $5/7$. At that endpoint take 256 equal intervals for $r$. Bound the first factor at the right and the second at the left. The [rational checker](sign_recheck.py) certifies the claim using integer seventh powers.

## 2. A supporting line separates the three pairs

From now on $\tau\ge2$. Rescale $t,u$ together until the sum of the negative magnitudes of $X_i$ is one. This is possible since $D<0$, and the terms $W,DQ$ have the same homogeneity. Then
$$
 r_i=(-X_i)_+,\quad \sum_i r_i=1,\quad
 y=\sum_i Y_i\in(0,1],\quad |X_i|\le1.
$$
It suffices to show $yL<2UV$. The difficulty is that this compares **products** of sums. A supporting line to a square converts it into three separate tests. For a common price $s>0$ define
$$
 P_i=L_i-2s(U_i+\tau V_i)+2s^2\tau\min(1,(Y_i)_+).
$$
If $\sum_i P_i<0$, then
$$
 L<2s(U+\tau V)-2s^2\tau y .
$$
Indeed the capped positive parts sum to at least $y$. Multiplying by $y$ and using $U=\tau V$, the right side becomes $2UV-2\tau(V-sy)^2$.

The following table supplies a common price $s$ and two intercepts $A>B>0$. Decimal entries are exact.

| $\tau$ | $s$ | $A$ | $B$ |
|---|---:|---:|---:|
| $[2,3]$ | .44 | .490 | .370 |
| $[3,4]$ | .40 | .520 | .330 |
| $[4,6]$ | .35 | .590 | .310 |
| $[6,9]$ | .30 | .630 | .280 |
| $[9,12]$ | .26 | .630 | .260 |
| $[12,18]$ | .22 | .635 | .250 |
| $[18,25]$ | .19 | .665 | .255 |
| $[25,\infty)$ | $1/6$ | .695 | .260 |

**Pair bounds.** We first dispose directly of a large-scale case in §3. For every remaining configuration, in each row,
$$
 \begin{array}{ll}
 P_i<A &\text{for an ordinary pair with } X_i\ge0,\\
 P_i<-(A+B)r_i &\text{for an ordinary pair with } X_i<0,\\
 P_i<B-(2A+B)r_i &\text{for a crossed pair.}
 \end{array} \tag{1}
$$
In either ordinary case $P_i<A-(2A+B)r_i$ since $r_i\le1$. This weaker bound also holds for a crossed pair. Use the smaller intercept $B$ on one crossed pair and $A$ on the other two. The three intercepts sum to $2A+B$, exactly the amount subtracted since $\sum r_i=1$. This gives the desired strict inequality.

The scores are affine in $\tau$ within each row. We check the finite endpoints. For the unbounded last row we prove monotonicity below. The prices and intercepts are auxiliary certificates. Their optimal values play no role.

## 3. Two coordinate ratios and one scale

For one pair suppress $i$. Factor each $(|m_k|,|v_k|)$ as $d_k(t_k',u_k')$ with $d_k=\max(|m_k|,|v_k|)$. If one $d_k$ vanishes then $X=Y=L_i=0$ and $P_i\le0$, as required. Otherwise the primed pair is $(1,z)$ or $(z,1)$ for $0\le z\le1$. In the second case the coordinate has crossed. At equality either convention gives the same costs. Put
$$
 E(z)=\frac{(1+z)^a+(1-z)^a}{2},\qquad
 F(z)=\frac{(1+z)^a-(1-z)^a}{2}.
$$
The corresponding absolute entries $(|M_k|,|H_k|)$ are $d_k^a(f_k,g_k)$ with $(f_k,g_k)=(E,F)$ in the first case and $(F,E)$ in the second. Their signs follow $m_k,v_k$, respectively, by monotonicity. Write
$$
 w=d_k d_l,\qquad x=t_k't_l',\quad z'=u_k'u_l',\quad
 X=\epsilon w x,\quad Y=\delta w z',
$$
where $\epsilon,\delta\in\{1,-1\}$ with arbitrary choices on zeros. In particular $wx\le1$. Define
$$
 \ell=\epsilon f_k f_l-\delta g_k g_l,\qquad
 C=2s\sqrt{(t_k'f_k+\tau u_k'g_k)(t_l'f_l+\tau u_l'g_l)} .
$$
Then $L_i=w^a\ell$ and $2s(U_i+\tau V_i)\ge C w^b$ by the arithmetic-geometric mean inequality. Also $\ell\le1$ by Cauchy–Schwarz since $E^2+F^2$ is the mean of $(1\pm z)^{2a}$ and $2a<1$. If both coordinates are ordinary and $\epsilon=-1$ then $\ell\le0$ since $E\ge F$.

### Large scales and the infinite last row

This step matters because $w$ can be arbitrarily large despite $|X|\le1$. The estimate $w^b\ge w$ is only valid for $w\le1$.

First exclude a counterexample having a pair with $w>4$, $Y>0$ and just one crossed coordinate. Put $R_i=(U_i+\tau V_i)/\sqrt{2\tau}$. For a crossed coordinate the factor $t'f+\tau u'g$ is at least $\tau E(z)\ge\tau/2$. Every factor is at least $t'f+u'g=E(z)+zF(z)\ge1$ by convexity of the power $p$. All pairs with $w>1$ must be crossed since $wx\le1$. Hence $R_i\ge w^b/2$ for these pairs.

For the distinguished pair with $w>4$, some normalized $t'$ is at most $1/2$ since $x<1/4$. If both coordinates are crossed, $V_i\ge w^b/2$, already sufficient for the last-row monotonicity below. Thus we need to exclude only a **single** crossed coordinate in this argument. Its $t'=x<1/4$. We have
$$
 E(t')\ge 15/16,\qquad F(t')\le1/6.
$$
Indeed $1-E(z)$ has nonnegative even coefficients summing to at most one. For the other bound $F'(z)\le (2/5)/(1-z)$ on this interval. Consequently
$$
 R_i^2\ge (15/32)w^{1+a}> 2+w^a/6\ge 2+ L_i .
$$
The strict inequality follows from $(15/8-1/6)4^{1/6}>2$. The last inequality uses $Y>0$, so the second product in $\ell$ is subtracted. For each of the other pairs with scale $w_j\le1$ we have $L_j\le1$. For any with $w_j>1$, the cross term $2R_iR_j$ alone is greater than $w_j^a\ge L_j$ since $R_i>1$ and $b>a$. Hence $(\sum R_i)^2>L\ge yL$, as required since $(\sum R_i)^2=2UV$.

For all remaining pairs,
$$
 V_i\ge\tfrac16\min(1,(Y_i)_+).
$$
For $w\le1$ use $g_k\ge a u_k'$ in either ordering, from $F(z)\ge az$ by the power series and $E(z)\ge2^{a-1}\ge a$. Thus $V_i\ge a w^b z'\ge a w z'$. For $w>1$, $Y>0$ and both coordinates crossed, use $V_i\ge w^b/2$. For one crossed coordinate and $1<w\le4$, the arithmetic-geometric mean gives
$$
 V_i\ge \sqrt{a\,2^{a-1}}w^b z'\ge \tfrac16 w z'.
$$
In fact $36a\,2^{a-1}4^{-2\gamma}\ge6\cdot2^{-5/2}>1$. This proves that $P_i$ is nonincreasing for the last price $s=1/6$. The finite check at $\tau=25$ thus suffices.

## 4. How the finite comparison works

For each case of (1) write the desired right side as $I-J_*wx$ with $J_*=0$ if $\epsilon=1$. Thus for ordinary pairs $(I,J_*)$ is $(A,0)$ or $(0,A+B)$, and for crossed pairs it is $(B,0)$ or $(B,2A+B)$. Put $d=2s^2\tau$ if $\delta=1$ and zero otherwise. The target becomes
$$
 \ell w^a-Cw^b+d\min(1,wz')+J_*wx<I,\qquad 0<w,\quad wx\le1. \tag{2}
$$

**Scales up to one.** Set $t=w^\gamma$ and $R=dz'+J_*x$. It suffices to check
$$
 (\ell-Ct+Rt^2)t^{2/5}<I,\qquad 0<t\le1 . \tag{3}
$$
Indeed $w^a=t^{a/\gamma}$ with $a/\gamma\ge2/5$. When the bracket is negative the original expression is negative too. The integer comparison uses the derivative sign, given by $2\ell-7Ct+12Rt^2$. When $\ell\le0$, convexity of the bracket gives the claim from the value at one and its nonpositive value at zero. Otherwise the only possible interior maximum is the smaller root
$$
 t_*=\frac{4\ell}{7C+\sqrt{49C^2-96R\ell}}
$$
when the discriminant is positive. We enclose that root and use fifth powers to test (3).

**Scales above one.** Only crossed pairs occur. When $\ell\ge0$ replace $\ell w^a$ by $\ell w^b$. The program checks $C>\ell$. Thus the resulting expression is convex in $w$ between successive caps, since the nonaffine terms are negative multiples of powers strictly between zero and one. For $\ell<0$ the expression already has that property. After the last cap on an unbounded interval it is decreasing, since then $x=0$. Beyond $w=1$ it suffices to check $w=1/e$ for $e=x$ and $e=\max(x,z')$, omitting zero denominators. Divide by $w^b$. At these endpoints the test is
$$
 \max(\ell,0)+\min(\ell,0)e^\gamma-C
 +d\frac{\min(z',e)}{e^\gamma}
 +J_*\frac{x}{e^\gamma}< I e^b . \tag{4}
$$
For $k=x,z'$ bound the corresponding quotient by $\min(k,e)^b$ and also by $k/e^\gamma$ when the denominator has a positive lower bound.

### Replaying the certificate

The [integer verifier](sign_boxes.py) subdivides two coordinate ratios in $[0,1]$ and $a$ in $[171/1024,410/1024]$. The latter covers the required range by an integer comparison in the program. It uses three types, with zero, one or two crossed coordinates. When both orderings agree it suffices by symmetry to test the first ratio at least as large as the second. It tests both signs for each of $X,Y$, including the limiting cases of zero entries.

For the interval estimates $E$ decreases in the argument and $F$ increases in both argument and exponent. Bound $E$ at either endpoint by bounding its two powers separately. The base $E(z)+zF(z)$ is the mean of $(1\pm z)^p$ and increases in $z$ and in $p\ge1$. For the latter use convexity as a function of $p$ and its values at zero and one, with $z=1$ by continuity. Add $(\tau-1)u'g$ for the remaining part of each factor in $C$. Use upper bounds for $\ell,R$, a lower bound for $C$ and the adverse endpoints for $I,J_*$. Fixed-point arithmetic uses scale $2^{34}$ with rounding outwards.

The [rational replay](sign_recheck.py) verifies the power enclosures against exact integer powers, reconstructs the coverage of all 24 initial boxes and repeats the bounds with fractions. For (3) it makes the different substitution $t=u^5$ and proves positivity of
$$
 I-\ell u^2+Cu^7-Ru^{12}
$$
by subdivision of its degree-12 Bernstein coefficients when $I>0$. For $I=0$ it checks the endpoint argument directly. The programs use the same mathematical reduction. A mistake in that reduction could survive both runs.

Run **python3 -S -W error -B sign_recheck.py** with assertions enabled. There are 8,554 terminal boxes and 2,235 distinct power enclosures in the replay. Also run **python3 -S -W error -B orthant_recheck.py** for the separate same-sign part of the proof. [Lean](SignTrace.lean) checks 11 statements, including the deduction of $yL<2UV$ from the three local bounds and the cap and price algebra. The real power estimates, finite certificates, geometric interpretation and analytic consequences are outside Lean.

## 5. From the trace gap to the classification

**Ordinary conditions.** For $p_0\le p\le4$ the scalar test gives EC and hence AC. For example $I-P_T$ gives an exposing functional since $\operatorname{tr}(P_S(I-P_T))=G(T,S)$ and the value vanishes only at $S=T$. An average with image contained in $T$ would also give zero there, forcing all mass to be on $T$. Normalizing the first variation only reweights a probability by a continuous strictly positive function. Outside this interval the [projection theorem](power-window.md) gives failure of AC via two different planes with a common first-variation kernel. The implications just used then also exclude EC and SAC.

**Uniform conditions.** Write $\rho(T,S)$ for the Frobenius distance between the orthogonal projections. For fixed $p_0<p\le7/5$ the [local theorem](power-local.md) gives $G\ge c_p\rho^2$ near the diagonal. Compactness and the strict test now extend the bound to all pairs. The same argument gives a sharp global fourth-power estimate at $p_0$. For $7/5\le p\le4$ the [trace theorem](power-trace.md) gives exponent $\max(2,p)$. Area factors on Euclidean unit representatives are uniformly bounded above and away from zero. Thus USAC, and consequently QEC, hold for $p_0<p\le2$.

To check necessity for **all** quadratic exposing fields, use the conventions of [De Rosa, Firester and Tsiamis, Definition 1](https://arxiv.org/pdf/2609.20459v2#page=5). At a fixed $T$ a witness $N$ kills $T$ and $\operatorname{tr}(P_S N)$ must be bounded below by a positive multiple of $\rho(T,S)^2$. Write nearby planes as graphs $S(X)$ over $T$ with values in $K=\ker P_T$. In this splitting $N$ acts on $K$ by blocks $C_0:K\to T$ and $D_0:K\to K$. Let $f(X)$ be log area of the graph lifts of a fixed basis. Applying the velocity to the lifts changes their base by $C_0 X$ and the graph by $D_0X-XC_0X$. Therefore
$$
 \operatorname{tr}(P_{S(X)}N)=
 \operatorname{tr}(C_0X)+Df(X)[D_0X-XC_0X].
$$
Here $Df(0)=0$ by the definition of $K$. Testing both signs of every infinitesimal $X$ forces $C_0=0$ by trace duality. In particular with $N=I-P_T$ one gets $G(T,S(X))=Df(X)[X]$.

At $p_0$ take an exceptional plane of [the local theorem, §4](power-local.md). All coordinates are nonzero, so these functions are smooth there. At $p>2$ take the coordinate plane $T$ of $e_1,e_2$. Here $f$ is twice continuously differentiable. In either case a nonzero direction $V$ satisfies $D^2f(0)[V,V]=0$.

* At $p_0$, the gap on the two opposite variations $S(\pm rV+O(r^2))$ is $O(r^4)$ by the local calculation. The two-variable gap is nonnegative, symmetric and zero on the diagonal. Its Hessian is positive semidefinite and kills the diagonal directions. Hence vanishing of the quadratic term on $(V,-V)$ gives vanishing on $(0,V)$ as well. Use $G(T,S(X))=Df(X)[X]$.
* For $p>2$ take the graph replacing $e_2$ by $e_2+r e_3$. The log area is $p^{-1}\log(1+|r|^p)$.

The Hessian of $f$ is positive semidefinite by the projection inequality at $T$ or the local nonnegativity of $Df(X)[X]$. It follows that $D^2f(0)[V,\cdot]=0$. Thus $Df(rV)[D_0rV]=o(r^2)$, contradicting every QEC witness. For powers outside the projection interval, QEC is excluded by failure of AC. These implications also prove sharpness of the uniform ranges independently of any smoothness required for applications to regularity.

## 6. What this would settle

[De Rosa and Tione, Theorem 6.1 and Remark 6.4](https://arxiv.org/pdf/2011.09922#page=24) established the rank lower bound without the rigidity statement for this family in four dimensions. [De Rosa, Firester and Tsiamis, v2, Theorem 1.2 and Remark 2](https://arxiv.org/pdf/2609.20459v2#page=3) prove USAC in arbitrary dimension in a one-sided range giving $[1.65,2]$ here and disprove SAC for all $p>4$ in the relevant dimensions. Their counterexample gives the high-power failure of AC by a short additional argument in [the projection note, §8](power-window.md).

The proposed advance is an exact classification in this dimension, including a lower critical power, a quartic endpoint and the interval above two where strict positivity holds without a quadratic estimate. It is an answer for this particular family to [Jakimiuk, Kolasiński and Leśniak, Question 11.6](https://arxiv.org/pdf/2607.22782v1#page=46). It does not classify general norms, solve the arbitrary-dimensional power problem, or by itself imply a regularity theorem. In particular smoothness hypotheses in applications must be checked separately. Historical priority remains undetermined.
