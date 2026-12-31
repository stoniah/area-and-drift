# Arbitrarily small four-plane averages in one strictly supported area

The Lipschitz bound on first derivatives in the [local theorem](horizontal.md) matters. Here a single positive unoriented two-area on $\mathbb R^4$ with **all** local $C^{1,\alpha}$ regularities, $0<\alpha<1$, has strictly area-decreasing projections at every plane, yet violates even the local atomic rank condition. The supports of the violating measures converge to one plane. The local weak scalar trace inequality fails too. By [strict support](strict-support.md) the area admits a strictly convex totally convex $C^1$ norm extension. The higher Hölder assertion here concerns the area on frames only.

## 1. Construction

Use the coordinates, patch and $r=10^{-6}$ of [the smooth example](strict-four.md). For $0<s\le1/100$ put $p(s)=s/\log(1/s)$, extend it oddly and put $p(0)=0$. This is $C^1$ with $p'(0)=0$. Define $\psi(v)=\int_0^v p(s)\,ds$ and $b(t)=\exp(-1/t^8)$ for $t\ne0$, $b(0)=0$. On $|X|\le r$ define
$$
 u=t^4v+p(v),\qquad
 g=1+b(t)+(\tfrac12+t^2)|y|^2+uv-\tfrac12 t^4v^2-\psi(v).
$$
The equation has a unique solution with $|v|<1/100$ by strict monotonicity and the endpoint values. The last three terms again form a maximum, now with respect to $|v|\le1/100$. They are nonnegative and at most $|uv|$. For $|t|\le r$ we have $0\le b''(t)\le 1/100$, strictly positive for $t\ne0$, by the formula $b''=(64t^{-18}-72t^{-10})b$ and exponential decay (for example $e^x\ge x^4/24$). In particular $b(t)\le t^2/200$.

For every $\beta>0$ the derivative $p'(s)$ is bounded below by $C_\beta |s|^\beta$ on its interval for some $C_\beta>0$, by the explicit expression $1/\log(1/|s|)+1/\log^2(1/|s|)$ away from zero. Integrating between any two points gives a lower bound $c_\beta |v_1-v_2|^{1+\beta}$ for $|p(v_1)-p(v_2)|$, since at least half the interval has $|s|\ge|v_1-v_2|/4$. Holding $t$ fixed, adding $t^4 v$ preserves this estimate. For two inputs subtract their equations and use the bounded derivative of $t^4$ to get
$$
 |v_1-v_2|^{1+\beta}\le C'_\beta (|u_1-u_2|+|t_1-t_2|).
$$
Thus $v$ is Hölder for every exponent below one. Differentiating the maximum gives
$$
 g_t=b'(t)+2t|y|^2-2t^3v^2,\qquad g_u=v,\qquad g_y=(1+2t^2)y .
$$
This follows by bounding a difference of maxima using the old and new optimizers and their continuity. At $t=0$ the ratio $g_u/u=\log(1/|v|)$ diverges. The area is $C^{1,\alpha}$ for every $\alpha<1$ but its derivative is not Lipschitz. Apply the same smooth maximum with the exterior Euclidean area as in section 3 of the smooth example. All size and gradient bounds needed there still hold.

## 2. Strict decrease

We show that at each point the area is strictly above its canonical simple support on a punctured neighborhood. Replace $g$ locally at the base point by a $C^2$ lower touching function. In the maximum formula use the trial value $v+h$ at a displacement $(s,h,w)$, keeping $v$ fixed at its base value. It is an interior trial for small displacements. The value and gradient match those of $g$. Its second derivative is
$$
 (b''+2Y-6t^2 V)s^2+8ts\,y\cdot w+(1+2t^2)|w|^2
  +(2-t^4-p'(v))h^2-8t^3vsh,
 \qquad Y=|y|^2,\quad V=v^2.
$$
Here $p'(v)\le1/2$. Convexity and the upper bound on $b''$ give $|b'|^2\le b''/4$ on this interval, using that $b''$ increases with $|t|$ there. For detail differentiate the formula for $b''$, or use directly $(b')^2/b''=64b/(64-72t^8)$ off zero. Consequently $g_t^2\le 3b''/4+12r^2(Y+V)$ and
$$
 |D(g)|\le 1/100,\qquad D(g)\le b''/2+3Y/4-V/4.
$$
Using $|8t^3vsh|\le h^2/2+32t^6Vs^2$ and the estimates of the smooth example gives the lower bound for the touching Hessian minus the simple support Hessian,
$$
 (b''/2+Y/2+V/8)s^2+h^2/4+|w|^2/2 .
$$
It is positive definite off the origin. A lower touching function stays a lower touching function under the smooth patch because $g+\phi(e-g)$ is nondecreasing in $g$. The same Hessian comparison in that patch therefore applies. At the origin the simple support is one and the formula for $g$ is strictly larger at every other nearby point. Indeed $b>0$ off $t=0$, the transverse term is positive for $y\ne0$, and when $u\ne0$ the maximum is strictly positive by the derivative at $v=0$.

For any fixed kernel, every critical point of the area in the associated graph chart is consequently a strict local minimum. Indeed the canonical support in that chart is constant at a critical point. Properness and the elementary minimax argument of [the local theorem, section 3](horizontal.md) use only $C^1$ at this step. They give a unique global minimum. Applying this to each canonical kernel proves strict decrease for all competing planes, including the trivial projected zero case.

## 3. Failure at arbitrarily small scales

Take $t>0$ arbitrarily small, $y=0$. Now
$$
 R=t g_t+u g_u=t b'(t)-t^4v^2+v p(v).
$$
It is positive at $v=0$ and negative at $v=\exp(-1/t^6)$ for small $t$. Indeed $p(v)=t^6 v$ there, whereas $t b'(t)=8t^{-8}\exp(-1/t^8)=o(t^4v^2)$. The negative value gives $\operatorname{tr}(P_X(I-P_0))=R/g<0$. At an intermediate positive root use the four signs of $t,u$ as in [equation (5)](strict-four.md). The four projections average to $P_0$. These four distinct planes approach the central plane as $t\downarrow0$, as required.

In particular the local rank criterion cannot be deduced from strict decrease under any one of these weaker Hölder regularity hypotheses. This is a hand argument. The elementary sign, matrix and Hessian steps are shared with the smooth example.
