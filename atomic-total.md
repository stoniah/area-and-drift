# Total convexity alone can leave a flat family of planes

**A negative answer to Question 11.4 as written.** For every $1\le k<n$ there is a totally convex norm of class $C^1$ away from the origin on the entire space $\Lambda^k\mathbb R^n$ whose induced area fails the atomic condition AC and hence the exposed condition EC. The key distinction is between differentiability and **strict** convexity. This example has flat faces. The strengthened question adding strict convexity remains separate.

See [Jakimiuk, Kolasiński and Leśniak (JKL), Definitions 8.24 and 4.3, Question 11.4, v1](https://arxiv.org/pdf/2607.22782v1#page=46). For $k=1$ the obstruction is elementary. The construction below includes intermediate dimensions such as two-planes in four-space. It uses the axisymmetric family studied by [De Rosa, Firester and Tsiamis (DFT), Theorem 1.3 and §4.2](https://arxiv.org/pdf/2609.20459v2#page=31). Their theorem concerns the uniform scalar condition for twice differentiable absolute norms. Here the flat example and the distinction for $C^1$ norms concern AC itself.

## 1. A norm on the full exterior space

Fix a Euclidean unit vector $e$ and set $W=e^\perp$. Split a $k$-vector orthogonally as $\xi=e\wedge a+b$ with $a\in\Lambda^{k-1}W$, $b\in\Lambda^k W$. For an absolute norm $h$ on the plane, meaning $h(x,y)=h(|x|,|y|)$, put
$$
 \phi(\xi)=h(|a|,|b|).
$$
This is a norm by coordinate monotonicity on the nonnegative quadrant and the two triangle inequalities. Monotonicity follows by convexity and reflections. If $h$ is $C^1$ off zero, so is $\phi$. At a zero block the corresponding partial of $h$ vanishes by reflection symmetry, and the block gradient extends continuously by zero.

**Every such norm is totally convex in the full sense of JKL 8.24.** When $\xi$ is simple with $a\ne0$, its plane meets $W$ in a $(k-1)$-plane. Choosing a basis there and one more vector with $e$-component one shows $a$ is simple and $b=v\wedge a$ for some $v\in W$. At nonzero blocks the gradient of $\phi$ is a linear combination of $e\wedge a$ and $b$, hence simple. The zero-block cases follow directly. Euler's identity gives a nonzero norming gradient at every nonzero simple input. The associated integrand on a plane $T$ equals $h(|\Pi_Te|,|\Pi_{T^\perp}e|)$ by evaluating on a Euclidean unit simple representative.

## 2. Explicit counterexample

Take as the unit ball of $h$ the sum of the Euclidean unit disk and the segment $\{0\}\times[-1,1]$. Its gauge in the nonnegative quadrant is
$$
 h(x,y)=
 \begin{cases}
  x & 0\le y\le x,\\
  (x^2+y^2)/(2y) & y>x.
 \end{cases}
$$
Indeed membership in the $r$-fold ball is $x^2+((y-r)_+)^2\le r^2$. Both first derivatives agree on $x=y>0$, and the even extension is $C^1$ away from zero, including on the axes.

Choose a Euclidean unit simple $(k-1)$-vector $a$ in $W$ (the scalar one if $k=1$), and a unit $v$ in $W$ perpendicular to its plane. Let $\xi_t=(e+tv)\wedge a$ for $|t|<1$. Then $\phi(\xi_t)=1$ and the gradient at each is $e\wedge a$. The plane $T_t$ varies, while the simple supporting covector remains fixed.

In general a simple support $\eta$ with $\eta(\xi)=1$ gives the normalized projection $P_T$ onto $T$ along the common kernel of the factors of $\eta$. Indeed $\Lambda^k P_T=\xi\eta^\top$, and differentiating the determinant on $T$ gives $\eta(K_L\xi)=\operatorname{tr}(P_TL)$ for the exterior derivation $K_L$. This is precisely the normalized first variation in [the rank calculation](atomic.md). Here $P_{T_t}$ fixes the plane of $a$, sends $e$ to $e+tv$ and kills $W$ orthogonal to the plane of $a$. Averaging the two projections for $t=\pm1/2$ gives $P_{T_0}$. Its transpose has rank $k$, yet the probability is not a point mass. This violates 4.3(b). Part (a) is a different question.

The same obstruction survives $C^\infty$ smoothness off zero. Instead take the unit ball $x^2+\psi(|y|)\le1$, with $\psi(t)=0$ for $0\le t\le1$ and $\psi(t)=\int_1^t (t-r)e^{-1/(r-1)}\,dr$ for $t>1$. This defines a compact convex symmetric body with interior since $\psi$ is nondecreasing, convex and unbounded. The defining function is smooth, including at the join and at zero, with positive radial derivative on the boundary. The gauge in exterior coordinates is smooth off zero by implicit differentiation of $|a|^2/r^2+\psi(|b|/r)=1$ in the positive radius $r$. Near $b=0$ the second term is identically zero. The same flat region and the same two projections remain.

[Total.lean](Total.lean) checks the first gauge's sublevel formula and the algebra of the two projections for a general linear tilt $P+tU$ satisfying $P^2=P$, $UP=U$, $PU=0$. The norm and the geometric interpretation are by hand.

## 3. What adding strict convexity does in this family

For this axisymmetric family with $C^1$ absolute $h$, the following are equivalent.

* $h$ is strictly convex in the sense of having no segment on the unit sphere.
* The induced integrand satisfies SAC.
* It satisfies EC.
* It satisfies AC.

If the unit sphere has a segment, restrict to a nondegenerate subsegment in a closed orthant and reflect it into the first quadrant. Two distinct points $(x,y)$ there give distinct planes of $(xe+yv)\wedge a$ as above. The gradients of $h$ agree on the segment interior, by differentiability and the supporting line. Thus the gradients of $\phi$ on the two lifts agree, giving the same obstruction. The implications SAC to EC to AC are JKL 4.13 and 4.18.

For sufficiency one can use the two-plane trace estimate in the proof of [DFT Theorem 1.3](https://arxiv.org/pdf/2609.20459v2#page=32). Here is why the nonuniform part only needs strict convexity and one derivative. Represent the planes by $Z\oplus\mathbb R(xe+yr)$ and $Y\oplus\mathbb R(ue+vs)$, with nonnegative Euclidean unit pairs, unit $r,s\in W$, $Z\perp r$ and $Y\perp s$ in $W$. Write $(a,b)=\nabla h(x,y)/h(x,y)$ and $(c,d)=\nabla h(u,v)/h(u,v)$. The projections are
$$
 P=\Pi_Z+(xe+yr)(ae+br)^\top,\qquad
 P'=\Pi_Y+(ue+vs)(ce+ds)^\top.
$$
This follows by the gradient formula in Section 1. Put $z=r\cdot s$, $A=yb$, $B=vd$. Euler gives $A,B\in[0,1]$. Expanding the trace and bounding the mixed projection terms gives
$$
 \operatorname{tr}(PP')\le k-1+
 (au+bvz)(cx+dyz)+\max(0,A+B-1)(1-z^2).
$$
Indeed the two extra terms are $A|\Pi_Y r|^2+B|\Pi_Z s|^2$. Each squared length is at most $1-z^2$ and at most $k-1-\operatorname{tr}(\Pi_Y\Pi_Z)$. The quadratic coefficient on the right is $\min(AB,(1-A)(1-B))\ge0$. At $z=\pm1$ the product is at most one by the two supporting inequalities, strictly below one when the two unit pairs differ. For equal pairs with both coordinates positive the coefficient is positive because strict convexity and reflection give positive partials in the interior. Only $z=1$ can give equality, and then equality requires $Y=Z$. At either endpoint of the quadrant the corresponding projections are both Euclidean orthogonal when the pairs agree, so again equality requires identical planes. This proves SAC. This argument is an adaptation of DFT's estimate, with the original curvature hypothesis unnecessary for this qualitative implication.

## 4. The converse bridge to projection tests

For any positive $C^1$ unoriented area density on simple $k$-vectors, area-decreasing projections onto every plane are equivalent to existence of **some** $C^1$ totally convex extension norm on the exterior space. The point here is existence, without requiring the originally chosen norm to work.

One implication is [JKL Lemma 8.25](https://arxiv.org/pdf/2607.22782v1#page=34). Conversely, on the compact set $C$ of oriented simple representatives with area one, each projection gives a simple support $g_x$ with $g_x(x)=1$, $g_x(y)\le1$ for every $y\in C$. These supports are unique. In a basis with target the first $k$ axes, the leading minor is fixed. First derivatives on graph directions fix all entries of the remaining block of the normalized rows $[I\ B]$ by the minors replacing a single column. All higher minors are then fixed. This argument also gives continuity in local charts. Hence $g_{-x}=-g_x$ and equality $g_x(y)=1$ forces $g_x=g_y$.

On $C\cup\{0\}$ prescribe value one and gradients $g_x$ on $C$, and value $1/2$ and gradient zero at zero. These data satisfy the supporting inequalities, with matching gradients at equality. By [Azagra and Mudarra, Theorem 1.10](https://arxiv.org/pdf/1507.03931#page=7) there is a convex $C^1$ interpolant. Average with its reflection and add $(|x|-R)_+^2$ for a radius $R$ containing $C$ in its interior. The resulting sublevel set at one is a compact symmetric convex body containing zero in its interior. Its boundary gradients are nonzero since the value at zero is smaller. Its gauge is $C^1$ away from zero by implicit differentiation along rays, with gradient $g_x$ on $C$ since $g_x(x)=1$. This gives the desired norm. The convex extension step is an application of an existing theorem.

Thus AC forces the existence of such an extension. Indeed JKL 4.7 gives injectivity of the kernel map. The canonical projection at a plane is stationary for its own determinant objective, and a global maximizing plane gives a projection with the same kernel by first variation. Injectivity forces coincidence. To see the stationarity directly, with $P_T$ the canonical projection, the relative derivative of its determinant on the moving plane equals $\operatorname{tr}(P_TL)$, which is exactly the relative derivative of the area. Section 2 shows the converse fails for a differentiable norm with flat faces.

**Status.** Hand proof. The literal counterexample is elementary and relies on a missing strictness hypothesis. The strictly convex version for general non-axisymmetric norms is not settled by it. The [quadratic area classification](atomic-spectrum.md) is a separate positive result.
