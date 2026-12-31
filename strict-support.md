# Which areas admit strictly convex extensions with simple gradients?

**Result.** For a positive, unoriented, continuously differentiable $k$-area on the nonzero simple vectors of a finite-dimensional real space, the following are equivalent.

1. Distinct planes have different kernels of their normalized first variation projections.
2. Every plane has a linear projection that strictly decreases the area of each nonzero simple vector spanning a different plane.
3. The area is the restriction of **some strictly convex norm**, continuously differentiable off zero on the full exterior space, with simple gradients on simple inputs.

In the language of [Jakimiuk, Kolasiński and Leśniak (JKL), 8.24–25](https://arxiv.org/pdf/2607.22782v1#page=34), the last norm is totally convex. The result gives a necessary condition for AC by JKL 4.7. The [smooth counterexample](strict-four.md) proves that the condition is insufficient for AC even with positive curvature. The norm in item 3 need not be a preassigned ambient norm.

## Proof

Use oriented simple representatives $x$ of area one. They form a compact centrally symmetric set $C$ in the exterior space $E$. Fix a plane $T$ and its normalized first variation projection $P_T$ onto $T$, so that the derivative of log area under $I+hL$ equals $\operatorname{tr}(P_T L)$ at $h=0$. For a direct construction, choose a complementary space and a basis for $T$. On changes of basis in $T$ the derivative is the trace, and on maps vanishing on $T$ it is zero. Its remaining components give the unique upper right block of the projection with block rows $[I\ B]$ and $[0\ 0]$. In particular this projection varies continuously.

The rank-one map $\Lambda^kP_T=xg_x$ gives a simple functional with $g_x(x)=1$, annihilating $\ker P_T$ in each argument. The logarithmic derivative of its absolute value on a moving frame is $\operatorname{tr}(P_TL)$, by the derivative of a determinant. More generally, a simple functional nonzero at a plane determines the projection onto that plane along its annihilator. At a positive stationary point of its absolute value divided by area, this projection must be the normalized first variation projection.

Assume item 1. Maximize $|g_x|$ on $C$. Every maximizer is stationary with positive value, hence has the same projection kernel as $T$. Item 1 forces its plane to be $T$. Thus $|g_x(y)|<1$ unless $y=\pm x$, proving item 2. Conversely a projection as in item 2 must agree with $P_T$ by stationarity. Two equal kernels would give proportional functionals with different unique maximizing planes, impossible. Item 3 implies item 2 by strict convexity, since the norming gradient at a simple input is simple and supplies the projection.

Here is the extension step from item 2. The preceding argument gives $g_x(y)<1$ for every $y\in C$ distinct from $x$, including $-x$. Prescribe value one and gradient $g_x$ on $C$, and value $1/2$ and gradient zero at zero. These data have continuous gradients and satisfy the supporting inequalities, strictly at distinct points. [Azagra and Mudarra, Theorem 1.10](https://arxiv.org/pdf/1507.03931#page=7) gives a convex $C^1$ interpolant $f$ on $E$. Average with its reflection to make it even.

One extra step ensures strict convexity of the **unit ball**. Let $K=\operatorname{conv} C$, write $h_K$ for its support function, and integrate with respect to uniform probability on an auxiliary Euclidean unit sphere in $E$. Add to $f$ the even convex function
$$
 b(z)=\int (\langle u,z\rangle-h_K(u))_+^2\,du.
$$
This function is $C^1$ by differentiation under the integral, with zero value and gradient on $K$. It tends to infinity at infinity, by integrating over a fixed-size cap facing $z$. If a segment has an endpoint outside $K$, then for a positive measure set of directions the corresponding affine function is positive at that endpoint and nonconstant on the segment. The strict midpoint inequality follows for $b$ on this segment. The same argument works on a line with its two unit directions.

Inside $K$ the only points where $f=1$ are the members of $C$. Indeed equality at a convex combination would force every point used with positive coefficient to have the same supporting gradient, by differentiability. The strict inequalities rule this out for distinct points. Nor can a nonconstant segment lie entirely in $C$ at level one, for the same reason. Thus the bounded symmetric sublevel body $f+b\le1$ has no nonconstant segment in its boundary. It contains zero in its interior. The radial derivative on the boundary is positive by convexity and the value at zero. Its gauge is therefore $C^1$ away from zero by implicit differentiation, equals one on $C$, and has gradient $g_x$ there since $g_x(x)=1$. This proves item 3.

**Comparison.** The convex interpolation theorem and the implication from total convexity to projections are established results. The extra integral preserves all the prescribed values and gradients while excluding new boundary segments. The [flat-family example](atomic-total.md) explains why mere differentiability with total convexity cannot replace strictness in item 3. This is a hand proof, with priority for the equivalence unverified.
