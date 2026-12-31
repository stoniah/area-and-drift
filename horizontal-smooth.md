# Smooth areas with nonsingular kernel map

A smooth rule for measuring parallelepipeds assigns each plane a preferred projection. Here is a condition under which that rule comes from a smooth strongly convex norm on the whole exterior space, with simple gradients at simple inputs. It does not require checking every pair of planes or finding an extension in advance.

## 1. Statement

Use the [frame notation](horizontal.md) for a positive smooth unoriented $k$-area $F$, $0<k<n$, with $f=\log F$, $df_X(Y)=\operatorname{tr}(L_X Y)$ and $P_T=X L_X$. Smooth means $C^\infty$ on the frame domain. Define
$$
 \kappa(T)=(\ker P_T)^\perp\in G(n,k).
$$
The following are equivalent.

1. The derivative of $\kappa$ is invertible at every plane.
2. The map $\kappa$ is a smooth diffeomorphism of the Grassmannian.
3. At every frame the quadratic form $d^2 f_X[H,H]$ is positive definite on $L_XH=0$.
4. The area extends to a norm on $\Lambda^k\mathbb R^n$ smooth off zero with positive definite Hessian of its square there and with simple gradients at every nonzero simple input.
5. The scalar gap $G(S,T)$ is bounded below by a uniform positive multiple of squared Grassmannian distance for every sufficiently close pair.

In particular it suffices to check a **nonzero determinant**, without choosing its sign. This is a local version of the uniform scalar condition. The claim does not make the global scalar test or general AC follow from the determinant.

## 2. Why nonsingularity forces positivity

At a fixed frame $X$, the horizontal matrices identify with the tangent space by using graph coordinates along the kernel. The row space of $L_X$ represents $\kappa(T)$. Its infinitesimal motion in direction $H$ vanishes precisely when $dL_X[H]=B L_X$ for a square matrix $B$. Multiplying by $X$ and using $dL_X[H]X=-L_XH=0$ then gives $B=0$. On the other hand $H$ is in the nullspace of the horizontal Hessian as a bilinear form precisely when
$$
 \operatorname{tr}(dL_X[H]Z)=0\qquad (L_X Z=0).
$$
The pairing also vanishes on vertical $Z=XA$, so these equations are equivalent to $dL_X[H]=0$. This identifies the two nullspaces.

The inertia of the horizontal Hessian is independent of basis by the frame rule and locally constant when it is nonsingular. The Grassmannian is connected. In any fixed graph chart the area grows at infinity, so a minimizing graph exists. All chart directions are horizontal at that minimizer, hence the Hessian is positive semidefinite there. Under item 1 it must be positive definite there and therefore everywhere. This proves equivalence with item 3.

Item 3 gives strict projection inequalities by the [horizontal criterion](horizontal.md). Alternatively, every critical point in any one graph chart is an isolated strict minimum, so the elementary minimax argument there gives uniqueness. Thus $\kappa$ is injective and onto by existence of minima for every prescribed kernel. The inverse function theorem proves item 2. The converse is immediate.

Finally at a horizontal unit displacement $H$, for $S(t)=\operatorname{im}(X+tH)$ and $T=\operatorname{im} X$ one has
$$
 G(S(t),T)=t\,df_{X+tH}(H)=t^2 d^2f_X[H,H]+O(t^3).
$$
The error is uniform over orthonormal starting frames, and the graph coordinates have uniformly comparable metric in a fixed small neighborhood by compactness. This proves equivalence with item 5.

## 3. A strongly convex extension

Write $\mathcal C$ for the compact manifold of simple vectors of area one. Let $g_x$ be the simple supporting covector normalized at $x\in\mathcal C$, as in [the general argument](horizontal.md). Assuming item 3 we have
$$
 1-g_x(y)^2\ \ge\ c\ |y-g_x(y)x|^2
 \qquad(x,y\in\mathcal C) \tag{1}
$$
for a uniform $c>0$. Indeed strictness and compactness suffice away from $y=\pm x$. Near $x$ use $Y=X+H$ with $L_XH=0$, $F(X)=1$ and rescale its wedge to unit area. Then $g_x(y)=1/F(X+H)$, giving a uniform positive quadratic term in $1-g_x(y)^2$ by the Hessian assumption. The right side without $c$ is $O(|H|^2)$. Uniformity follows using a compact set of scaled orthonormal frames. Odd symmetry handles $-x$.

Choose $0<\epsilon<c$. For any exterior vector $z$ consider
$$
 Q_x(z)=g_x(z)^2+\epsilon |z-g_x(z)x|^2,\qquad
 B(z)=\max_{x\in\mathcal C} Q_x(z).
$$
Each quadratic form is positive definite, uniformly by compactness. Their maximum is even, two-homogeneous and strongly convex in the sense that $B-\eta|\cdot|^2$ is convex for some $\eta>0$. At $y\in\mathcal C$ equality $B(y)=1$ holds with unique maximizing pair $\pm y$, by (1).

In fact $B$ is smooth on an open conic neighborhood of all nonzero simple vectors. For fixed $y$ with $B(y)=1$ on $\mathcal C$, (1) gives
$$
 1-Q_x(y)\ge(c-\epsilon)|y-g_x(y)x|^2 .
$$
At $x=y$ the differential of $x\mapsto y-g_x(y)x$ on the tangent space of $\mathcal C$ is injective. Indeed it is minus the tangent vector plus a multiple of $y$, and a radial vector is never a nonzero tangent to $\mathcal C$. Thus the maximizing point is nondegenerate. In local coordinates the implicit function theorem and compactness give a unique smooth maximizing branch near $y$, up to sign, as the argument varies. The derivative of $B$ at $y$ is $2g_y$ by differentiating $Q_y$ in the second variable.

To smooth elsewhere, average $B$ over rotations of the exterior Euclidean space against smooth nonnegative approximate identities at the identity of the rotation group. This gives smooth even two-homogeneous functions $B_j$ off zero with the same uniform strong convexity. On compact subsets of the smooth region they converge in $C^2$ by differentiating the average there. Choose a smooth even degree-zero cutoff $\chi$ equal to one around the simple rays and supported inside the smooth region on the sphere. Then
$$
 \widetilde B=\chi B+(1-\chi)B_j
$$
has positive definite Hessian everywhere off zero for large $j$. Outside the cutoff support it is $B_j$, and on that compact spherical support the $C^2$ error from $B$ tends to zero. Convexity holds on lines through zero by even two-homogeneity. Its square root is a norm by the convexity of the unit ball, and it has the required smoothness and gradients.

## 4. Necessity

Suppose item 4 holds. At a frame $X$ of unit area the supporting covector of the norm is simple, so is precisely $g_x$ by the first variation. For nonzero horizontal $H$ the wedge $w(t)$ of $X+tH$ satisfies $g_x(w(t))=1$ identically and $w'(0)\ne0$ by the independent linear graph components. When differentiating the square of the norm along this path at zero, the term $2g_x(w''(0))$ vanishes. The other term is strictly positive by the ambient Hessian assumption. This is twice $d^2 f_X[H,H]$ since the first derivative vanishes and the area is one. This proves item 3.

These are hand proofs pending verification. The duality between smooth strongly convex norms is classical. The additional content proposed here is a differential criterion on the simple cone for existence of **some** such extension with simple gradients. [The prescribed norm problem](https://arxiv.org/pdf/2607.22782v1#page=34) is different, and no assertion of historical priority is made.

[Horizontal.lean](Horizontal.lean) checks the row-space matrix implication, the reduction from horizontal tests to arbitrary matrix pairings, and the strict scalar inequality for the maximizing branch. The global extension and differentiability assertions are hand proofs.

**Prior work on extending the unit surface.** Once the normalized simple vectors have the nonsingular supporting planes in (1), the abstract existence of a smooth positively curved hypersurface with those tangent planes follows from [Ghomi, *Strictly convex submanifolds and hypersurfaces of positive curvature*, Theorem 1.1.1(2)](https://ghomi.math.gatech.edu/Papers/StConvexSubmanifolds.pdf). The ovaloid contains the convex hull of $\mathcal C$ and therefore has zero inside. Averaging the squared gauges at $z$ and $-z$ preserves the prescribed unit values and derivatives by symmetry of the data and yields a symmetric strongly convex squared gauge. Thus existence after the support estimate is also a consequence of that theorem. Section 3 gives a direct construction for these data. The question of priority concerns the reduction from the differential of the kernel map to nonsingular global support.
