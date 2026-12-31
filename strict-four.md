# Four planes defeat the atomic condition even for a smooth strongly convex totally convex norm

**Proposed negative answer to [Jakimiuk, Kolasiński and Leśniak, Question 11.4](https://arxiv.org/pdf/2607.22782v1#page=46), with strict curvature.** There is a norm on $\Lambda^2\mathbb R^4$, smooth off zero, with positive definite Hessian of its square, whose gradient at each nonzero simple bivector is simple. Nevertheless the induced integrand fails the atomic condition AC and hence the exposed condition EC. Its normalized first-variation matrices at **four distinct planes** average to the one at a fifth plane.

In elementary terms, each plane has a projection that strictly shrinks the area of every other plane. The four planes can still mimic a single plane in *every first variation* after normalization. The obstruction uses no flat faces and no repeated projection kernel. The matrix average has rank exactly two. This example violates part (b) of AC, and does not by itself violate the lower rank bound in part (a).

This is a hand proof, subject to independent review. The [flat example](atomic-total.md) already addressed the literal question. The point here is that neither strict convexity, smoothness, positive curvature, nor imposing all three repairs the implication.

## 1. Coordinates and the local test

Write a graph in $\mathbb R^2\oplus\mathbb R^2$ by its frame $\binom I X$, with
$$
 X=\begin{pmatrix}t+u&c+d\\c-d&t-u\end{pmatrix},
 \qquad y=(c,d),\qquad |X|^2=t^2+u^2+|y|^2 .
$$
Here $|X|$ is the Euclidean coordinate norm, thus the Frobenius norm divided by $\sqrt2$. Write $g(X)>0$ for area on this frame. Define $B$ by $\operatorname{tr}(BH)=dg_X(H)/g(X)$. The canonical projection is
$$
 P_X=\binom I X [\,I-BX\quad B\,].
$$
Indeed the row matrix is a left inverse and gives the logarithmic derivative on graph variations as well as on changes of frame. Its determinant on another graph frame at $X+H$ gives the canonical simple support, with value
$$
 g(X)\det(I+BH)=g(X)+dg_X(H)+\tfrac12 D(g)\det H,
 \qquad D(g)=\frac{g_t^2-g_u^2-g_c^2+g_d^2}{2g}.
$$
For example $B_{11},B_{22}=(g_t\pm g_u)/(2g)$ and $B_{21},B_{12}=(g_c\pm g_d)/(2g)$.

We require everywhere on this chart, for nonzero $H$,
$$
 Q_g(H):=d^2g_X[H,H]-D(g)\det H>0. \tag{1}
$$
This is exactly positive definiteness of the horizontal log-area Hessian in the [smooth extension theorem](horizontal-smooth.md). To see the identification, subtract the log of the positive support from the log area near $X$. The difference has zero first derivative and Hessian $Q_g/g$. It is independent of basis changes on frames. In coordinates using the projection kernel as vertical space the support is constant, giving the horizontal log Hessian, in an invertible change of tangent coordinates. Thus a global smooth area passing (1) admits the desired strongly convex smooth norm extension with simple gradients. The proof in the linked note includes a direct construction and a comparison with [Ghomi's extension theorem](https://ghomi.math.gatech.edu/Papers/StConvexSubmanifolds.pdf). Total convexity for the full norm follows by the simple supporting covectors, or [JKL 8.24–25](https://arxiv.org/pdf/2607.22782v1#page=34).

## 2. A smooth local area

Let $r=10^{-6}$ and work on $|X|\le r$. Take $0<a,\delta\le10^{-2}$. Solve uniquely for the real $v$ given by
$$
 u=(a+t^4)v+v^3 .
$$
This depends smoothly on $t,u$ since $a>0$. Put
$$
 g=1+\delta t^2+(\tfrac12+t^2)|y|^2+
 uv-\tfrac12(a+t^4)v^2-\tfrac14 v^4. \tag{2}
$$
The last three terms together are a maximum in $v$, nonnegative and at most $|uv|$. In particular $|v|\le |u|^{1/3}\le1/100$ and $1\le g\le1+r/16$. The derivatives are
$$
 g_t=2t(\delta+|y|^2-t^2 v^2),\qquad g_u=v,\qquad g_y=(1+2t^2)y ,
$$
so $|\nabla g|\le1/20$. With $H=(s,h,w)$ in these coordinates,
$$
 d^2g[H,H]=(2\delta+2|y|^2-6t^2v^2)s^2+
 8ts\,y\cdot w+(1+2t^2)|w|^2+
 \frac{(h-4t^3vs)^2}{a+t^4+3v^2}. \tag{3}
$$

Here is a lower bound with slack. Set $Y=|y|^2$ and $V=v^2$. Then
$$
 |D(g)|\le 1/100,\qquad
 D(g)\le \delta/4+3Y/4-V/4 .
$$
Indeed $g_t^2\le12r^2(\delta+Y+V)$ by squaring, $(1+2t^2)^2\le 11/10$, and $1\le g\le 3/2$. In (3) the denominator is less than one. Bound the square from below by $h^2/2-16t^6Vs^2$ and the mixed term by $-Ys^2/2-32t^2|w|^2$. Since $\det H=s^2-h^2-w_1^2+w_2^2$, these estimates give
$$
 Q_g(H)\ \ge\ (\delta+Y/2+V/8)s^2+h^2/4+|w|^2/2 . \tag{4}
$$
In particular (1) holds even as $a$ and $\delta$ become very small. The crucial term is the negative contribution of $g_u^2$ to $D(g)$. It lets the ordinary second derivative in the $t$ direction be negative while the area still passes (1).

## 3. Extending to every plane

Use the area $e$ induced by multiplying the second $\mathbb R^2$ by $1/\sqrt r$ and then taking Euclidean area times $1-r/2$. It is globally defined, and on the chart
$$
 e=(1-r/2)\sqrt{1+2|X|^2/r+(\det X)^2/r^2}.
$$
It passes (1) everywhere, since it is an invertible linear change of Euclidean area. At zero $e-g=-r/2$. On $|X|=r$, $e-g>r/4$, using $\sqrt{1+2r}\ge1+r-r^2$. For the patch use a smooth convex function $\phi$ equal to zero on $(-\infty,-r/8]$ and to the identity on $[r/8,\infty)$, with derivative in $[0,1]$. Convolution of the positive part with an even smooth probability density supported in $[-r/8,r/8]$ suffices. Set
$$
 f=g+\phi(e-g)
$$
inside the ball and use $e$ everywhere else. This defines a smooth area by the determinant change of basis on frames. It equals $g$ on $|X|\le r/10$, since there $e\le (1-r/2)(1+r/100)$ and $g\ge1$.

We verify that smoothing has not lost (1). Throughout the ball, $|\nabla e|\le 4$ and $d^2 e[H,H]\ge |H|^2/r$. In fact the radicand $A$ lies in $[1,(1+r)^2]$, $|\nabla A|\le 4+4r$, and $d^2 A\ge(4/r-4)I$ since $|\det X|\le r^2$ and $d^2\det$ has norm two. Differentiating the square root gives the estimates.

Write $\lambda=\phi'(e-g)$. Then $\nabla f=(1-\lambda)\nabla g+\lambda\nabla e$, $d^2 f\ge(1-\lambda)d^2g+\lambda d^2 e$, and $0\le f-g\le 2\lambda$. For the last bound integrate the nondecreasing derivative from $-r/8$ when $e-g$ is above that point, using $e\le2$. Thus
$$
 |D(f)-(1-\lambda)D(g)|\le 32\lambda .
$$
Indeed the signed quadratic numerator changes by at most $(4+1/20)(4+1/20)\lambda$ by polarization, both denominators are at least two, and changing the reciprocal and the factor $1-\lambda$ costs at most $3\lambda|\nabla g|^2/2$. Using $|\det H|\le |H|^2$ gives
$$
 Q_f(H)\ge (1-\lambda)Q_g(H)+\lambda(1/r-32)|H|^2 .
$$
This proves strict positivity and completes the global extension step.

## 4. Four planes with one average

Fix $t=\tau=10^{-8}$ and take $a=\tau^6$, $\delta=\tau^{10}$. Set $y=0$. All points below are within $r/10$. The radial derivative on a graph is
$$
 R=t g_t+u g_u
   =2\delta t^2+(a-t^4)v^2+v^4.
$$
It is positive at $v=0$ and at $v=\tau^3$ it is $4\tau^{12}-\tau^{10}<0$. Hence some $0<v<\tau^3$ has $R=0$, with $u=(a+t^4)v+v^3>0$. This is an exact existence argument. No rounded root or tolerance is used.

Take the four graphs with independent sign choices $(\pm t,\pm u,0)$. Their matrices $X$ are diagonal, and $B$ is diagonal by the gradient formula. They are distinct. Simultaneous sign reversal sends $(X,B)$ to $(-X,-B)$, cancelling the two off-diagonal blocks of the projection. Flipping $u$ interchanges the diagonal entries of $X$ and of $B$. Therefore $XB=BX$ averages to $(\operatorname{tr}(XB)/2)I=0$, since $\operatorname{tr}(XB)=R/g=0$. It follows that
$$
 \frac14\sum_{\pm,\pm}P_{X(\pm t,\pm u,0)}
   =\begin{pmatrix}I&0\\0&0\end{pmatrix}=P_0 . \tag{5}
$$
The JKL normalized first-variation matrices are the transposes in the trace convention, which preserves this equality and the rank. For an unnormalized convention reweight the probabilities by the reciprocals of the positive area densities and renormalize. The average still has rank two. This proves failure of AC with nonpoint support. It also shows directly that the normalized matrix at the central plane is not an extreme point.

## 5. What failed

Distinct kernels suffice for all the strict projection tests. They do not prevent four first variations cancelling. Even a uniformly positive quadratic scalar bound on all sufficiently close pairs, which follows here by [the smooth criterion](horizontal-smooth.md), cannot force AC for arbitrary measures. The neighborhood depends on the area. Section 4 fixes the area using the small scale $\tau$ before exhibiting four planes. A separate [lower regularity construction](strict-cusp.md) puts increasingly small four-plane obstructions in a single area.

This settles neither equality of EC and AC nor a classification of all norms satisfying EC. The example fails both. Priority for this construction is unverified.

## 6. Sharp witness size and checks

[Three planes](strict-three.md) already give a rank-two average. That failure persists under small perturbations, and a related construction works in every intermediate dimension. Two planes can never suffice under strict projection decrease.

[FourPlanes.lean](FourPlanes.lean) checks the determinant formula, the radial identity, the existence of the four-plane root, the exact average on arbitrary input vectors, two Hessian estimates, the scalar patch implication and several steps for three planes. Run **python3 -W error -B strict_check.py** with SymPy 1.14.0. The [script](strict_check.py) differentiates the defining equations, checks the Schur derivative independently and evaluates the actual projection matrices at both bracketing points with rational arithmetic. The chart construction, full estimates, extension of the area, geometric interpretation and perturbation argument are hand proofs.
