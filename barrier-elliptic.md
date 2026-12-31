# Nearly Euclidean, uniformly elliptic examples defeating all projected barriers

A smooth area can pass the uniform scalar atomic condition, admit strict area-decreasing projections and be nearly Euclidean even on the **whole exterior space**, yet defeat every sum of projected concave barriers. This is a proposed separation of proof methods. It concerns a family of dimensions tending to infinity.

**Why the construction is delicate.** Testing a single projection allows one to average over all rotations. A genuine area assigns only one first variation to each plane. Nearby planes must have nearby first variations if curvature is controlled. We first find a finite list with the same obstruction for every input frame, keeping the image planes well separated. Then we assign a smooth perturbation at each of those planes. The obstruction uses the small angle a random plane can make with a fixed complementary plane in at least one direction.

## 1. Statement

Use $k$-planes in $\mathbb R^{2k}$. Write $Q_T$ for perpendicular projection onto $T$, $P_T$ for its [normalized first variation with image $T$](horizontal.md), and $\Psi(T)$ for the value of the area on an orthonormal frame. Let
$$
 M=\int_0^\infty \exp(-v/2-\sqrt v)\,dv .
$$
**Proposed theorem.** For every fixed $a>2\sqrt M$ and all sufficiently large $k$, there is an unoriented area with all the following properties.

* It is induced by a norm $N$ on $\Lambda^k\mathbb R^{2k}$, smooth away from zero, with $\|\nabla^2(N^2/2)-I\|_{\rm op}=o(1)$ uniformly there. Its gradients on nonzero simple inputs are simple. In particular $\Lambda^k P_T$ contracts the whole norm, with strict decrease off its range.
* We have $\sup_T\|P_T-Q_T\|_{\rm op}\le (a+o(1))/k$. For all $S,T$,
$$
 \operatorname{tr}(P_S(I-P_T))\ge (1/2-o(1))\|Q_S-Q_T\|_F^2 .
$$
Thus the uniform scalar atomic condition holds. The subscript $F$ denotes the Frobenius norm.
* There is no [projected barrier certificate](barrier-threshold.md) even on a certain finite set of planes. This rules out any finite positive sum of concave positively homogeneous barriers on the square compressions or rectangular restrictions of the stresses, allowing different frames and different barriers. Each barrier is required to be nonpositive on matrices of rank below $k$. Either convention $\Psi P$ or $\Psi P^\top$ works.

Together with the [lower bound](barrier-threshold.md) this gives the **exact limiting operator-norm constant** $2\sqrt M$ for the infimum of $k$ times worst tilt allowing such failure, including within this regular class. There is also a second construction with $\sup_T\|P_T-Q_T\|_1=O(k^{-1/2})$, where the subscript 1 denotes the nuclear norm. This realizes the sharp orders across the full Schatten scale. The two tilt bounds refer to separate examples.

The projected barriers are those of [Firester and Tsiamis, Remark 1(ii)–(iii)](https://arxiv.org/pdf/2608.31164#page=14). Their small-neighborhood result is dimension dependent. The ambient inequality holds here under the hypotheses of [De Philippis, Gennaioli, Pigati and Rindler, Theorem 1.6](https://arxiv.org/pdf/2609.34573#page=4), since the uniform scalar condition implies the atomic condition. See [Jakimiuk, Kolasiński and Leśniak, sections 4 and 8](https://arxiv.org/abs/2607.22782) for these implications and the total convexity terminology. No failure of the inequality is claimed.

## 2. A continuous splitting with room to perturb

Start from $P=O P_0 O^\top$ with $O$ Haar orthogonal and
$$
 P_0=\begin{pmatrix}I_k&B\\0&0\end{pmatrix}.
$$
Use either $B=(a/k) I_k$ or $B=\operatorname{diag}(5/\sqrt k,0,\ldots,0)$. Write $Q$ for orthogonal projection onto the image of $P$. The companion [orbit calculation](barrier-threshold.md) gives, with fixed $c>0$ for large $k$,
$$
 \mathbb E \lambda_{\min}(E^\top\operatorname{sym}P E)\le -c/k^2
$$
for every $2k$ by $k$ orthonormal frame $E$. We also have $\|P-Q\|_F=O(k^{-1/2})$ and $\|P\|_{\rm op}\le2$. All constants below may depend on $a$ or $c$, independently of dimension.

For a unit vector $u\in\mathbb R^k$ put $x=Eu$ and $q(P,E,u)=x^\top P x$. Use normalized spherical measure $du$. Let $\lambda(P,E)$ be the minimum over $u$. Put $h=c/(2k^2)$ and define the probability density
$$
 p(P,E,u)=\frac{[1-(q(P,E,u)-\lambda(P,E))/h]_+}
 {\int [1-(q(P,E,v)-\lambda(P,E))/h]_+\,dv}.
$$
The denominator is at least $\exp(-C k\log k)$. Indeed $q$ is 4-Lipschitz in $u$ and the integrand is at least half in a cap of chord radius $h/8$ around a minimizer. The cap has probability at least $(h/32)^k$, by covering the sphere with at most $(1+16/h)^k$ such caps using a maximal separated set and Euclidean ball volumes. Both $q$ and its minimum are uniformly Lipschitz in the frame with its Frobenius metric. Consequently the supremum and Lipschitz constant of $p$ in $(E,u)$ are at most $\exp(C' k\log k)$ for a fixed $C'$.

Let $\beta=\mathbb E\int p q\,du$. This is independent of $E$ by invariance and is at most $-c/(2k^2)$. The same average with unit density is $1/2$. Choose
$$
 w=(1-r)p+r,\qquad r=-\beta/(1/2-\beta)\ge c'/k^2>0.
$$
This has unit integral for each $P,E$. For each $E,u$,
$$
 \mathbb E[w(P,E,u)P x]=0 .
 \tag{1}
$$
In fact invariance under the stabilizer of the frame image and $x$ makes the expectation parallel to $x$. Its component along $x$ is constant over the unit sphere of the image and integrates to zero by the choice of $r$. The same holds for $P^\top$ with the identical weights.

## 3. Sampling many well-separated planes

Take $N=\lceil \exp(A k\log k)\rceil$ independent samples $P_i$, with perpendicular projections $Q_i$. The constant $A$ is chosen sufficiently large below. With probability tending to one the following hold simultaneously.

1. $\|Q_i-Q_j\|_F>\sqrt{k/8}$ for $i\ne j$.
2. The residual $b(E,u)=N^{-1}\sum_i w(P_i,E,u)P_i Eu$ has norm at most $k^{-12}$ uniformly, also replacing the output matrices by their transposes.
3. For every real $2k$ by $2k$ matrix $X$,
$$
 \frac1N\sum_i \langle X,P_i\rangle_F^2\ge c_0 k^{-3}\|X\|_F^2
 \tag{2}
$$
with fixed $c_0>0$.

**Separation.** Fix the first plane and generate a random orthonormal basis of the other sequentially. If the squared distance is at most $k/8$, the sum of squared lengths perpendicular to the first plane over the whole basis is at most $k/16$. At least $\lfloor k/4\rfloor$ of the first $\lfloor k/2\rfloor$ lengths squared must be at most $1/4$. Given any past, a new unit vector is uniform in a remaining space of dimension $2k-j$ after $j$ preceding vectors. This space intersects the fixed perpendicular plane in dimension at least $k-j$. The proportion $(k-j)/(2k-j)$ is at least $1/3$ for the indicated steps. The probability of squared projection at most $1/4$ is at most $\exp(-c_1 k)$, by the Gaussian representation of a sphere point. For instance compare the first $k-j$ Gaussian squares to $9/10$ of their expectation and the total to $11/10$ of its expectation. Outside those two exponential tails the ratio exceeds $1/4$. The tails follow by exponential Markov with $\mathbb E e^{tZ^2}=(1-2t)^{-1/2}$. Multiplying the conditional bounds on prescribed steps and taking a union over subsets gives $\exp(-c_2 k^2)$ for large $k$. This beats the $N^2$ pairs for every fixed $A$.

**Uniform residual.** The coordinate functions in (1) are bounded and Lipschitz by $L=\exp(C_3 k\log k)$. A net of mesh $k^{-15}/L$ on the frames and sphere has logarithmic size $O(k^3\log k)$ by the same volume argument in the ambient coordinates. At each net point the probability of a coordinate error above $k^{-14}$ is at most $2\exp(-N k^{-28}/(2L^2))$ by the bounded-variable Hoeffding estimate. Take $A>2C_3+1$. Union over the net, both conventions and all coordinates, then extend by Lipschitz control. The resulting Euclidean vector bound is at most $k^{-12}$ for large $k$.

**Covariance.** The population version of (2) follows by inserting an independent uniform signed permutation on the right of $O$. Holding $O$ fixed, put $Y=O^\top X O$ and $d_i=Y_{ii}$. The diagonal contribution is the sum of $k$ entries sampled uniformly without replacement. Its expected square is
$$
 \frac{k}{2(2k-1)}\sum_i d_i^2 + \frac{k-1}{2(2k-1)}\Big(\sum_i d_i\Big)^2 .
$$
The off-diagonal entries of the permuted $P_0$ occupy disjoint ordered pairs. Sign averaging removes cross products with each other and the diagonal. Their contribution is
$$
 \frac{\|B\|_F^2}{2k(2k-1)}\sum_{i\ne j}Y_{ij}^2 .
$$
This proves the population lower bound in both cases. Apply the same bounded-variable estimate to the $O(k^4)$ entries of the second moment matrix with tolerance $k^{-7}$. The resulting operator error is $O(k^{-5})$ by the maximum row sum. This proves (2), and transposing is an isometry.

## 4. Correcting all the weights exactly

Fix any frame $E$. Use either output convention, denoting the resulting finite matrices by $A_i$. Set $x=Eu$ and $b(u)=N^{-1}\sum_i w_i(u)A_i x$, with $w_i(u)=w(P_i,E,u)$. We require positive densities of integral one for each $i$, and zero weighted average applied to $x$ for every $u$.

First find a matrix-valued function $H$ with zero integral and $H(u)x=-b(u)$. Let
$$
 H_0(u)=-b(u)x^\top,\qquad G=\int H_0(u)\,du,\qquad
 H(u)=H_0(u)-\frac{k}{k-1}G(I-xx^\top) .
$$
Indeed $GEE^\top=G$ and $\int xx^\top du=EE^\top/k$. Also $\|H(u)\|_F\le3k^{-12}$.

Define $\mathcal C(X)=N^{-1}\sum_i\langle X,A_i\rangle_F A_i$. By (2) its inverse has norm at most $k^3/c_0$. Replace the weights by
$$
 \widetilde w_i(u)=w_i(u)+\langle \mathcal C^{-1}H(u),A_i\rangle_F .
$$
Their integrals are unchanged. The correction is $O(k^{-17/2})$ since $\|A_i\|_F=O(\sqrt k)$. It is smaller than the positive floor in section 2. The new average is the old matrix average plus $H(u)$, so kills $x$ exactly.

Consequently any concave homogeneous barrier on the restriction to $E$ has nonpositive average over the samples. Indeed use its superadditivity to bound the weighted average of its values by its value on the weighted mean, which is singular after restriction. Integrate in $u$ to recover the equal-weight average. The same works for square compressions. Every barrier can use its own weights in this argument. The final equal-weight average is common to all. Thus no certificate exists on this list.

## 5. Smooth interpolation while controlling every tilt

Use the ambient Euclidean space of symmetric matrices with Frobenius metric. Put $D_i=P_i-Q_i$, $C_i=(D_i+D_i^\top)/2$ and $\ell_i(X)=\langle C_i,X-Q_i\rangle_F$. Fix a smooth cutoff $\chi$ taking values in $[0,1]$, equal to one near zero and vanishing for arguments at least $1/100$. Set
$$
 \tau=\frac1{\sqrt k\log k},\qquad
 f(X)=\tau\sum_i \chi\left(\frac{\|X-Q_i\|_F^2}{k}\right)
                 \sin(\ell_i(X)/\tau).
$$
The supports are disjoint by section 3. Let $\Psi(T)=\exp f(Q_T)$. With $C(X)=\nabla f(X)$ the normalized projection is
$$
 P_T=Q_T+K(Q_T),\qquad K(Q)=2Q C(Q)(I-Q).
 \tag{3}
$$
This follows by differentiating $Q_T$ under an ambient map $I+tH$. Its velocity is $(I-Q_T)H Q_T$ plus the transpose, and the log Euclidean volume derivative is $\operatorname{tr}(Q_T H)$. Since $Q_iD_i(I-Q_i)=D_i$, at each prescribed plane we have $P_T=P_i$ and $\Psi(T)=1$.

At any point the gradient is a multiple of one $C_i$ with coefficient of absolute value at most one, plus a matrix of Frobenius norm $O(\tau/\sqrt k)$. In the equal-tilt case $\|2 C_i\|_{\rm op}=a/k$. Thus (3) gives the promised operator bound. In the one-tilt case $\|2 C_i\|_1=10/\sqrt k$. The cutoff error has nuclear norm at most $\sqrt{2k}$ times its Frobenius norm. This proves the claimed nuclear estimate as well.

For every fixed order $j\ge1$ the ambient derivatives satisfy
$$
 \sup_X\|D^j f(X)\|_{\rm op}\le C_j k^{-1/2}(\log k)^{j-1}.
 \tag{4}
$$
These are multilinear norms on unit Frobenius directions. Indeed derivatives of order $r$ of the cutoff are bounded by $C_r k^{-r/2}$ by scaling, and each differentiation of the sine introduces at most $\|C_i\|_F/\tau=O(\log k)$. No factor counting centers occurs.

On segments between perpendicular projections the operator norm of $X$ and of $I-X$ is at most one. Differentiate $2XC(X)(I-X)$ along such segments. By (4), $K$ has Frobenius Lipschitz constant $o(1)$ there. Therefore
$$
 2\operatorname{tr}(P_S(I-P_T))
  =\operatorname{tr}((P_S-P_T)^2)
  \ge(1-o(1))\|Q_S-Q_T\|_F^2 ,
$$
where the trace is applied to the matrix square. Expand the square and use $|\operatorname{tr}(AB)|\le\|A\|_F\|B\|_F$. Multiplication by $\Psi(S)\Psi(T)=1+o(1)$ preserves the uniform positive lower bound in the unnormalized convention. This proves the scalar condition directly.

## 6. Uniformly small perturbation on the whole exterior space

The [smooth extension result](horizontal-smooth.md) already gives a smooth strongly convex extension with simple gradients. Here we give a separate quantitative construction so even the full exterior Hessian tends uniformly to the Euclidean one. Norms on exterior vectors are Euclidean until we define the new norm.

Let $\mathcal M$ denote the unit simple vectors in $\Lambda^k\mathbb R^{2k}$. We first give the uniform bounds needed for a normal extension.

**Uniform graph charts.** At any oriented orthonormal frame $X_0$ complete to an orthogonal matrix $[X_0,Y_0]$. For small $k$ by $k$ matrices $V$ put
$$
 W(V)=\bigwedge (X_0+Y_0 V),\qquad
 x(V)=W(V)/\|W(V)\| ,
$$
where the wedge takes all columns. On any fixed small Frobenius ball all derivatives through order three of $x(V)$ are bounded by absolute constants, as are the positive inverse normalization factors. Indeed the polynomial $W$ extends to complex matrices and there $\|W(V)\|^2=\det(I+V^*V)\le e^{\|V\|_F^2}$. The one-variable Cauchy bound on complex lines and polarization for each fixed order give dimension-independent derivative bounds. On real inputs $\|W\|\ge1$. Also $Dx(0)$ is isometric since the single-column replacements form orthonormal exterior coordinates. These facts apply in any choice of center.

There is an absolute tube radius $\rho>0$ in which the nearest point map $z\mapsto x(z)\in\mathcal M$ is smooth with bounded first two derivatives independently of $k$. Here is a justification. The graph expression gives a chart on a full fixed neighborhood of each center $x_0$. For any simple unit $x$ close to $x_0$, the coefficient $\langle x,x_0\rangle$ is positive, so projection onto the base plane is invertible. In its graph coordinates the mixed coordinates with one replaced column are the entries of $V$ up to signs times that coefficient. Thus $\|V\|_F\le\|x-x_0\|/\langle x,x_0\rangle$. On a small fixed graph ball the Hessian in $V$ of $\frac12\|x(V)-z\|^2$ is bounded below by $I/2$ whenever $z$ is close enough to $x_0$, by the uniform bounds and the isometry at zero. Choose any closest point as center. All other candidates at the same or smaller distance are within $2\rho$ of the center and hence inside that ball for sufficiently small absolute $\rho$. Strict convexity gives uniqueness. The stationarity equation and inverse function theorem give smooth dependence, and differentiating twice gives uniform first and second derivative bounds using the inverse Hessian bound and the chart bounds through order three. Continuity of the unique closest point also follows from compactness for each $k$.

**The prescribed gradient.** For $x=\bigwedge X$ with $X$ oriented orthonormal, write $Q=XX^\top$. Put
$$
 y(x)=\bigwedge ((I+K(Q)^\top) X),\qquad
 d(x)=\tfrac12(e^{2f(Q)}-1),\qquad
 g(x)=e^{2f(Q)} y(x)-x .
$$
These are well defined independently of the oriented basis. We have $\langle x,y(x)\rangle=1$ because $X^\top K(Q)X=0$. The pair $(d,g)$ is consistent first-order data for the perturbation of a two-homogeneous function. Indeed $\langle g(x),x\rangle=2d(x)$. On any tangent velocity induced by an ambient map $H$, pairing the wedge velocity with $y(x)$ gives $\operatorname{tr}(P_T H)$ by differentiating the determinant of $X^\top(I+K(Q))(I+tH)X$. For a unit-simple curve the Euclidean radial derivative is zero. Equation (3) therefore gives $Dd(x)[v]=\langle g(x),v\rangle$ for all tangent $v$.

We claim that $d,g$ have $C^2$ norms $o(1)$ uniformly in the above charts. The orthogonal projection $Q(V)$ has uniformly bounded first two Frobenius derivatives there by the formula
$$
 Q(V)=(X_0+Y_0 V)(I+V^\top V)^{-1}(X_0+Y_0 V)^\top .
$$
In each differentiated product use one Frobenius norm and operator norms for other bounded factors. Thus $f(Q(V))$ and $K(Q(V))$ are $o(1)$ in $C^2$ by (4), with matrix outputs measured in Frobenius norm. The remaining issue is the large number of wedge factors. Put
$$
 K(Q(V))^\top (X_0+Y_0 V)=Y_0 H-X_0 V^\top H .
$$
This follows from orthogonality to the graph plane, with $H$ its bottom block. We have $\|H\|_{C^2}=o(1)$ in Frobenius norm. With $A=I-V^\top H$,
$$
 y(x(V))=\frac{\det A}{\|W(V)\|}\,W\big((V+H)A^{-1}\big).
$$
Here $A-I$ and its first two derivatives have nuclear norm $o(1)$ by the product bound for two Frobenius factors. Thus $\det A=1+o(1)$ in $C^2$, by expanding $\log\det A$ at the identity or differentiating the trace logarithm. Inversion is uniformly bounded in this neighborhood. The argument of $W$ differs from $V$ by $o(1)$ in $C^2$, so the three derivative bounds for $W$ give $y-x=o(1)$ in $C^2$. This proves the claim without any dimension factor in the determinant.

**Extension.** On the unit sphere in the tube set
$$
 b(z)=\zeta(\|z-x(z)\|^2)
      \big[d(x(z))+\langle g(x(z)),z-x(z)\rangle\big]
$$
with a fixed smooth cutoff equal to one near zero and vanishing for squared distances at least $\rho^2/2$. Extend by zero elsewhere. The estimates give $\|b\|_{C^2}=o(1)$. The function is even by symmetry of the closest point map and oddness of $g$. For $Z\ne0$ define
$$
 \tfrac12 N(Z)^2=\|Z\|^2\big(\tfrac12+b(Z/\|Z\|)\big) .
$$
At each simple unit vector $x$, the terms involving the derivative of the closest point cancel by the compatibility identity. The radial derivative is correct by homogeneity. Thus $\nabla(N^2/2)(x)=e^{2f(Q)}y(x)$ and the value of the norm there is $\Psi(T)$. Direct differentiation of the radial extension gives the asserted Hessian estimate uniformly on the sphere and hence everywhere off zero. For large $k$ this yields a positive, even, strictly convex squared gauge, hence a norm. Convexity on lines through zero follows from even homogeneity. The norming gradient at $x$ is $\Psi(T)y(x)$, which is simple, and
$$
 \Lambda^k P_T Z=x\langle y(x),Z\rangle .
$$
Duality gives $N(\Lambda^k P_T Z)\le N(Z)$ on **all** exterior inputs. Equality off the range is excluded by strict convexity. This completes the construction.

## 7. What this leaves open

The proof uses a large finite sample selected by a probabilistic argument. It does not identify a smallest dimension, a practical minimal list of planes, or the largest barrier neighborhood at fixed dimension for genuine smooth areas. The arbitrary-orbit formula alone would not have established the geometric claim. The weight correction, separation and smooth realization are essential here. This is a hand proof pending independent review. Historical priority remains unresolved.

The [companion numerical script](barrier_threshold.py) tests the matrix correction in section 4 on artificially small residuals at $k=2,3,4,5$, using a union of four orthonormal bases for spherical second moments. It also checks the exterior chart formulas by directly taking every minor and compares the first variation against finite differences. These tests do not exhibit the large sample in the proof. Run **python3 -W error -B barrier_threshold.py** with NumPy 2.2.5.

[EllipticBarrier.lean](EllipticBarrier.lean) checks seventeen selected statements across the three notes including the [limiting constants](barrier-spike.md). These include the matrix correction killing a marked projection, zero mean for a finite tight frame, preservation of mass and balance under a linear right inverse, the exact trace identity and scalar threshold implications. The geometric, probabilistic and analytic steps are outside Lean.
