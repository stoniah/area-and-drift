# Two-plane area projections in any ambient dimension

> **Later result.** The [Gram matrix proof](gram-power.md) establishes the stronger trace inequality for two-planes throughout $2\le p\le4$. The distinction below concerns the reach of the mixed-area proof alone.


A two-plane in a large space has many coordinate shadows. If area is the $p$-norm of all those signed shadows, can one project onto a specified plane without increasing any parallelogram's area? The answer can depend on how many ambient coordinates are available.

* **Yes in every dimension for $2\le p\le4$.** The projection strictly decreases the area of every other plane, with a quantitative estimate. Every $p>4$ already fails in [dimension four](power-window.md), so four is the exact upper endpoint for this question.
* **No in sufficiently high dimension for each $1<p\le1.241195$.** In fact two different planes can have the same kernel for the first variation. This violates the atomic condition AC. Compare the [four-dimensional classification](power-signs.md), where both properties hold down to about $1.16728$. For instance $p=6/5$ separates the two situations.

The positive proof fits in sections 1–2. The negative proof uses a family of polygons approaching a circle with a slightly nonuniform mass distribution. The circle is useful for finding the obstruction but turns out to give a strictly weaker test.

## 1. A mixed area inequality

Represent a plane $T$ by a real $N$ by two matrix $X$ of rank two with rows $x_i$. Write $[x,y]=\det(x,y)$ on row vectors and set
$$
 E(X,Y)=\sum_{i,j}|[x_i,y_j]|^p,\qquad
 F(X)=(E(X,X)/2)^{1/p},\quad
 L_X=(\nabla_X\log F)^\top,\quad P_T=XL_X.
$$
Since $F(XA)=|\det A|F(X)$, differentiation gives $L_X X=I$ and $P_T$ is independent of basis. A projection $Q$ onto $T$ decreasing area must be $P_T$. Indeed, $F$ has a minimum at $X$ under perturbations of either column in the kernel of $Q$. This forces $L_X$ to kill that kernel.

For each plane separately choose a frame in [Lewis position](lewis.md) and rescale to have
$$
 \sum_i |x_i|^{p-2}x_i^\top x_i=\alpha_X I,\qquad E(X,X)=1 .
$$
A zero row contributes zero. Existence follows by maximizing $\log\det R-\sum_i|x_i R|^p/p$ over positive definite symmetric $R$. The objective tends to minus infinity at infinity and at bounded singular limits. Right orthogonal invariance allows differentiation in all matrix directions at the maximum by polar decomposition. The maximizing frame has the indicated identity with scalar one before the final rescaling.

**Mixed inequality.** For two such frames and $2\le p\le4$,
$$
 E(X,Y)\le1. \tag{1}
$$
Attach mass $|x_i|^p$ to the direction $\theta_i$ of each nonzero row modulo $\pi$. The balancing equation kills its Fourier moment of order one, using characters $e^{2ij\theta}$. For the kernel $K(d)=|\sin d|^p$ let
$$
 c_j=\frac{\int_0^\pi K(d)\cos(2jd)\,dd}{\int_0^\pi K(d)\,dd},
 \qquad c_0=1,\qquad (2j+p+2)c_{j+1}=(2j-p)c_j .
$$
Integrate the derivative of $\sin^{p+1}d\cos((2j+1)d)$ to obtain the recurrence. The Fourier series converges absolutely for $p>1$ by two integrations by parts since $K''$ is integrable. The mixed sum is exactly the pairing of the two measures by $K$. The coefficient $c_1$ is negative but both corresponding moments vanish. **Every $c_j$ for $j\ge2$ is nonnegative** for $2\le p\le4$. Subtract twice the mixed energy from the two self energies. Each surviving term is a nonnegative multiple of a squared difference of Fourier moments. This proves (1).

## 2. From mixed areas to a strict projection

Put $D_{ij}=[x_i,x_j]$ and $B_{ij}=[y_i R,x_j]$ for any orthogonal two by two matrix $R$. Since $YR$ is still balanced and normalized, $\|B\|_p\le1$ by (1). Differentiation in the first and second slot gives
$$
 \tfrac12\operatorname{tr}(L_X YR)
 =\sum_{ij}|D_{ij}|^{p-2}D_{ij} B_{ij}=:\tau\le1 .
$$
Here and below use entrywise norms for arrays. Choose $R$ maximizing the trace by the singular value decomposition. Thus $\tau=(s_1+s_2)/2$, with $s_i$ the singular values of $L_X Y$. Equality in Hölder requires $B=D$, forcing $YR=X$ since the $x_j$ span. In particular
$$
 \frac{F(P_T Y)}{F(Y)}=|\det L_X Y|=s_1s_2\le\tau^2<1
$$
on distinct planes.

More precisely, for $\rho(T,S)=\|\Pi_T-\Pi_S\|_F$ using **orthogonal** projections, there is $c(N,p)>0$ with
$$
 1-\frac{F(P_TY)}{F(Y)}\ \ge\ c(N,p)\rho(T,S)^p,\qquad S=\operatorname{im}Y. \tag{2}
$$
Indeed the supporting functional at $D$ gives $\|(D+B)/2\|_p\ge(1+\tau)/2$. The scalar Clarkson inequality summed over entries gives
$$
 \|(D-B)/2\|_p^p\le 1-\|(D+B)/2\|_p^p\le p(1-\tau)/2 .
$$
All balanced normalized frames form a compact set of full-rank matrices. To see boundedness first set the balancing scalar to one. The resulting set is compact by taking traces and closedness, and every member has full rank. The final normalizing factor is continuous and positive. Uniformly on this compact set, $z\mapsto([z,x_j])_j$ has a positive least gain. The frame-to-plane map is Lipschitz there by the orthogonal projection formula. This proves (2). Tilting one axis of a coordinate plane into a new coordinate by $t$ gives ratio $(1+|t|^p)^{-1/p}$, so the order is sharp for $N\ge3$.

The proof applies also after any fixed injective measurement map into the coordinate space, by restriction and pullback. Equal kernels on distinct planes are impossible, since projection from one to the other and back along a common kernel is the identity. This proof controls the nuclear norm of each transition and the determinant. A bound on the nuclear norm by two alone cannot control $\operatorname{tr}((L_XY)(L_YX))$ by two, as two diagonal matrices with entries $1.8,0.1$ illustrate. These matrices illustrate a logical gap only. The intermediate-power SAC and AC questions in arbitrary dimension remain separate.

## 3. A finite-dimensional obstruction from an integral

Let $N$ be divisible by four. Use $\theta_i=i\pi/N$, $0\le i<N$, and write $e(\theta)=(\cos\theta,\sin\theta)$. Choose
$$
 w(\theta)=1+s\cos8\theta,\quad |s|<1,\quad
 x_i=(w(\theta_i)/N)^{1/p}e(\theta_i).
$$
Vary the rows along a straight line $X+tY$ with
$$
 y_i=(w(\theta_i)/N)^{1/p}
  [\alpha(\theta_i)e(\theta_i)+\beta(\theta_i)e'(\theta_i)],\qquad
 \alpha=R\cos4\theta,\quad\beta=B\sin4\theta.
$$
Here $R,B$ are scalars. **Exactly $L_XY=0$.** Shifting the rows by $N/4$ with a sign at wraparound takes $X$ to $XU$ and $Y$ to $-YU$ for rotation $U$ by $\pi/4$. The area is unchanged by that signed permutation. Thus $H=L_XY=-U^{-1}HU$. Conjugation by $U$ fixes scalar and skew parts and rotates the symmetric traceless part by a right angle. None can change sign under this conjugation unless zero.

It suffices that $E(X+tY,X+tY)$ have negative second derivative at zero. Then the canonical projection sends a smaller parallelogram to a larger one. Moreover minimize $F$ on the affine space $L_X Z=I$. This is a graph chart with fixed identity block. The entries of its free block occur among its minors in adapted coordinates, hence the objective is proper by norm equivalence. A minimizing $Z$ gives a different plane and $L_Z$ kills $\ker L_X$ by differentiation, hence the two kernels agree. The two projections have an average of rank two since they kill this kernel and act as the identity on the quotient. A nontrivial probability mixture therefore violates AC. The positive area weights in the unnormalized definition can be absorbed in the probability weights. This leaves intact the [rank lower bound for two-planes](plucker.md). Appending zero rows preserves the example in every larger dimension.

### Computing the limit

Let $\langle\cdot\rangle$ denote normalized integration on $[0,\pi]$, $k=K/\langle K\rangle$, and let $D=k*w$ with normalized convolution. Put $a=p-1$, $u=p w\alpha-(w\beta)'$. The limit of the second derivative divided by $p\langle K\rangle$ is
$$
 2\left\langle w\left(aD\alpha^2+\frac{2a}p D'\alpha\beta
          +(D+D''/p)\beta^2\right)\right\rangle
 +\frac2p\langle u(k*u)\rangle . \tag{3}
$$
For clarity about the limit when $p<2$, let $d=\eta-\theta$. The first determinant coefficient after removing row lengths is
$$
 \sin d(\alpha(\theta)+\alpha(\eta))+
 \cos d(\beta(\eta)-\beta(\theta)).
$$
The second coefficient is the determinant of the two row velocities after removing lengths. Both are $O(|\sin d|)$ at coincidence modulo $\pi$ by smoothness and periodicity up to sign. Thus the second derivative integrand extends continuously by zero there, and the finite sums converge by Riemann integration. The same argument applies uniformly for small $t$ since the angular reparametrization is then a smooth diffeomorphism close to the identity.

To derive (3), the row length factor to power $p$ is
$1+pt\alpha+pt^2(a\alpha^2+\beta^2)/2+O(t^3)$.
The angle increment is $t\beta-t^2\alpha\beta+O(t^3)$. Testing the resulting weighted angular measure against a smooth function $f$ gives first derivative $\langle uf\rangle$ by integration by parts. Its second derivative divided by $p$ is the first average in (3) without the factor two and with $f$ in place of $D$. Differentiate the two slots of the kernel pairing. The pushed densities are smooth in angle and parameter, justifying this calculation even for the nonsmooth kernel.

### The circle and the perturbation

For $s=0$ replace frequency four by $2r$, $r\ge2$ an integer. The matrix of (3) in $R,B$ is
$$
 \begin{pmatrix}a+p c_r & -2r c_r\\-2r c_r &1+4r^2c_r/p\end{pmatrix}.
$$
Its determinant is $a+(p+4r^2a/p)c_r$. When $1<p<2$, all $c_r$ for $r\ge1$ are negative. The strongest of these tests is $r=2$, since $r^2|c_r|$ decreases by the recurrence and $(r+1)^2(2r-p)<r^2(2r+p+2)$. The upper left entry also increases with $r$. At $r=2$ the determinant is
$$
 \frac{2p^3+19p^2-46p+24}{(p+2)(p+4)} .
$$
The numerator has just one root above one, $p_*=1.241190316\ldots$, by shifting $p$ by one and counting sign changes. The upper left entry is positive there, for instance by substituting $p\ge1.24$ in its increasing numerator $2p^3+3p^2+2p-8$. Thus all these uniform tests are nonnegative at $p_*$.

Now take $s=-1/40$ and frequency four. Write $g=(1-64/p)c_4$. Substituting $D=1+s c_4\cos8\theta$ in (3) gives
$$
\begin{aligned}
 A &= a[1+(1+c_4)s/2+c_4s^2/2]+p c_2(1+s/2)^2+p c_6s^2/4,\\
 H &= 1-(1+g)s/2+gs^2/2+(16/p)c_2(1-s/2)^2+(144/p)c_6s^2/4,\\
 C &=-4a c_4s/p-4c_2(1-s^2/4)-12c_6s^2/4 .
\end{aligned}
$$
In fact $u$ has only the cosine modes four and twelve, with coefficients $pR(1+s/2)-4B(1-s/2)$ and $(pR-12B)s/2$. This gives the last two terms of each entry.

For $R=1,B=-17/22$ the value $A R^2+2C RB+H B^2$ equals
$$
 \frac{P(v)}{1548800\prod_{j=1}^6(v+2j+1)},\qquad v=p-1 .
$$
In ascending degree the coefficients of $P$ are
$$
 (-108394502517,\ 349211945144,\ 378721320399,\ 145248532312,\
 27628603137,\ 2804213416,\ 145314981,\ 3021128).
$$
This polynomial is increasing for $v\ge0$ and negative at $241195/10^6$ by exact substitution. Consequently the limiting value is strictly negative throughout the claimed interval. For each fixed power, sufficiently large finite multiples of four give the obstruction. The slightly stronger numerical endpoint matters because it rules out the uniform circle as the sharp test. There is no claim of an optimal weight.

## 4. Scope and verification

[De Rosa and Tione, Theorem 6.1 and Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26) distinguish the rank bound from rigidity. [De Rosa, Firester and Tsiamis, Theorem 1.2 and Remark 2](https://arxiv.org/pdf/2609.20459v2#page=3) give a dimension-dependent positive interval below two and obstruction above four. See also [Jakimiuk, Kolasiński and Leśniak, Question 11.6](https://arxiv.org/pdf/2607.22782v1#page=46). Here the upper interval is a result on projection of **simple** bivectors. Contractivity on the full exterior norm would require a separate calculation. The [fourth-power argument](quartic-atomic.md) gives the stronger SAC statement at the upper endpoint. The lower obstruction here keeps the plane dimension fixed. The Fourier recurrence and Lewis normalization are classical. Priority for their application here and for the weighted obstruction remains unresolved.

[Angular.lean](Angular.lean) checks nine steps including the Fourier sign induction, the passage from partial sums to the mixed bound under scalar convergence hypotheses, the gap implications and the sign of $P$. The geometric reductions, harmonic analysis and variation formulas are hand proofs. Run **python3 -B -W error angular.py** with SymPy 1.14.0, NumPy 2.2.5 and SciPy 1.15.3. The [script](angular.py) verifies the polynomial expansion exactly and independently differentiates finite frames. The sampling checks are diagnostics.
