# Every average has enough rank, yet all projected barriers fail

A proposed separation in every dimension $2\le k<n$. **The lower rank bound alone cannot imply the projected concave barrier criterion**, even if one can choose as many projections as desired and a different barrier for each. The basic examples use two-planes in three or four dimensions and smooth positive area integrands arbitrarily close in value to Euclidean area. There is a finite list of planes witnessing the failure.

This separates two conditions in the study of the [anisotropic Michael–Simon inequality, Firester and Tsiamis, Theorem 4.1 and Remark 1(ii)–(iii)](https://arxiv.org/pdf/2608.31164#page=14). **The inequality itself holds for these examples** by [De Philippis, Gennaioli, Pigati and Rindler, Theorem 1.6](https://arxiv.org/pdf/2609.34573#page=4), which uses the ambient rank condition AC1. This applies to rectifiable varifolds with density at least one almost everywhere and finite mass and anisotropic first variation. Thus the projected barrier method has genuinely smaller scope under the definitions tested here. We do not obtain a convex exterior norm, ellipticity, the full atomic condition, or an example for coordinate powers. The difference between control of values and control of derivatives is essential.

**A point about the literature.** The sentence immediately before Theorem 1.6 in [the September 2026 version](https://arxiv.org/abs/2609.34573v1) identifies AC1 with convexity in codimension one. Under the rank definition on the preceding page, the converse to convexity implying AC1 is false. [De Rosa and Tione, Theorem C and the paragraph following it](https://arxiv.org/pdf/2011.09922#page=2) already state this distinction explicitly. AC1 holds in a $C^1$ neighborhood of area, while an arbitrarily small $C^1$ oscillation can destroy convexity. Theorem 1.6 uses the rank property directly. The separation proved below concerns the larger question of **all possible projected barriers**. Small $C^1$ perturbations alone would not give this separation.

## 1. Statement

Let $\Psi$ be a positive smooth function on unoriented two-planes in $\mathbb R^4$. Its area on a frame is Euclidean area times $\Psi$ of the span. Write $B(T)$ for the first-variation matrix, and $P(T)$ for the normalized projection with image $T$. In the convention $dF((I+tH)X)/dt|_{t=0}=F(X)\operatorname{tr}(P(T)H)$ we get $B=\Psi P$ or $\Psi P^\top$, depending on the pairing. Both conventions work below.

**Claim.** For every $\epsilon>0$ there is such an integrand with $\|\Psi-1\|_\infty<\epsilon$ for which

1. Every probability average of $B(T)$ has rank at least two, over the **entire** Grassmannian.
2. On a fixed finite set of planes there is no strictly positive finite sum of functions of the form $\phi(B(T)E)$ or $\phi(E^\top B(T)E)$, even mixing both types. Here $E$ has two orthonormal columns and the barrier $\phi$ on the respective matrix space is concave, positively homogeneous of degree one and nonpositive on matrices of rank below two. Both $E$ and $\phi$ can change with the summand.

The key is a **single probability** on the finite set. For each pair of orthogonal unit vectors $x,y$ split this probability into two nonnegative subprobabilities. The matrix integral over the first part kills $x$, and over the second kills $y$. The split depends on $x,y$. Both projected means are then singular for $E=[x\ y]$. By concavity and homogeneity, each barrier has nonpositive original integral. This is the obstruction of [the barrier alternative](barrier.md) with just two groups per projection. Neither group needs to have a rank-deficient mean in the ambient space.

## 2. A rotationally invariant model

Set
$$
 s=\sqrt{55}/3,\quad D=\sqrt{1+s^2}=8/3,\quad
 P_0=\begin{pmatrix}I_2&sI_2\\0&0\end{pmatrix},
 \qquad P=O P_0 O^\top
$$
with $O$ Haar orthogonal. Throughout, $P$ has trace two. Its symmetric part is
$$
 S=\tfrac12(P+P^\top)=\tfrac{1-D}2 I + D Q,
$$
where $Q$ is the orthogonal projection onto a uniform two-plane. This follows by diagonalizing the two identical two-by-two blocks. Thus $\lambda_{\max}(S)=11/6<2$. The same bound holds for every average. A rank-one matrix of trace two has eigenvalue two with a real eigenvector, impossible by testing the symmetric part there. Rank zero is excluded by trace.

Fix any ordered pair of orthogonal unit vectors $x,y$. Put $a=x^\top P x$, $b=y^\top P y$. We have $\mathbb E a=\mathbb E b=1/2$. Here is the crucial strict inequality
$$
 \Delta:=\mathbb E|a-b|=D\,\pi/8=\pi/3>1 . \tag{1}
$$
Indeed, for $u=(x+y)/\sqrt2$, $v=(x-y)/\sqrt2$, the difference for $Q$ is $2v^\top Q u$. The variable $r=u^\top Q u$ is uniform on $[0,1]$. It is the ratio of a sum of two independent standard Gaussian squares to the sum of those and two more, so the numerator and the remaining summand are independent exponentials of equal rate. Conditional on $r$, the vector $Q u-r u$ has length $\sqrt{r(1-r)}$ and uniform direction on the two-sphere in $u^\perp$ by rotation invariance. The expected absolute value of one coordinate of this unit direction is $1/2$. Hence $\mathbb E|2v^\top Q u|=\int_0^1\sqrt{r(1-r)}\,dr=\pi/8$.

Let $\sigma=\operatorname{sign}(a-b)$, with zero at ties. Use the fractional weight
$$
 w=\tfrac12-\frac{\sigma}{2\Delta}.
$$
It is uniformly separated from both zero and one. Swapping the two vectors gives $\mathbb E(\sigma a)=\Delta/2$ and $\mathbb E(\sigma b)=-\Delta/2$. Consequently
$$
 \mathbb E(w P x)=0,\qquad \mathbb E((1-w)P y)=0 . \tag{2}
$$
The scalar components along $x$ and $y$ respectively vanish by substitution. All other components vanish by reflections that fix the tested axis and preserve the weight. The same calculation works after transposition.

## 3. A finite set works simultaneously for the continuum of frames

For a fixed frame set $A(P)=(P x,P y)\in\mathbb R^8$, and $b_0=(0,\mathbb E P y)$. Equation (2) reads $\mathbb E(w A)=b_0$. With $\eta=(1-1/\Delta)/2>0$, every vector $z$ of norm one satisfies
$$
 \mathbb E (z\cdot A)_+- z\cdot b_0\ \ge\ \eta\,\mathbb E |z\cdot A| . \tag{3}
$$
The right side is strictly positive. To check this, the linear span of the orthogonal conjugates of $P_0$ is the entire matrix space. In fact, averaging diagonal sign conjugates retaining the character given by the product of signs at positions 1 and 3 isolates $s$ times the matrix unit at $(1,3)$, since the reversed entry is zero. Permutation yields all off-diagonal units. Plain sign averaging gives $\operatorname{diag}(1,1,0,0)$ and permutations thereof, spanning all diagonal matrices. Thus the images under the surjection $M\mapsto(M x,M y)$ span $\mathbb R^8$. Haar probability has full support.

All expressions in (3) after removing $w$ depend continuously on the frame and $z$. By compactness the strict margin is uniform. Choose a finite probability on the orbit approximating the integrals on the left of (3) uniformly, also for the transposed orbit. For example partition the orthogonal group into finitely many positive-measure pieces of sufficiently small diameter up to a null set. Choose a representative per piece and use its mass. Uniform continuity gives the approximation. The representatives can be chosen with pairwise distinct image planes since a prescribed image plane has Haar measure zero.

For these finitely many matrices $P_i$ and probabilities $p_i$, the left side in (3) is still strictly positive in every direction. The first term is the support function of
$$
 \left\{\sum_i p_i w_i A(P_i):\ 0\le w_i\le1\right\}.
$$
The finite target $(0,\sum_i p_i P_i y)$ belongs to this set by separation. The resulting exact weights give (2) for the finite law. The argument works simultaneously in both conventions, with separate splits allowed. There is no assumption of a uniform quadrature rule for discontinuous sign functions.

## 4. Realizing the matrices by a single smooth integrand

For each chosen plane $T_i=\operatorname{im}P_i$ use an orthogonal splitting $T_i\oplus T_i^\perp$. We have
$$
 P_i=\begin{pmatrix}I&B_i\\0&0\end{pmatrix},
 \qquad \|B_i\|_{\rm op}=s<\sqrt8 .
$$
For a smooth log area correction $h=\log\Psi$, the trace gradient of $h$ at a plane in its own orthogonal graph coordinates is precisely the upper-right block of its normalized projection. Indeed an ambient perturbation $H$ contributes $\operatorname{tr}H_{11}$ to log Euclidean area, and the graph changes to first order by $H_{21}$. The trace gradient is the matrix paired with $H_{21}$ by trace.

In disjoint small graph neighborhoods write $\ell_i(T_X)=\operatorname{tr}(B_i X)$, where $T_X$ is the graph over $T_i$. By continuity shrink each neighborhood so the trace gradient of $\ell_i$ in the moving orthogonal coordinates has operator norm at most some $s'$ with $s<s'<\sqrt8$. Choose smooth cutoffs $\chi_i\in[0,1]$ supported in these neighborhoods, one near their centers. For $\delta>0$ small put
$$
 h(T)=\delta\sum_i \chi_i(T)\sin(\ell_i(T)/\delta)
$$
with local terms extended by zero. Then $h(T_i)=0$ and its differential there is exactly that of $\ell_i$. Everywhere the trace gradient has operator norm at most $s'+\delta C<\sqrt8$, where $C$ bounds the finitely many cutoff gradients. Also $|h|\le\delta$, so $\exp h$ meets the required closeness.

At every plane the symmetric part of the normalized projection has largest eigenvalue at most $(1+\sqrt{1+(s'+\delta C)^2})/2<2$ by singular value decomposition. This proves the rank assertion exactly as in section 2 after reweighting any probability by $\Psi$ and normalizing it. At the selected planes $\Psi=1$ and the exact matrices are realized. Section 3 now gives the obstruction for this one integrand.

## 5. The smallest support question

Two rank-$k$ projections $P,Q$ always admit a **single** rectangular restriction for which every convex combination has full column rank. To see it, take a $k$-plane $V$ containing $I=\operatorname{im}P\cap\operatorname{im}Q$ and transverse to both kernels. Such planes exist since each transversality condition is open dense among the choices containing $I$. Equivalently, append $k-\dim I$ free columns to a basis of $I$. The product of the two determinants of their projected frames, expressed in the respective image bases, is a nonzero polynomial since each factor is nonzero for some completion.

For $v\in V$, a strictly positive combination of $Pv,Qv$ can vanish only if they both lie in $I$. But then $v=Pv$ by injectivity of $P$ on $V$ and the identity action on $I$, and similarly $v=Qv$. Thus $v=0$. The endpoint cases follow by construction. The [one-projection separation argument](barrier.md) gives a positive rectangular barrier. Positive rescalings are harmless. This proves at least three planes are necessary for the new obstruction. Whether three suffice with **all** ambient averages of rank at least $k$ remains open here.

The example above is a hand proof using compactness. No effective bound on the number of planes is supplied. The outstanding stronger question is whether such failure can occur under significant geometric control, for instance with an elliptic area satisfying the full atomic condition. No historical priority claim is made.

## 6. Codimension one also works

There is a second example for two-planes in $\mathbb R^3$. It uses six groups in each splitting, still with the constants $s,D$ from section 2. This removes any requirement of large dimension or high codimension. The resulting smooth integrand is not asserted to arise from a convex norm on the normal vectors. Compare the convex, even, codimension-one argument of [Firester and Tsiamis, codimension-one proof on page 14](https://arxiv.org/pdf/2608.31164#page=14).

Use the orbit under simultaneous orthogonal conjugation of the rank-two projection
$$
 P_0=\begin{pmatrix}1&0&s\\0&1&0\\0&0&0\end{pmatrix}.
$$
The symmetric part of $I-P$ has eigenvalues $11/6,-5/6,0$. Write $u,v$ for the random orthogonal unit eigenvectors of its positive and negative eigenvalues, obtained from the Haar conjugation. All ambient averages of $P$ have rank at least two by the earlier argument since $\lambda_{\max}(\operatorname{sym}P)=11/6$.

Fix a plane and choose six unit vectors $x_j$ representing lines separated successively by $\pi/6$ on its projective circle. Given $P$, choose the line closest to the projection of $u$ onto the plane, with index $j(P)$, and write $x=x_{j(P)}$. The ambiguous cases have probability zero. The squared projected length of $u$ has expectation $2/3$, independently of the uniform angular coordinate. The angle to the nearest line, with sign, is uniform on $[-\pi/12,\pi/12]$. Hence
$$
 A=\mathbb E(u\cdot x)^2=\tfrac13(1+3/\pi),
 \qquad \mathbb E(v\cdot x)^2=(1-A)/2 .
$$
For the second formula condition on $u$ and use the uniform direction of $v$ in $u^\perp$. Therefore
$$
 \mathbb E(x^\top P x)=1-\tfrac{11}6 A+\tfrac5{12}(1-A)
 =\tfrac23-\tfrac9{4\pi}<0 .
$$
This contrasts with $2/3$ when choosing a line uniformly independently. Mix the closest-line rule with independent uniform choice in respective proportions $8\pi/27$ and $1-8\pi/27$. These are both strictly positive. Denote by $w_j(P)$ the resulting conditional weights. Each is bounded below by the uniform part divided by six. For each $j$,
$$
 \mathbb E\, w_j(P)P x_j=0.
$$
Indeed the six components along their own axes have equal expectation by rotation, with sum zero by the choice of mixture. The other components vanish by reflection in the plane across the chosen axis and reflection in the plane itself. This also applies after transposing all matrices.

For completeness here is the finite reduction for more than two groups. Let $z=(z_j)_{j=1}^6$ be a unit tuple in $(\mathbb R^3)^6$. Then
$$
 \mathbb E\max_j z_j^\top P x_j>0 .
$$
The expectation of the weighted average is zero. Equality would require all six scalars to coincide almost surely since all weights are bounded below. By continuity they would coincide on the entire orbit. Its linear span is again the full matrix space by the sign and permutation argument of section 3, using the three possible pairs of diagonal ones. Thus all matrices $z_j x_j^\top$ would be identical. Their distinct row directions force them all to vanish, a contradiction.

Compactness gives a uniform strict margin in the tuple and the frame. Approximate by a finite law as in section 3 with distinct image planes. For each frame the compact convex set of tuples
$$
 \left(\sum_i p_i w_{ij}P_i x_j\right)_{j=1}^6,\qquad
 w_{ij}\ge0,\quad\sum_j w_{ij}=1,
$$
has strictly positive support function on the unit sphere, so contains zero. Use these exact weights for the finite law. The same choice of representatives works after transposition. Section 4 in dimension three realizes the finite list. Every projected barrier has nonpositive integral.

## 7. Extension to all $2\le k<n$

Let the three-dimensional model occupy a subspace $U$, and choose $W\perp U$ of dimension $k-2$. On the remaining orthogonal space use zero. At the selected planes prescribe
$$
 \widetilde P_i=I_W\oplus P_i\oplus0 .
$$
For any $k$-plane $V$ of input columns, $V\cap W^\perp$ has dimension at least two. If projection onto $U$ has a nonzero kernel there, all matrices already kill the same nonzero vector in $V$. Otherwise choose a two-plane in the image in $U$, apply section 6 and lift each of its six lines to vectors in $V\cap W^\perp$. Each group mean kills the corresponding lifted vector. The argument works in either transpose convention. When the codimension is at least two the four-dimensional model works instead with just two groups.

**Checking the rank bound globally requires some care.** For $k>2$ the trace-two argument alone would not apply. Consider the compact convex hull of all ordinary orthogonal rank-$k$ projections together with all matrices in the following finitely many segments
$$
 I_W\oplus [Q_i+t(P_i-Q_i)]\oplus0,\qquad -1\le t\le1,
$$
where $Q_i$ is orthogonal projection onto $\operatorname{im}P_i$. This notation describes finitely many segments. We include both signs because of the oscillation used in section 4. Every point in this hull has rank at least $k$. A mixture of orthogonal projections alone is a positive contraction of trace $k$. Otherwise write the mixture as
$$
 \alpha(I_W\oplus A)+(1-\alpha)H,\qquad \alpha>0 ,
$$
where $A$ acts on $W^\perp$, has trace two and symmetric maximum eigenvalue at most $11/6$. This follows from the same block formula for $|t|\le1$ and convexity. Here $H$ is a positive semidefinite contraction. The block on $W$ is invertible. Elimination of that block gives a Schur complement $\alpha A+R$ with $R\ge0$, since $R$ alone is the Schur complement for the positive matrix $\alpha(I_W\oplus0)+(1-\alpha)H$. The trace of the complement is $2\alpha+\operatorname{tr}R$ and its symmetric maximum eigenvalue is at most $11\alpha/6+\operatorname{tr}R$, strictly smaller. It has rank at least two. This includes $W=0$ by omitting the elimination.

This compact hull is at positive distance from the closed set of matrices of rank below $k$. Now use section 4 on the larger Grassmannian, taking neighborhoods small enough that the moving orthogonal projections and trace gradients in ambient coordinates differ arbitrarily little from their central values. The coefficient of the central tilt is $\chi_i\cos(\ell_i/\delta)\in[-1,1]$. After fixing the neighborhoods choose $\delta$ small enough for the cutoff derivative term to be arbitrarily small. Thus every normalized stress is uniformly close to this hull, and so is every probability average by convexity. Rank cannot drop. Reweighting handles the unnormalized matrices. The prescribed values at the selected planes are exact.

This gives the separation for every $2\le k<n$. For $k=1$ the linear barriers $X\mapsto e_j^\top X$ on single columns, applied to columns $B e_j$ of a fixed orthonormal basis, sum to $\operatorname{tr}B>0$. Thus the dimension restriction in this general setting is exact.

## 8. Verification and limits

[BarrierSplit.lean](BarrierSplit.lean) checks twelve selected statements. They include the two signed group identities given the scalar moments, the pointwise support margin, strictness for positive averages, recombination for any finite number of groups, the six-line mixture and the trace gap after block elimination. The invariant measure computations, compactness arguments, matrix realization and application to barriers are hand proofs.

Run **python3 -W error -B barrier_split.py** with NumPy 2.2.5. The [seeded diagnostic](barrier_split.py) uses 65536 conjugates per dimension and six sampled frames in each, with both matrix conventions. The four-dimensional sample averages in (1) ranged from 1.0447 to 1.0494. The three-dimensional closest-line means ranged from $-0.0503$ to $-0.0465$, rounded outwards. For each frame the script starts with the analytic weights, then projects increments onto zero row sum, solves the small linear system for the residual vectors and projects back onto probability simplices if needed. The largest absolute component of a group residual after correction was below $10^{-11}$. This is a finite floating-point stress test. Compactness in sections 3 and 6 supplies existence for **every** frame, without asserting that this particular random list works for every frame.
