# The two limiting constants for projected barriers

Does it matter if one direction carries almost all the tilt? Yes, even in the leading constant. The change occurs at Frobenius distance. The two sides can be described using the same real Gaussian eigenvalue limit. This gives a proposed completion of the [order bounds](barrier-threshold.md).

## 1. Statement

Use the barrier class, dimension $2k$ and rank $k$ of the linked note. Define $r_{p,k}$ as the infimum of $\sup_T\|P_T-Q_T\|_p$ at which a family fails to admit a certificate. Here $Q_T$ is perpendicular projection onto the image of $P_T$, and the Schatten norm is the $\ell_p$ norm of the singular values. Initially allow arbitrary compact families of rank-$k$ projections, with repeated images allowed. The same asymptotics will apply to the smooth areas in section 5.

Write $\Lambda_1<\Lambda_2<\cdots$ for the positive increasing eigenvalues in the real square hard-edge limit, numbered from one. That is, they are the joint limits of the smallest eigenvalues of $kA^\top A$ for a real $k$ by $k$ matrix of independent standard normals. Let $g_i$ be independent standard normals independent of this sequence. Define
$$
 L(d)=\inf_{\|x\|_2=1,\ x\text{ finitely supported}}
 \left\{\sum_i\Lambda_i x_i^2-d\left(\sum_i g_i x_i\right)^2\right\},
 \qquad G(d)=\mathbb E L(d),\qquad d\ge0 .
$$
The infimum can use a countable dense set on each finite sphere. There is a unique $d_*>0$ with $G(d_*)=0$. Recall $M=\mathbb E\Lambda_1=\int_0^\infty \exp(-v/2-\sqrt v)\,dv$.

**Proposed theorem.** For every fixed $p$,
$$
 \begin{aligned}
 \sqrt k\,r_{p,k}&\longrightarrow 2\sqrt{d_*} &&(1\le p\le2),\\
 k^{1-1/p} r_{p,k}&\longrightarrow 2\sqrt M &&(2<p\le\infty),
 \qquad 0<d_*<M .
 \end{aligned}
$$
The first obstruction is realized asymptotically by one nonzero tilt in the orbit test. The second uses all equal tilts. The value $2\sqrt{d_*}$ is given implicitly. The theorem concerns the existence of sums of projected concave barriers. Both sorts of counterexample can satisfy the anisotropic Michael–Simon inequality.

## 2. Passing from planes to the Gaussian limit

Here are details about convergence at the small end of the spectrum, which is essential because the negative perturbation can create negative eigenvalues.

Let $E$ be a uniform orthonormal $k$-frame in dimension $2k$. Fix the perpendicular projection $Q$ onto the first $k$ coordinates. Let $\lambda_1\le\cdots\le\lambda_k$ be the eigenvalues of $U=E^\top Q E$. Then
$$
 \left(\frac1{k^2\lambda_i}\right)_{1\le i\le k}
 \ \Longrightarrow\ (1/\Lambda_i)_{i\ge1}
 \quad\text{in }\ell^1, \tag{1}
$$
padding by zeros. We give the reduction to [Ramírez and Rider, Theorem 1](https://arxiv.org/pdf/0803.2043#page=4), at $\beta=1$, $a=0$. Their result gives convergence for every fixed initial segment of the eigenvalues of $kA^\top A$. The reciprocal sequences converge in $\ell^1$ in law. Indeed the expected sum of the tail after $l\ge2$ entries is at most $(k-l)/(k(l-1))$ for $l<k$. Compress to the first $k-l$ coordinates, interlace, and take the reciprocal trace divided by $k$. Each inverse diagonal entry before division has mean $1/(l-1)$ by the inverse chi-square argument in [section 4](barrier-threshold.md). This proves tight tail control by Markov, and the same bounds hold for the limit by truncation. No finite mean for the very first reciprocal is needed.

Generate $E$ from two independent standard Gaussian blocks $A,H$ stacked vertically, by orthonormalizing columns. Its plane is the graph of $X=HA^{-1}$. The inverse eigenvalues of $U$ are those of $I+X^\top X$. Conditional on $A$, the rows of $X/\sqrt k$ have covariance
$$
 W=k^{-1} A^{-\top}A^{-1}.
$$
Its eigenvalues are the above Gaussian reciprocals. The conditional mean squared Frobenius error of $X^\top X/k^2$ from $W$ is $[(\operatorname{tr}W)^2+\operatorname{tr}(W^2)]/k$ by the Gaussian fourth moment, with the last trace taken on the matrix square. Since the trace is tight, the operator error tends to zero in probability, also after adding $I/k^2$. The scalar trace error tends to zero as well by conditional variance $2\operatorname{tr}(W^2)/k$. This gives convergence of fixed eigenvalues and of the trace jointly. Equivalently, on the same space the two decreasing lists are close in $\ell^1$ in probability. Bound the first $l$ differences by $l$ times operator error, and the two tails by twice the tail for $W$ plus trace error and the first $l$ differences. This proves (1).

The [survival calculation](barrier-threshold.md) now identifies $M$ and gives $\Pr(k^2\lambda_1>v)\le e^{-v/2}$. These random matrix inputs have established antecedents. In particular [Ramírez and Rider on spiked populations](https://arxiv.org/abs/1506.04988) treat a related change of population covariance. Our use of (1) is for subtracting a nonnegative form in the complementary block of a random compression.

## 3. Negative tilts and convergence of expectations

Let $D\ge0$ act on the last $k$ coordinates, with eigenvalues $\delta_i$, $d_i=k\delta_i$, and $\sum_i d_i\le B$ for a fixed finite $B$. Consider
$$
 Z_k=k^2\lambda_{\min}(E^\top(Q-D)E).
$$
Two regimes suffice.

1. If $d_1\to d$ and all other $d_i$ are zero, then $\mathbb E Z_k\to G(d)$.
2. If $\max_i d_i\to0$ and $\sum_i d_i\to d$, then $\mathbb E Z_k\to M-d$.

**Uniform integrability.** The positive part is bounded by $k^2\lambda_1$. For the negative part take any $1<q<3/2$. By convexity of the $q$-th power of the negative part of the least eigenvalue as a function of the input matrix, a bound in expectation for a single eigenvalue $B/k$ suffices. Indeed one can include the zero perturbation and use a convex combination. For that single direction use the resolvent bound in [section 4](barrier-threshold.md). For $1\le u\le k^2$ the event $Z_k<-u$ requires $(B/k)R_{u/k^2}>1$, so its probability is at most $C B^3 u^{-3/2}$. For larger $u$ it is impossible once $k>B$. This proves a uniform $q$-moment bound. Rotational invariance permits the fixed direction in the resolvent estimate.

**A test for the distribution.** Put $Y_i=k^2\lambda_i$. In the eigenbasis of $U$ the bottom block of $E$ is a Haar orthogonal matrix $O$ times $\operatorname{diag}(\sqrt{1-\lambda_i})$, by invariance under rotations of the last $k$ coordinates. The matrix $O$ is independent of the eigenvalues because the eigenbasis can be chosen from $U$ alone. For any fixed real $t<Y_1$, define
$$
 b_i(t)=\frac{1-\lambda_i}{Y_i-t},\qquad D_b=\operatorname{diag}\sqrt{b_i(t)} .
$$
Conjugating the shifted compression by $\operatorname{diag}(Y_i-t)^{-1/2}$ gives
$$
 Z_k>t\quad\Longleftrightarrow\quad
 \left\|D_b O^\top\operatorname{diag}(k d_i)O D_b\right\|_{\rm op}<1. \tag{2}
$$
If $Y_1\le t$ the event is impossible. By (1) we may couple the reciprocal lists to converge almost surely in $\ell^1$ by the Skorokhod representation theorem. For fixed $t$, equality $\Lambda_1=t$ has probability zero. On $\Lambda_1>t$, $b(t)$ converges in $\ell^1$ to $(1/(\Lambda_i-t))_i$ by (1), since the denominators after multiplying by $1/Y_i$ are bounded away from zero and $(\lambda_i/Y_i)_i$ has sum $1/k$.

**One direction.** In (2) the norm equals
$$
 d_1\,\frac{\sum_{i\le k} b_i(t)g_i^2}{k^{-1}\sum_{i\le k}g_i^2}
 \ \longrightarrow\ d\sum_{i\ge1}\frac{g_i^2}{\Lambda_i-t}
$$
in probability on $\{\Lambda_1>t\}$. This follows by conditional first moments for differences of the numerator and the law of large numbers for the denominator. The sum is finite almost surely by (1). For $d>0$ the limit is continuous in distribution there by conditioning on all but $g_1$. For each realization it increases continuously and strictly from zero to infinity as $t$ increases from $-\infty$ to $\Lambda_1$, by summability and $g_1\ne0$. Its unique crossing of one is $L(d)$, since the finite-dimensional crossings give the finite-support minima by the same rank-one test and decrease to this crossing. The case $d=0$ gives $L(0)=\Lambda_1$. Thus (2) proves convergence in law and the moment bounds give the first expectation assertion.

**Dispersed directions.** Set $J=O^\top\operatorname{diag}(k d_i)O$ and $d^{(k)}=\sum_i d_i$. Each diagonal entry has mean $d^{(k)}$ and variance at most $2\sum_i d_i^2$ by the sphere fourth moments. Each off-diagonal entry has mean zero and second moment at most $k\sum_i d_i^2/(k-1)$ by summing the squares in one column of $J$. Consequently the conditional mean square Frobenius distance of $D_b J D_b$ from $d^{(k)}D_b^2$ is at most $2(\sum_i d_i^2)(\sum_i b_i)^2$. This tends to zero on every convergent list above. The limiting norm is $d/(\Lambda_1-t)$. Equality with one has probability zero. Equation (2) gives the limit $\Lambda_1-d$ in law and hence the second expectation assertion.

The finite function $G$ is concave as an expectation of infima of affine functions. It is continuous on the positive half-line and also at zero by $L(d)\uparrow\Lambda_1$ as $d\downarrow0$, using the integrable bounds $L(1),\Lambda_1$ for $0\le d\le1$. It is strictly decreasing by the crossing equation. Testing just the first coordinate gives $G(d)\le M-d$, with strict inequality for $d>0$ since even the first two coordinates give a strict improvement almost surely by the nonzero off-diagonal entry. This proves $0<d_*<M$ and uniqueness.

## 4. Finding the worst tilt

For singular values $s_i$ of the tilt, diagonalize the symmetric part of the projection. It is $Q+D_+-D$, with $D_+$ in the image of $Q$ and $D$ in the perpendicular block, both having eigenvalues
$$
 \delta_i=(\sqrt{1+s_i^2}-1)/2\le s_i^2/4.
$$
Here $Q$ denotes the spectral splitting, which can differ from the original perpendicular projection. The nonnegative block costs $o(1)$ in the scaled mean whenever $k\sum_i\delta_i\le B$. Indeed choose the minimizing unit vector before restoring it, and average the orientation of $D_+$ independently in the image of $Q$, which preserves the expected minimum by invariance. The expected squared length of that test vector's image in $Q$ is at most $m_k+\|D\|_{\rm op}$ by its Rayleigh quotient. Hence the expected increment after scaling is bounded by
$$
 k^2\frac{\operatorname{tr}D_+}{k}(m_k+\|D\|_{\rm op})=o(1).
$$

For $1\le p\le2$ and $\|s\|_p\le a/\sqrt k$, the trace of $D$ is at most $a^2/(4k)$. By concavity of the minimum, the worst lower bound after dropping $D_+$ is attained by putting the entire trace allowance in one perpendicular direction. Its limiting scaled mean is $G(a^2/4)$. A single $s_1=a/\sqrt k$ asymptotically attains that bound, including the positive block.

For $2<p\le\infty$ and $\|s\|_p\le a k^{1/p-1}$, the trace has the same upper bound by norm comparison. Now $\max k\delta_i\le (a^2/4)k^{2/p-1}\to0$. On any subsequence take a further subsequence where $k\operatorname{tr}D$ converges. Section 3 gives limiting scaled mean at least $M-a^2/4$. The equal choices $s_i=a/k$ attain it. The [orbit criterion](barrier-threshold.md) applied above and below the resulting zeros proves both claims for arbitrary families.

## 5. Smooth areas at the same constants

In both cases a fixed $a$ above its threshold gives a negative mean with margin $c/k^2$. Thus the [smooth realization](barrier-elliptic.md) applies, using $a$ in place of 5 for the single tilt. The covariance estimate still holds because $a$ is fixed and positive. To retain the leading constants, for any orthogonal projection $Q$ and symmetric $C$ use
$$
 \|2 Q C (I-Q)\|_p\le\|C\|_p\quad(p=1),\qquad
 \|2 Q C (I-Q)\|_\infty\le 2\|C\|_\infty .
$$
Indeed the off-diagonal part of $C$ equals $(C-R C R)/2$ for the reflection $R=2Q-I$, and has nuclear norm twice that of the upper off-diagonal block. At a single-tilt center the symmetric coefficient $C_i$ of that construction has nuclear norm $a/\sqrt k$. The cutoff error there and throughout the support has nuclear norm $O(1/(\sqrt k\log k))$. This gives the desired bound for every $p\le2$. At equal-tilt centers the uniform operator bound $(a+o(1))/k$ gives the desired bound for $p>2$ by rank. All smoothness, total convexity, exterior Hessian and uniform scalar estimates persist. Thus the infimal asymptotic thresholds hold already among these areas.

The explicit evaluation of $d_*$ and finite-dimensional minima remain open here. It is a hand proof pending independent review. Historical priority remains undetermined.

## 6. The transition window

In fact the preceding argument extends to moving exponents. Suppose $p_k\ge2$ tends to 2 with
$$
 (p_k/2-1)\log k\longrightarrow c\in[0,\infty).
$$
Then the threshold satisfies
$$
 k^{1-1/p_k}r_{p_k,k}\ \longrightarrow\
 2\sqrt{\min(M,e^c d_*)} .
$$
Thus the change of behavior occurs when the extra cost of concentrating the tilt reaches the ratio $M/d_*$. A mixture cannot lower the leading threshold.

Indeed put $q=p_k/2$, and use the budget $\|s\|_{p_k}\le a k^{1/p_k-1}$, $B=a^2/4$. We have $\sum_i d_i^q\le B^q k^{1-q}$ and $\sum_i d_i\le B$. Separate the entries $d_i$ above $1/\log k$ from the rest. Write $D_k,h_k$ for the two sums and take any convergent subsequence with limits $D,h$. Since the larger entries have $d_i^{q-1}\ge (\log k)^{1-q}\to1$ and the remaining portion has $q$-power sum at least $k^{1-q}h_k^q$, we have
$$
 e^c D+h\le B.
$$
After dropping the positive block, concavity allows all larger entries to be merged into a single direction for a lower bound. If there are none, use the dispersed case. Otherwise the rescaled negative perturbation in (2) is a sum of the one-direction term and a dispersed term. Conditional on the converging lists, the dispersed term differs by $o_{\Pr}(1)$ in operator norm from $h D_b^2$ by the same variance bound, even though its columns are dependent on the first direction. The single row can still be coupled by normalizing the first $k$ Gaussians and completing to a Haar basis conditionally. In $\ell^2$ the vector with entries $\sqrt{b_i(t)}g_i$ then converges in probability to $(g_i/\sqrt{\Lambda_i-t})_i$, by the square-root inequality and the same conditional first moment argument. Thus the limiting test operator is
$$
 h\,\operatorname{diag}(1/(\Lambda_i-t)) + D\,v v^\top,
 \qquad v_i=g_i/\sqrt{\Lambda_i-t}.
$$
If $\Lambda_1<t+h$ its norm exceeds one. If $\Lambda_1>t+h$, its norm is below one exactly when $D\sum_i g_i^2/(\Lambda_i-t-h)<1$ by conjugation by the positive diagonal square root of the remaining margin. Equality cases have probability zero as in section 3. This gives limit $L(D)-h$ and the same uniform integrability. Consequently the limiting lower bound on the scaled mean is
$$
 G(D)-h\ \ge\ G(D)-B+e^c D\
 \ge\ \min(M-B,G(Be^{-c})).
$$
The last inequality uses concavity on $[0,Be^{-c}]$. Both endpoint values are attained in the limit by the equal and single tilts at the given budget. In the single case $\sqrt k\,s_1\to a e^{-c/2}$. The realization of section 5 applies since these coefficients stay bounded above and bounded away from zero for $a>0$. This proves the formula. When $(p_k/2-1)\log k\to+\infty$ with $p_k\to2$ from above, the dispersal argument in section 4 applies directly. The first regime of section 4 is uniform for $1\le p_k\le2$.

## 7. Checks and limitations

Run **python3 -W error -B barrier_spike.py** with NumPy 2.2.5. The [script](barrier_spike.py) uses seed 814601 and 4000 frames per dimension. It compares a one-dimensional root calculation for the perturbed eigenvalue to a direct eigensolve, restores the positive direction, and separately tests the Gaussian approximation using the top block of the same frames before normalization. At $k=64$ the estimated zeros of the two empirical means were about $.501$ and $.498$. Sampling error and finite-size bias remain. In particular this gives no proof of an exact value $1/2$. At $d=.4$ the mean increment on restoring the positive block went from about $.021$ at $k=4$ to $.00009$ at $k=64$.

[EllipticBarrier.lean](EllipticBarrier.lean) checks the non-strict rank-one test in a real inner product space, the finite variance bound given the entry estimates, the dispersal inequality and the budget argument selecting an endpoint. The distributional convergence, expectation estimates and geometric applications are hand arguments.
