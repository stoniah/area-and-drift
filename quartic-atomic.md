# Why fourth powers of coordinate areas satisfy the atomic condition

Take a parallelogram in any dimension, compute its signed shadows on all coordinate planes and take the fourth root of the sum of their fourth powers. Could averaging the first variations of different planes look like the response of just one plane? **No.** In fact every pair of distinct planes satisfies the strict trace inequality called the scalar atomic condition (SAC). The proof also gives a quantitative bound. This addresses a specific case of the question behind [De Rosa and Tione, Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26). At larger powers the answer can change, even [in four dimensions](plucker.md).

One observation makes the proof short. In a suitable basis, replacing every signed area by an inner product preserves the fourth-power sum **and its entire first derivative**. Cubing that Gram matrix entry by entry gives a positive semidefinite matrix. A least squares inequality and Hölder do the rest.

## 1. Statement

Let $A:\mathbb R^n\to\mathbb R^m$ be any injective linear map. For a real $n$ by two frame $B$ of rank two write $X=AB$, with rows $x_i$. Put
$$
 F(B)=\left(\sum_{i<j}\det(x_i,x_j)^4\right)^{1/4},\qquad
 L_B=(\nabla_B\log F)^\top,\qquad P_T=B L_B,\quad T=\operatorname{im}B .
$$
Here $L_B B=I$ by differentiation under right basis changes. The projection $P_T$ is independent of basis. Throughout, the trace pairing in the variation of log area is $\operatorname{tr}(P_T D)$ under $B\mapsto(I+tD)B$.

**Theorem.** For all two-planes $T,S$,
$$
 2-\operatorname{tr}(P_T P_S)
 \ \ge\ \tfrac34\|H\circ|H|-K\circ|K|\|_F^2
 \ \ge\ c(A)\|\Pi_T-\Pi_S\|_F^4 . \tag{1}
$$
Here $H,K$ are normalized Gram matrices defined below, $\circ$ and absolute value are entrywise, $\Pi$ is Euclidean orthogonal projection, and $c(A)>0$ for fixed dimensions and measurement map. The gap is strictly positive for distinct planes. The same strict inequality and fourth-power distance bound hold in codimension two for **ordinary coordinate minors**, by orthogonal complementation.

In particular SAC, the exposed condition EC and the atomic condition AC hold. To see the rank assertion directly, let $Q$ be a probability average of these projections. If its image fits in a two-plane $T$, then $P_TQ=Q$, whence $\operatorname{tr}(P_TQ)=2$. By (1) the measure must be concentrated on $T$, giving rank exactly two. This includes the standard positive reweighting by area in the definition of AC. The same argument works in the complementary dimension using its own projections and trace.

## 2. From determinants to the Gram matrix

Use [Lewis normalization at power four](lewis.md) to choose a basis for which
$$
 \sum_i |x_i|^2 x_i^\top x_i \quad\text{is a scalar multiple of } I_2.
$$
For existence, maximize $\log\det R-\sum_i |x_iR|^4/4$ on symmetric positive definite $R$, starting with any frame. The objective is strictly concave, tends to minus infinity at infinity and at bounded singular limits, and has a unique maximizer. Right orthogonal invariance allows unconstrained differentiation at that maximizer by polar decomposition. This yields the displayed relation with scalar one. Now use one common scaling to make $H=XX^\top$ have entrywise fourth norm one. The resulting $H$ is unique because any change of the starting frame is absorbed by the optimization up to an orthogonal factor. Equivalently two such bases, first scaled to scalar one, are both maximizers starting at either frame. Define $K=YY^\top$ for $S$ in the same manner, with $Y=AC$.

The following polynomial identity holds **before** choosing the basis. Write $x_i=(a_i,b_i)$. Then
$$
 \sum_{ij}(x_i\cdot x_j)^4-2F(B)^4
  =\left(\sum_i(a_i^4-b_i^4)\right)^2
    +\left(\sum_i 2a_i b_i(a_i^2+b_i^2)\right)^2 . \tag{2}
$$
Indeed the difference of the two fourth powers for a pair of rows is the dot product of their two summands on the right, by difference of squares. Both sums vanish in the chosen basis. Therefore the two functions on the left agree there to first order in **every** direction, without differentiating the choice of basis.

Put $G=H^{\circ 3}$, $J=K^{\circ 3}$. They are positive semidefinite, since they are Gram matrices of the tensor cubes of the rows. Differentiating (2) at the normalized frames gives
$$
 L_B=2 X^\top G A,\qquad L_C=2Y^\top J A,\qquad
 X^\top G X=Y^\top J Y= I_2/2 . \tag{3}
$$
The last identities are also consequences of $L_B B=L_C C=I_2$. The scalar factor two accounts for the two appearances of $X$ in $XX^\top$.

## 3. Least squares and strict separation

For the semidefinite inner product given by $G$, the columns of $\sqrt2 X$ are orthonormal. Subtract their projection from each column of $Y$ and expand its nonnegative squared length. This gives
$$
 \|L_B C\|_F^2=4\|X^\top GY\|_F^2\le2\langle G,K\rangle\le2 .
$$
The last inequality is entrywise Hölder with exponents $4/3,4$. Equality in Hölder requires $H=K$, hence $T=S$ by injectivity of $A$. With $U=L_B C$, $V=L_C B$, we have the exact gap decomposition
$$
\begin{aligned}
 2-\operatorname{tr}(P_TP_S)
  &=\langle G-J,H-K\rangle+\tfrac12\|U-V^\top\|_F^2\\
  &\quad+\left(\langle G,K\rangle-\tfrac12\|U\|_F^2\right)
       +\left(\langle J,H\rangle-\tfrac12\|V\|_F^2\right).
\end{aligned} \tag{4}
$$
All terms are nonnegative. For real entries,
$$
 (a^3-b^3)(a-b)\ \ge\ \tfrac34(a|a|-b|b|)^2,\qquad
 2\left\lvert a\lvert a\rvert-b\lvert b\rvert\right\rvert\ \ge\ (a-b)^2 .
$$
In the second inequality the outer bars denote the absolute value of the difference. For equal signs the first follows by expanding the difference as $(a-b)^4/4$. For opposite signs use $|a|^3|b|+|b|^3|a|\ge2a^2b^2$. The second follows by factoring for equal signs and Cauchy for opposite signs. Thus the gap controls $\|H-K\|_F^4$ by finite dimensionality.

For clarity, normalized frames vary smoothly in a local chart. The maximizer above has negative definite Hessian by the log determinant term, so use the implicit function theorem. In particular compactness bounds the smallest nonzero eigenvalue of $BB^\top=A^\dagger H(A^\dagger)^\top$ away from zero, where $A^\dagger$ is a fixed left inverse. Applying $I-\Pi_S$ to $BB^\top-CC^\top$ gives $(I-\Pi_S)BB^\top$. Hence $\|\Pi_T-\Pi_S\|_F=\sqrt2\|(I-\Pi_S)\Pi_T\|_F\le C(A)\|H-K\|_F$. This proves (1).

For ordinary coordinate minors the Hodge star is a signed permutation. Differentiating the complementary action gives $P_{T^\perp}=I-P_T^\top$ as in [the rank argument](rank-window.md). The trace gap is unchanged since $(n-2)-\operatorname{tr}((I-P_T^\top)(I-P_S^\top))=2-\operatorname{tr}(P_TP_S)$. The distance between orthogonal projections is unchanged as well.

## 4. Exactly when the distance bound can be quadratic

For the measured two-plane problem the uniform scalar condition USAC and the quadratic exposed condition QEC hold **if and only if** at every two-plane the rows of $A$ nonzero on that plane span the ambient dual. In particular ordinary coordinate measurements fail both when $n>2$. The quartic behavior in (1) can be sharp.

For sufficiency, the map $T\mapsto H\circ|H|$ is continuously differentiable and injective. To see injectivity of its derivative, take a normalized differentiable path with derivative zero in these transformed coordinates. Every active row has fixed length to first order by the diagonal entries. It therefore changes by an infinitesimal rotation with some angular speed $\omega_i$. The derivative of the inner product of two rows that are neither perpendicular nor parallel forces their speeds equal. If there are at least three projective directions this connects all rows. Indeed perpendicular directions are connected via a third, and copies of a direction can be compared through any nonperpendicular different direction.

Thus in that case, after removing a common rotation, every active row has zero derivative. By the spanning assumption the whole frame then has zero derivative. This implies zero tangent vector on the Grassmannian.

If there are only two directions, the balancing identity forces them to be perpendicular. Rotate the columns so the directions are the two axes. Write $b_1,b_2$ for the frame columns. The set $I$ of forms with $a_i b_1\ne0$ must span the annihilator of $b_2$. Indeed these forms kill $b_2$. If their rank were at most $n-2$, choose a two-plane in their common kernel. Every form active on that new plane would kill $b_1$, contradicting the **global** spanning assumption. Hence $a_i\dot b_1=0$ on $I$ forces $\dot b_1$ to be a multiple of $b_2$. Likewise $\dot b_2$ is a multiple of $b_1$. These variations preserve the plane to first order. This step matters because several parallel rows may otherwise rotate at different speeds without affecting the transformed Gram matrix to first order.

We have an injective immersion of a compact manifold. It controls distance from below by a uniform linear factor, by local coordinate inverses and compactness off the diagonal. Applying (1) gives USAC, hence QEC.

Conversely, if the active rows on $T$ fail to span, take a nonzero vector $v$ killed by all of them. Then $Av$ is supported entirely on zero rows of $AB$ and $v\notin T$ by injectivity. Put $B_t=B+t v e_1^\top$ with plane $S_t$. Its distance to $T$ is comparable to $|t|$. Its left inverse satisfies $L_{B_t}=L_B+O(|t|^3)$ directly from the minors. A minor involving only active rows is unchanged, as is its full frame gradient. Every other minor is $O(|t|)$ with bounded derivative and contributes cubically to the gradient of $F^4$. For any test matrix $M$ with $MB=0$ and $L_B M=0$,
$$
 \operatorname{tr}(M P_{S_t})
 =\operatorname{tr}((L_{B_t}-L_B)M(B_t-B))=O(|t|^4).
$$
These are the annihilation conditions in [JKL, Definition 9.3](https://arxiv.org/pdf/2607.22782#page=35), with the test matrix transposed according to the pairing convention. Thus QEC fails, and taking $M=I-P_T$ gives the same obstruction to USAC. Together with (1) this proves the sharp order. In the coordinate example $B_t=(e_1+t e_3,e_2)$ the trace gap is $t^4/(1+t^4)$.

## 5. A general construction in every dimension

The underlying argument extends to any strictly convex norm $N$ on real symmetric $n$ by $n$ matrices, continuously differentiable off zero, whose gradient is positive semidefinite at nonzero positive semidefinite inputs. Gradients use the trace inner product. For rank $k$ frames $B$ put
$$
 F_N(B)=\inf_{R\succ0,\ \det R=1} N(B R B^\top)^{k/2}. \tag{5}
$$
This defines a positive $C^1$ area density satisfying SAC. For a basis change by $U$, insert $URU^\top/|\det U|^{2/k}$, which preserves the constraint and accounts for the required factor $|\det U|$.

For a proof replace the constraint by $\det R\ge1$ on positive definite matrices, a convex set by concavity of log determinant. Scaling forces equality. The minimum exists since bounded objective bounds $R$ by full rank and finite-dimensional norm equivalence, and the determinant bound keeps eigenvalues away from zero there. These bounds hold locally uniformly for nearby frames. Strict convexity gives uniqueness, since distinct positive proportional matrices cannot both minimize. Hence the optimizer is continuous by compactness, and comparison at the old and new optimizers gives the derivative with the optimizer held fixed. This proves $C^1$ regularity.

Absorb the optimizing square root into the basis, then scale so $H=BB^\top$ has $N(H)=1$. Set $G=\nabla N(H)$. Differentiation gives $L_B=kB^\top G$ and $B^\top G B=I_k/k$. For another normalized frame $C$ and $K=CC^\top$, least squares gives
$$
 \|L_B C\|_F^2\le k\langle G,K\rangle \le k .
$$
The second inequality is strict on different planes by strict convexity. Interchange the planes and use $2\operatorname{tr}(UV)\le\|U\|_F^2+\|V\|_F^2$. This gives SAC in every dimension. It also proves strict area decrease under projection to another plane by the arithmetic-geometric mean inequality on squared singular values of $L_B C$.

For instance $N(H)=\|AHA^\top\|_{\ell_{2d}}$ entrywise, with $A$ injective and $d$ a positive integer, has this property by the tensor power argument. For $k=2,d=2$, (2) shows $F_N=2^{1/4}F$. The identity (2) and the existence of a balanced basis justify this conclusion for ordinary fourth powers of two-row minors. For general $k,d$ formula (5) defines its own density. In particular it gives no conclusion here about ordinary fourth powers of three-row minors.

## 6. Scope

This supersedes the [strict projection proof](quartic-kernel.md) for fourth powers of two-row minors. The distinction between a projection test on simple vectors and on the whole exterior space persists. In particular cubing the minors can violate the Plücker relation even though the trace test holds. The [Lewis area](lewis.md) uses a sum of powers of row lengths as the objective. Here the Gram objective also sees angles. For example, at fixed row fourth moment in Lewis position the fourth-power sum of areas varies with the fourth angular harmonic.

The implication of SAC for AC is classical. See [De Rosa and Tione, Theorem 6.1 and Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26) for the earlier rank result and numerical question, and [Jakimiuk, Kolasiński and Leśniak, §§9–11](https://arxiv.org/pdf/2607.22782#page=35) for the different qualitative and quantitative conditions. The present argument gives a sufficient class for Question 11.6. It leaves the general characterization and the all-dimensions problem for ordinary fourth powers unresolved. For separate counterexamples concerning Question 11.4 as written and Question 11.8 see the [flat-face construction](atomic-total.md) and [three-plane example](atomic-three.md). Priority of the Gram construction and its application here is unverified.

## 7. Reproduction and level of verification

[QuarticAtomic.lean](QuarticAtomic.lean) checks (2) for arbitrary finite rows, positivity of the cubed Gram form by four explicit squares, the two-column least squares bound, the scalar entry estimate and their combination into the first inequality of (1). Its final theorem takes the six normalized inner products in (3) as hypotheses and writes the trace as four cross products of column pairings. Normalization, differentiation, the identification with the geometric projections, the uniform criterion and the general construction are hand proofs.

Run **python3 -W error -B quartic_atomic.py** with NumPy 2.2.5 and SciPy 1.15.3. The [script](quartic_atomic.py) independently fits the Gram optimality equations and compares with direct differentiation of the minors for 420 two-plane pairs. It also checks the Gram decomposition for 96 higher-dimensional pairs and the coordinate tilt formula at five scales. The tests are numerical diagnostics.
