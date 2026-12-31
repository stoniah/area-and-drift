# Can strict projections coexist with an actual loss of rank?

**Proposed theorem.** Yes, in high dimension. For every sufficiently large integer $q$ there is a norm on $\Lambda^{2q+1}\mathbb R^{4q}$, smooth off zero, with positive definite Hessian of its square there and simple gradients at every nonzero simple input, for which a finite probability on $(2q+1)$-planes gives an average first-variation matrix of rank exactly $2q$. The norm can be required to be totally convex in [Jakimiuk, Kolasiński and Leśniak, Definition 8.24](https://arxiv.org/pdf/2607.22782v1#page=34), on the **whole exterior space**.

The [previous example](strict-four.md) made several planes look like one. Here the average loses an entire dimension, violating part (a) of the atomic condition. The proof needs a way to combine many small examples without destroying the projection property between arbitrary tilted planes. The key is a dimension-independent extension lemma in sections 2–4. This is a hand proof pending independent review. There is no modest dimension bound asserted.

## 1. The local curvature test in orthogonal coordinates

Use a positive smooth unoriented $k$-area given on a frame by its Euclidean area times $\exp(f(P))$, where $P$ denotes the **orthogonal** projection onto its span. We distinguish $P$ from the normalized first variation, which may be oblique. All matrix norms below are Frobenius unless labeled operator norms.

Let $Z$ be a symmetric tangent matrix at $P$, so $PZ+ZP=Z$. Write $V=ZP=(I-P)ZP$. In the graph over this plane in direction $V$, the first and second derivatives of the orthogonal projection are
$$
 P'=Z,\qquad P''=2(I-2P)Z^2 .
$$
Indeed in coordinates with $P=\operatorname{diag}(I,0)$ use the graph frame $\binom I{tV_{21}}$ and the orthogonal projection formula. This curve has zero intrinsic acceleration at zero for the induced Euclidean metric on projections, since the acceleration is block diagonal. Euclidean log area has second derivative $\|Z\|^2/2$.

Let $C$ be the symmetric trace gradient of any smooth extension of $f$ to symmetric matrices near $P$. The normalized first variation in the trace convention is $P+2PC(I-P)$. In the graph coordinates the derivative of log area on a displacement $V$ is $2\operatorname{tr}(CV)$. The canonical simple support therefore has log second derivative $-4\operatorname{tr}(CV CV)$, by the logarithmic determinant. Consequently the positivity test of [the smooth extension theorem](horizontal-smooth.md) becomes
$$
 \mathcal Q_f(P,Z)=\tfrac12\|Z\|^2+d^2 f_P[Z,Z]
 +2\operatorname{tr}(C(I-2P)Z^2)+4\operatorname{tr}(CZP CZP)>0 \tag{1}
$$
for $Z\ne0$. Indeed the difference of log area and log support is stationary and frame independent, so its Hessian agrees up to invertible coordinates with the horizontal log Hessian. Equivalently use the intrinsic Hessian of $f$ in place of its two derivative terms $d^2 f$ and $2\operatorname{tr}(C(I-2P)Z^2)$.

## 2. A block extension lemma

Let $h$ be a smooth function on the two-planes of $\mathbb R^4$, viewed as orthogonal projections. Assume $\mathcal Q_h>0$ for every nonzero tangent vector and $\|h\|_{C^1}\le\epsilon$ with a sufficiently small absolute $\epsilon>0$. No upper bound on the second derivatives of $h$ enters this smallness assumption.

For **every** $q$ and $0<k<4q$ split $\mathbb R^{4q}$ orthogonally into $q$ four-dimensional blocks. There exists a smooth $f$ on the $k$-planes satisfying (1) with the following rule on all direct sums of planes in the blocks.

* Add the values of $h$ on the blocks of plane dimension two. Every other block contributes zero.
* The normalized first variation is the direct sum of those for $h$ in the two-dimensional blocks and the orthogonal projections in the other blocks.

Here is a formula. For a symmetric compression $A=P_{ii}$ write
$$
 d(A)=\operatorname{tr}(A-A^2),\qquad 0\le A\le I .
$$
Call a block active if $d(A)<1/16$ and exactly two eigenvalues exceed $1/2$. In that region let $S(A)$ be the orthogonal projection onto their spectral subspace. Choose a fixed smooth nonnegative cutoff $\chi$ with $\chi(0)=1$, vanishing for $d\ge1/32$, and $\chi(d)\le1-8d$ on $[0,1/16]$. For example multiply $1-8d$ by a smooth cutoff between $1/64$ and $1/32$. Set
$$
 \phi(A)=\chi(d(A))\,h(S(A))
 \quad\text{on active blocks},\qquad
 \phi(A)=0\quad\text{otherwise},\qquad f(P)=\sum_i\phi(P_{ii}).
$$
This is smooth on a neighborhood of the compact set of compressions. At a direct sum each block is a projection. Derivatives of $d$ on within-block tangents are zero, and cross-block tangent entries do not enter the first derivative. This gives both stated rules by section 1.

## 3. Cost of mixing blocks

Write $P=A+R$ with $A$ the block diagonal, $Z=D+O$ with $D$ the block diagonal, and $d_i=d(A_i)$ where $A_i=P_{ii}$. In this section $R,O$ have zero diagonal blocks. We have
$$
 \sum_{j\ne i}\|P_{ij}\|^2=d_i,\qquad
 \|R\|_{\rm op}\le2,\qquad \|A\|_{\rm op}\le1.
$$
The first identity is the trace of the diagonal part of $P^2=P$. Define the error budget
$$
 \mathcal E=\|O\|^2+\sum_{i\text{ inactive}}\|D_i\|^2+
                 \sum_{i\text{ active}}d_i\|D_i\|^2 .
$$
All implicit constants below are independent of $q,k,h$. The trace gradient $C$ is block diagonal with blocks $C_i=\nabla\phi(A_i)$ and $\|C\|_{\rm op}\le C_0\epsilon$ by the fixed spectral gap and cutoff. We assume $\epsilon\le1$.

For a single compression put
$$
 B_A(D)=d^2\phi_A[D,D]+2\operatorname{tr}(C_A(I-2A)D^2)
                      +4\operatorname{tr}(C_A DA C_A DA).
$$
Then
$$
 \left|\mathcal Q_f(P,Z)-\tfrac12\|Z\|^2-\sum_i B_{A_i}(D_i)\right|
 \le C_1\epsilon\,\mathcal E . \tag{2}
$$
For details the ordinary Hessian term separates exactly. In the two trace words expand $P=A+R$ and $Z=D+O$. Terms with one off-diagonal factor have zero trace. Those with two $O$ factors are bounded by $C\epsilon\|O\|^2$ by trace Cauchy–Schwarz and operator norms on the other factors. For a block-diagonal matrix $L$ one has
$$
 \|RLD\|^2,\ \|DLR\|^2
 \le\|L\|_{\rm op}^2\sum_i d_i\|D_i\|^2
 \le\|L\|_{\rm op}^2\mathcal E,
$$
using $d_i\le1$. In a term with one $O$ and at least one $R$, the remaining $D$ can be grouped with a neighboring $R$ across block diagonal factors, reading cyclically. The displayed estimate and Cauchy–Schwarz give the claimed bound. With two $R$ factors and no $O$ the only such word is $\operatorname{tr}(CDR CDR)$, bounded by $\|CDR\|^2$. This proves (2). Here and below a generic constant in a scalar estimate is independent of the block count.

We will also need control of the nontangent part of $D_i$ on active blocks. Relative to $S_i=S(A_i)$ write $D_i=T_i+N_i$, its off-diagonal and diagonal parts in the splitting by $S_i$. The diagonal block of $PZ+ZP=Z$ gives
$$
 A_iD_i+D_i A_i-D_i=-\sum_{j\ne i}(P_{ij} Z_{ji}+Z_{ij}P_{ji}).
$$
In an eigenbasis of $A_i$ the factors on the components of $N_i$ have absolute value at least $\sqrt{1-4d_i}$. Indeed each eigenvalue $\lambda$ has $\lambda(1-\lambda)\le d_i$. Thus with $o_i^2=\sum_{j\ne i}\|O_{ij}\|^2$,
$$
 \|N_i\|\le 3\sqrt{d_i}\,o_i,\qquad
 \sum_{\rm active}\|D_i\|\|N_i\|\le 3\mathcal E. \tag{3}
$$

## 4. Paying for the curvature of each compressed plane

Work in a single active block, suppressing the index. Put $S=S(A)$, $W=dS_A[D]$, a symmetric tangent at $S$. We claim
$$
 B_A(D)=\chi(d)\left(\mathcal Q_h(S,W)-\tfrac12\|W\|^2\right)
      +O\!\left(\epsilon (d\|D\|^2+\|D\|\|N\|)\right). \tag{4}
$$
The point is that the full second derivative of $h$ occurs at **exactly** the tangent $W$.

Here is the cancellation explicitly. Write $H$ for the intrinsic gradient of $h$ at $S$ in the Frobenius metric, a symmetric tangent matrix. Put $J=I-2A$, $p=\operatorname{tr}(JD)$, and
$$
 \mathcal L(A,C,D)=2\operatorname{tr}(C(I-2A)D^2)+4\operatorname{tr}(CDA CDA).
$$
Then $C=\nabla\phi_A=\chi' h J+\chi(dS_A)^*H$, with all scalar factors evaluated at $d$ or $S$ as appropriate. In the chain rule for $d^2\phi_A[D,D]$ the sole second derivative of $h$ is $\chi\operatorname{Hess}h_S[W,W]$. This is precisely the intrinsic term in $\chi(\mathcal Q_h-\|W\|^2/2)$. After subtracting, the exact remainder is
$$
 \chi\langle H,d^2S_A[D,D]\rangle
 +2\chi'p\langle H,W\rangle
 +(\chi''p^2-2\chi'\|D\|^2)h
 +\mathcal L(A,C,D)-4\chi\operatorname{tr}(HWS HWS).
$$
The first inner product automatically ignores the normal component of the acceleration. All coefficients are smooth with bounded derivatives on the active closure by the spectral gap. This expression is quadratic in $D$ and linear or quadratic in the value and first derivative of $h$ at $S$.

The segment from $A$ to $S$ keeps the spectral projection $S$ fixed, preserving the eigenvalue gap, and $\|A-S\|\le2d$. Thus the remaining expression changes by at most $C\epsilon d\|D\|^2$ when replacing $A$ by $S$, with no derivative of $dh$ required. Replacing $D$ by $T$ at $S$ costs at most $C\epsilon\|D\|\|N\|$. At $(S,T)$ the remaining expression is zero, since $\phi$ on orthogonal rank-two projections is exactly $h$ and $dS_S[T]=T$. This proves (4).

The derivative of the spectral projection on cross entries divides by the eigenvalue difference, with zero within-group entries. This follows by differentiating $AS=SA$ and $S^2=S$. Hence
$$
 \|W\|^2\le\frac{\|T\|^2}{1-4d},\qquad
 \|D\|^2-\chi(d)\|W\|^2\ge 4d\|D\|^2 .
$$
The second bound uses $\chi(d)\le1-8d$. Combining (2)–(4) yields
$$
 \mathcal Q_f(P,Z)\ge
 \left(\tfrac12-C_2\epsilon\right)\mathcal E+
 \sum_{\rm active}\chi(d_i)\mathcal Q_h(S_i,W_i).
$$
For small absolute $\epsilon$ this is positive unless $\mathcal E=0$. In that case $Z$ lives entirely in active diagonal blocks with $d_i=0$. There $D_i$ is tangent, $W_i=D_i$, $\chi=1$, and the last sum is strictly positive for $Z\ne0$. This completes the extension lemma.

## 5. A small input with a negative mean in two coordinates

Use the construction of [the four-plane example](strict-four.md) with $0<r\le10^{-6}$ variable, $t=r/100$, $a=t^6$, $\delta=t^{10}$. All estimates in sections 2–4 there remain valid for these smaller scales. In the original coordinates and $0\le v\le t^3$ choose the four sign patterns of $t,u$ with $u=(a+t^4)v+v^3$ and $y=0$. They give the average
$$
 \operatorname{diag}((1-z)I_2,z I_2),\qquad
 z=\frac{2\delta t^2+(a-t^4)v^2+v^4}{2g}.
$$
The value $z$ runs continuously from a positive value to a strictly negative value, say $-\beta$ with $\beta>0$.

To put the input in the lemma's small neighborhood, make the linear change from the original graph $X$ to $Y=X/\sqrt r$ and divide the original area by $1-r/2$. This identifies the exterior comparison area of that construction with Euclidean area. The actual area thus agrees with Euclidean area outside $|Y|\le\sqrt r$. On this ball the original $g(\sqrt rY)$ has value $1+O(r)$ and derivative $O(\sqrt r)$ in $Y$ by its displayed bounds. The scaled comparison function has the same estimates, and so does their smooth maximum since its derivative is a convex combination. Hence the log ratio $h$ to Euclidean area has $\|h\|_{C^1}=O(\sqrt r)$ on the Grassmannian, using the uniformly regular chart near zero. Positivity of (1) is invariant under the change of coordinates by the horizontal criterion. The projection matrices change by conjugation by the same block scaling, which leaves the displayed average unchanged.

First choose $r$ small enough for the extension lemma, then keep it fixed, including $\beta$. The order of these choices is essential.

## 6. Cancelling the extra dimension

Take $q$ large enough that $1/(2(q-1))\le\beta$. Choose $v$ giving $z=-1/(2(q-1))$ in section 5. Use the resulting $h$ in the extension lemma for $k=2q+1$.

Choose uniformly one exceptional block from the $q$ blocks. There take the horizontal two-plane plus one of the two vertical coordinate lines, each with probability one half. In each other block use the two-plane from a uniform choice of the four signs in section 5. The same signs may be shared by all nonexceptional blocks, so at most $8q$ planes suffice. Every direct sum has dimension $2q+1$. The first variation is block diagonal, with an ordinary orthogonal projection on the exceptional block. In any fixed block the average horizontal and vertical eigenvalues respectively are
$$
 \frac1q+\frac{q-1}{q}(1-z)=1+\frac1{2q},\qquad
 \frac1{2q}+\frac{q-1}{q}z=0 .
$$
Thus the average has rank exactly $2q$, with trace $2q+1$. Transposition preserves rank. If first variations include the area density, reweight by its reciprocal and renormalize. The average changes by an overall positive scalar.

Finally (1) on the compact Grassmannian gives the smooth strongly convex totally convex extension by [the extension argument](horizontal-smooth.md). This is an existence statement about a norm on the full exterior space. The block formula defined the area on simple inputs first. It would be insufficient to exhibit a different norm with the same simple values and infer contraction for that norm.

## 7. Scope

This strengthens the obstruction in [JKL Question 11.4](https://arxiv.org/pdf/2607.22782v1#page=46) by dropping rank under strong convexity and total convexity together. The [small-dimensional rank loss](atomic-three.md) for positive quadratic forms has a different hypothesis. In that case the prescribed quadratic form fails the projection test, and total convexity plus positive quadratic area precludes such a failure by the [quadratic classification](atomic-spectrum.md). The present construction does not address the least dimension for loss of rank under total convexity, nor does it separate AC from EC. The argument is a research draft, with priority unresolved.

## 8. Fractional rank loss with small operator deviations

For each $\eta>0$ the construction can keep the normalized first-variation projection within $\eta$ of the orthogonal projection in **operator norm at every plane**, independently of $q$. Indeed section 1 gives distance at most $2\|C\|_{\rm op}\le 2C_0\epsilon$. Choose the four-dimensional scale accordingly before choosing $q$. This says nothing about a small global $C^1$ norm of the area itself as dimension grows.

Fix that scale and its $\beta>0$. Choose any $0<\alpha<2\beta/(1+2\beta)$ and $m=\lfloor\alpha q\rfloor$. For large $q$ choose $m$ exceptional blocks uniformly among all subsets of that size and use $z=-m/(2(q-m))$. The formula in section 6 now has vertical eigenvalues zero and horizontal eigenvalues $1+m/(2q)$. The plane dimension is $2q+m$ and the average rank is $2q$. The fraction of rank lost tends to $\alpha/(2+\alpha)>0$ for fixed $\eta$. This is a dimension-dependent obstruction, consistent with results near Euclidean area in a fixed dimension.

[BlockArea.lean](BlockArea.lean) checks algebraic estimates in the block argument and the exact mixture. [block_check.py](block_check.py) tests the projection derivatives, diagonal trace comparison and cancellation on synthetic projections. The uniform estimates, smooth norm construction and rank interpretation are hand proofs.

Run **python3 -W error -B block_check.py** with NumPy for 120 seeded trials and three exact cancellations. The [sharp order argument](rank-order.md) replaces the four-dimensional profile in section 5 and uses the same block lemma to obtain matching upper and lower bounds on the possible rank loss.
