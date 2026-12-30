# Three planes for every power above four

**Proposed theorem.** Fix $p>4$. For every sufficiently large integer $d$, there exist three $(3d+1)$-planes in $\mathbb R^{6d}$ whose equally weighted normalized first variation projections for the coordinate $\ell_p$ area have average rank exactly $3d$. This is the least possible number of planes by [the two-projection obstruction](atomic-three.md).

The new point relative to the [random rotation construction](plucker-haar.md) is that the number of planes stays at three. Relative to the [three-plane Walsh argument](power-triple.md), the power range improves and no restriction on the sequence of dimensions $d$ is needed. The cost is a non-explicit existence argument. Together with [small powers](small-power.md) this gives three planes for $1<p<4/3$ or $p>4$ in sufficiently large dimensions by coordinate padding. The role of the two conjugate endpoints remains unclear.

## 1. The target equation

We use [the coordinate definition](plucker.md). Write $E=e_1e_1^\top$, $D=I-E$. Fix a large number $L$ independent of $d$, and set $v=1+L/d$. Choose orthogonal $R$ as in Section 3. In the **original** coordinates $(x,y)$ take three planes in dimension $2d$.

* The graph $y=ARx$.
* The swapped graph $x=R^\top B y$.
* The graph $y=CRx$ enlarged by the first bottom axis, with $C=(1+3L/d)D$.

To describe their projections use coordinates $(Rx,y)$ after evaluating the area in the original coordinates. Our task is to choose $A,B$ near
$$
 A_0=2vE+(1-L/d)D,\qquad B_0=(I+E)/v
$$
so the sum of the three projections has image in the kernel of $V=[-vI,I]$.

Write $H_A,H_B$ for the transposes of the log area gradients with respect to the displayed variables $A,B$. For the last plane, compute the minor sum for the graph with variable $M$, omitting all minors using the first bottom row. This is the area to power $p$ of the enlarged plane, by expansion along the extra axis. Use the transpose of the gradient of its log area at the **invertible** matrix $M=E+C$, denoted by $H_C$. The omitted row has no effect, so $H_C E=0$. The projection formulas from [the graph proof](plucker-haar.md) give
$$
\begin{aligned}
 VP_1&=(A-vI)[I-H_A A,H_A],\\
 VP_2&=(I-vB)[H_B,I-H_B B],\\
 VP_3&=(C-vI)[I-H_C C,H_C]+[0,E].
\end{aligned} \tag{1}
$$
In the third expression the last coefficient of the left inverse is the first bottom coordinate. This follows by using the frame with zero first graph row and differentiating the extra column as in that proof. The first $d$ frame coordinates still have left inverse $[I-H_C C,H_C]$. The change of top coordinates used for the calculation is orthogonal and the chain rule gives the stated gradients.

Setting the $H$ terms to zero gives
$$
 [A+C-2vI,\ I+E-vB]=[A-A_0,\ -v(B-B_0)] .
$$
The main difficulty is controlling the error while solving all $2d^2$ equations. A perturbation small in operator norm alone could change the determinant by a factor exponential in $d$. We also need to allow a large entry in the first position, since that is precisely where an extra axis must be cancelled.

## 2. A norm controlling the determinant

Use
$$
 N(Y)=\inf_{Y=yE+K}
 (|y|+\sqrt d\,\|K\|+|\operatorname{tr}K|),
$$
where $\|\cdot\|$ is operator norm. This is a norm by the triangle inequality and $N(Y)\ge\|Y\|$. The infimum is attained. There is an absolute constant $c$ with
$$
 N(YZ)\le c N(Y)N(Z).
$$
Indeed $E^2=E$, the traces of $EK$ and $KE$ have modulus at most $\|K\|$, and $|\operatorname{tr}(K_1 K_2)|\le d\|K_1\|\|K_2\|$. Expanding the product proves the bound, for example with $c=2$. In particular multiplication on either side by $uI+Y$ costs at most $|u|+2N(Y)$.

Choose a small fixed $r>0$ depending only on $p$. Work on $N(A-A_0),N(B-B_0)\le r$. Each of $A,B,E+C$ is a diagonal matrix with bulk entry $1+O(L/d)$ and one exceptional entry bounded above and bounded away from zero, plus $K$ with $\sqrt d\|K\|+|\operatorname{tr}K|\le r$. The exceptional entry absorbs $y$. For $d$ large compared with fixed $L$ all these matrices are invertible. They and their inverses multiply in the $N$ norm at cost bounded independently of $L,d$. For the inverse, first invert the diagonal matrix and then use the Neumann series and the product bound for $N$, taking $r$ small. The same multiplication bound holds for $C$. Also
$$
 N(A-vI)+N(I-vB)+N(C-vI)=O(1+L).
$$
The constants here and below in bounds declared uniform in $L$ concern sufficiently large $d$ for each fixed $L$.

If the diagonal matrix is $M_0$, the trace of $U=M_0^{-1}K$ is $O(r)$, since $M_0^{-1}$ is a bounded linear combination of $I$ and $E$. Also $\|U\|\le 2r/\sqrt d$. The log determinant series gives
$$
 |\log\det(I+U)-\operatorname{tr}U|\le 2d\|U\|^2
$$
for large $d$. Consequently the determinants of $A$ and $B$ have magnitude at most $c_0 e^{-L}$ with an absolute constant $c_0$, using $(1-L/d)^{d-1},(1+L/d)^{1-d}\to e^{-L}$. For $E+C$ the determinant is bounded with $L$ fixed. All three inverse determinants are bounded for fixed $L$ as well.

## 3. Bounds on the proper minors and their gradients

Denote the matrix of all $j$-minors by $C_j$, put $N_j=\binom dj$, and let $\|\cdot\|_{[q]}$ denote entrywise power norm for $q=2p-2$. We use an orthogonal $R$ for which, uniformly over the parameter balls, each matrix
$$
 Y=AR,\quad R^\top B,\quad (E+C)R
$$
and each of their inverses satisfy
$$
 \sum_{j=1}^{\lfloor d/2\rfloor}(1+j)e^{4rj/\sqrt d}\sqrt{N_j}
   \|C_j(Y)\|_{[q]}^{p-1}=o(1). \tag{2}
$$
Here and in this section all convergence is for fixed $L$.

To see this, the [Haar estimate](plucker-haar.md) bounds the expectation of $\sqrt{N_j}\|C_j(R)\|_{[q]}^{p-1}$ by $(1+j)^{c_p}N_j^{2-p/2}$ in this range. Transposition does not change it. For each of the deterministic factors $A,B,E+C$ the diagonal part $M_0$ contributes an induced power norm at most a constant depending on $L$, since a minor visits the exceptional position at most once. Factor as $M_0(I+U)$ as above. Both absolute row and column sums of $I+U$ are at most $1+2r$, and those of its inverse at most $1+4r$ by the operator bound on the inverse displacement. Thus the corresponding exterior powers have absolute row and column sums at most $(1+4r)^j$, by expanding minors. Interpolation gives the same induced power norm bound and it acts on each column or row in the compound product. This argument also applies with the factors reversed for inverses.

Choose $r$ so that $(1+4r)^{p-1}2^{2-p/2}<1$, also meeting the smallness conditions of Section 2. Since $N_j\ge2^j$ the additional factors $(1+j)e^{4rj/\sqrt d}(1+4r)^{j(p-1)}$ for sufficiently large $d$ leave a summable bound. Each fixed $j$ term goes to zero. Choose $R$ by bounding the weighted sum for $R$ itself by its mean. This gives (2) simultaneously, even when the perturbations depend on $R$.

We detail the gradient estimate because the ordinary operator bound alone does not suffice. For any subset of the $j$-minors let $f$ be the sum of their absolute $p$th powers. Put $G=p^{-1}(\nabla_Y f)^\top$. For $1\le j\le d/2$ write $h_j=e^{4rj/\sqrt d}\sqrt{N_j}\|C_j(Y)\|_{[q]}^{p-1}$. Then
$$
 |f|\le c_L h_j,\quad \sqrt d\|G\|\le c_L\sqrt{j}\,h_j,
 \qquad |\operatorname{tr}(G Q)|\le c_L j h_j \quad(\|Q\|\le1).
 \tag{3}
$$
The constants can depend on $p,L$. Indeed $\|C_j(Y)\|\le c_L e^{4rj/\sqrt d}$ by the same diagonal factorization and the product bound for the singular values of $I+U$ or its inverse. We included this exponential in (2) to account for its possible growth at large $j$.

Pair the signed $(p-1)$st powers of the selected minors with the full compound or its derivative by Frobenius Cauchy–Schwarz. For the trace test the derivative of $C_j(Y)$ in direction $Q$ is $C_j(Y)$ times the exterior infinitesimal action of $Y^{-1}Q$, of operator norm at most $j\|Y^{-1}\|$ by the tensor product rule. Its Frobenius norm is at most $\sqrt{N_j}$ times this bound times $\|C_j(Y)\|$. For the operator test take $Q$ rank one of norm one. The infinitesimal action is exterior multiplication following contraction. Its operator norm is at most $\|Y^{-1}\|$ and its rank at most $\binom{d-1}{j-1}$, the dimension left after contraction. This improves the Frobenius factor to $\sqrt{N_j j/d}$ and proves the middle estimate. Restriction to selected minors only deletes entries in the first factor of the pairing.

For $d/2<j<d$ use the complementary minor formula. The selected sum is $|\det Y|^p f_*(Y^{-1})$ for a corresponding subset at size $d-j$. Its transposed gradient divided by $p$ is
$$
 |\det Y|^p\big(f_*Y^{-1}-Y^{-1}G_*Y^{-1}\big).
$$
By (2)–(3), summing all the proper-size gradients thus gives a scalar $o(1)$ times $Y^{-1}$ plus an error $K$ with $\sqrt d\|K\|+|\operatorname{tr}(KQ)|=o(1)$ uniformly for all contractions $Q$. This trace test is preserved under bounded left and right multiplication by cyclicity. In particular it survives conversion of the gradients to derivatives in the displayed graph variables. In that conversion $Y^{-1}$ becomes $A^{-1}$, $B^{-1}$ or $(E+C)^{-1}$ respectively.

The empty minor contributes one and has zero derivative. For the first two graphs there is also the determinant term with derivative divided by $p$ equal to $|\det Y|^p Y^{-1}$. The third graph excludes it. Divide each derivative sum by its own total, at least one, to get $H_A,H_B,H_C$. It follows that multiplication in the $N$ norm by $H_A,H_B$ costs at most $c_1 e^{-pL}+o(1)$ with $c_1$ independent of $L$, and by $H_C$ costs $o(1)$.

## 4. Closing the equations

Write (1) summed over the three planes as
$$
 [A-A_0+e_1,\ -v(B-B_0)+e_2].
$$
The preceding multiplication bounds give $N(e_1)+N(e_2)\le c_2(1+L)e^{-pL}+o(1)$ for an absolute constant or one depending on $p$. Fix $L$ so the first term is less than $r/2$, and then take $d$ sufficiently large. The map
$$
 (A,B)\longmapsto(A_0-e_1,B_0+e_2/v)
$$
is continuous and sends the compact convex product of the two $N$-balls to itself. Brouwer's theorem gives a solution.

The image of the sum is in $\ker V$, of dimension $d$. Its top left block is $2I-H_A A+B H_B-H_C C$, which is invertible for sufficiently large $L,d$ by the same estimates in operator norm. Thus its rank is exactly $d$. Apply the [cyclic direct sum](power-triple.md) to the three planes, of dimensions $d,d,d+1$. The sum of the new projections has three copies of this rank-$d$ sum on its diagonal and zero off-diagonal blocks. The three resulting planes are distinct by the positions of their $(d+1)$-dimensional factors. This proves the claimed rank and dimensions.

## 5. Checks and limitations

[HaarTriple.lean](HaarTriple.lean) checks the noncommutative block expansion, its cancellation at the fixed point and a scalar product bound for the auxiliary norm. [haar_triple.py](haar_triple.py) independently differentiates all maximal minors and checks the graph formulas and complementary derivatives over the rationals for $d=2,3,4$ at $p=4,6,8$. The small matrices test identities only. They are outside the asymptotic argument. The probabilistic estimates, geometric identification, fixed point and rank conclusion remain hand proofs. No estimate here determines the smallest possible dimension. Priority and independent review remain outstanding.
