# Coordinate power norms can lose the atomic condition

**What goes wrong.** Measure the area of a parallelogram in four dimensions by projecting onto each of the six coordinate planes and taking the $\ell_p$ norm of the six signed areas. At $p=2$ this gives ordinary area. At $p=12$ two different planes can have the **same two-dimensional kernel**. Moving any frame vector in one of those directions has zero first-order effect on area for either plane. An average of their responses has rank two, exactly the rank expected of a single plane. This violates the atomic condition. The area comes from a strictly convex norm, smooth off zero.

This is a counterexample to the numerical suggestion in [De Rosa and Tione, Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26). Their **proved** Theorem 6.1 remains correct. It excludes rank below two. We explain why the same proof works in any ambient dimension for two-planes. See also [Jakimiuk, Kolasiński and Leśniak (JKL), Remark 10.9(d)](https://arxiv.org/pdf/2607.22782v1#page=46). In larger dimension we get failure for **every fixed $p>4$**, once the dimension and codimension are large enough. This is a different area from [Lewis position](lewis.md). The arguments here are hand proofs with selected algebra checked in Lean. Priority is unresolved.

**Prior work.** [De Rosa, Firester and Tsiamis, Remark 2](https://arxiv.org/pdf/2609.20459v2#page=30) already refute the scalar condition above four. Their graphs also imply failure of AC via the calculation in [section 8](power-window.md).

**Update.** The [exact four-dimensional projection window](power-window.md) strengthens the failures below. Every fixed $p>4$ already violates the atomic condition in four dimensions. The higher-dimensional rank-loss results address a stronger failure.

## 1. The test and what it proves

For a full-rank real $n$ by $k$ frame $X$, put
$$
 F(X)=\left(\sum_{|I|=k}|\det X_I|^p\right)^{1/p},\qquad 1<p<\infty .
$$
Here $X_I$ consists of the indicated rows. On changing basis by $A$, area scales by $|\det A|$. For $T=\operatorname{im}X$ write
$$
 L_T=(\nabla_X\log F)^\top,\qquad P_T=XL_T .
$$
The matrix $L_T$ uses the chosen frame. Differentiating changes of basis gives $L_TX=I_k$. Thus $P_T$ is a projection onto $T$, independent of the frame. The variation under $X\mapsto(I+hB)X$ is $\operatorname{tr}(P_TB)$ for log area. In particular a displacement with values in $\ker L_T$ has zero first variation. This is the normalized first variation, up to a global transpose depending on the pairing convention.

The atomic condition AC requires that every probability average of these projections have rank at least $k$ (AC1), with equality only for a point mass. Normalizing the usual first variation by positive area simply reweights the probabilities and scales the average. Two projections with the same kernel have a projection as their average, since they act identically modulo that kernel and kill it. Its rank is $k$. Distinct such planes therefore disprove AC, and consequently SAC and EC by the known implications.

An equivalent test **for a kernel collision** is a failure of strict decrease under the canonical projection. If
$$
 |\det(L_T Y)|F(X)\ \ge\ F(Y)
$$
for a frame $Y$ on another plane, maximize the ratio of the two sides over all planes. Compactness gives a maximizer $S\ne T$ with nonzero determinant, since the ratio at $T$ is one. At a maximizing frame $Z$ the derivatives of the two logarithms agree. Thus $L_S=(L_T Z)^{-1} L_T$, giving the common kernel. Conversely if two kernels agree, the ratios for the two projections comparing the same two planes are reciprocal. This test gives a necessary condition for AC. See also [the general projection argument](strict-support.md).

## 2. Four dimensions and a rational inequality

Use graph frames $X(A)=[I_2\,;\,A]$ (vertical stacking). The minors give
$$
 F(X(A))^p=1+|\det A|^p+\sum_{ij}|A_{ij}|^p .
$$
Write $L_T=[I-HA,\ H]$, so that $H$ is the transpose of the graph gradient of log area. Put
$$
 R=2^{-1/2}\begin{pmatrix}1&-1\\1&1\end{pmatrix},\qquad h=2^{1-p/2}.
$$
At $A=R$ the determinant contributes $R$ to the gradient numerator, the entries contribute $hR$, and the denominator is $2+2h$. Thus $L_T=[I,R^\top]/2$, the Euclidean projection in frame coordinates.

For $A=R\operatorname{diag}(a,a^{-1})$ the area to power $p$ is $2+h(a^p+a^{-p})$. Projecting its graph onto the original one multiplies the original frame area by $(2+a+a^{-1})/4$. Already at $p=12$, $a=11/10$, the strict failure reduces to
$$
 64+(11/10)^{12}+(10/11)^{12}
 <66\left(\frac{2+11/10+10/11}{4}\right)^{12}.
$$
Thus even an area-nonincreasing linear projection onto this plane is impossible. Any such projection would have to be canonical by first variation at equality.

### An explicit second plane with the same kernel

Here is a separate check that avoids maximizing on a Grassmannian. For $A=R\operatorname{diag}(a,b)$ with $a,b>0$ and $ab=1$, the derivative is
$$
 H=\frac{\operatorname{diag}(b+h a^{p-1},a+h b^{p-1})R^\top}{2+h(a^p+b^p)} .
$$
This computes **all four** entries. The kernel is the original one precisely when $H=(I+\operatorname{diag}(a,b))^{-1}R^\top$. Both diagonal equations reduce to
$$
 1-a^{-1}=h(a^{p-1}-a^{-p}).
$$
For $a=e^u>1$ this means $h=\sinh(u/2)/\sinh((2p-1)u/2)$. The right side strictly decreases from $1/(2p-1)$ to zero, since $x\coth x$ is strictly increasing on $x>0$ by $\sinh(2x)>2x$. Hence a distinct plane occurs whenever
$$
 (2p-1)2^{1-p/2}<1 . \tag{1}
$$
In particular at $p=12$ the number $a$ is the unique root above one of $32a^{11}(a-1)-a^{23}+1=0$. It lies between $11/10$ and $6/5$. Both witnesses here have all six minors nonzero. The strict area violation persists for small changes of the area in $C^1$.

### Small powers also fail

Replace the competitor by the rotation through $\pi/4+u$. The projected factor is $(1+\cos u)/2$. The competitor area to power $p$ is
$$
 2+2\left(\cos^p(\pi/4+u)+\sin^p(\pi/4+u)\right)
$$
for small $u$. The first derivatives vanish at zero. The second derivatives of the two log areas are $-1/2$ and $(p-2)h/(1+h)$ respectively. The projection increases area for small nonzero $u$ if
$$
 (3-2p)2^{1-p/2}>1 . \tag{2}
$$
For example this holds at $p=11/10$, since $(4/5)^{20}2^9>1$. Both (1) and (2) give sufficient ranges only. All these counterexamples embed into every $2\le k\le n-2$ by adjoining common coordinate axes and unused rows. Minors omitting a required axis or using an unused row have zero derivative contribution because $p>1$. On the remaining minors differentiation gives the original projection together with identity on the common axes and zero on unused directions.

## 3. What remains true in any ambient dimension

The proof of [De Rosa–Tione, Theorem 6.1](https://arxiv.org/pdf/2011.09922#page=26) extends directly to two-planes in arbitrary dimension. Here are the details and the exact boundary of that inference.

For a simple exterior representative $t$ scaled to $F=1$ write $t_{iK}$ for the signed coefficient with index $i$ placed first, followed by an increasing $(k-1)$-set $K$. Use zero for repetitions. With $J_p(v)=|v|^{p-2}v$ extended by zero, row differentiation gives
$$
 (P_T)_{ij}=\sum_K t_{iK} J_p(t_{jK}).
$$
For an average $\overline P$, put $a_i=\overline P_{ii}$ and $a_{ij}=\mathbb E\sum_{I\supset\{i,j\}}|t_I|^p$. These are single and joint inclusion probabilities for a random coordinate minor drawn with weights $|t_I|^p$. For $i\ne j$ only sets $K$ avoiding both contribute. Hölder over the sets and the plane distribution gives
$$
 |\overline P_{ij}|\le (a_i-a_{ij})^{1/p}(a_j-a_{ij})^{1-1/p}.
$$
The principal two-row determinant is therefore at least
$$
 a_i a_j-(a_i-a_{ij})(a_j-a_{ij})=a_{ij}(a_i+a_j-a_{ij})\ge a_{ij}^2.
$$
Some pair has positive $a_{ij}$ for $k\ge2$ since these sum over pairs to $\binom{k}{2}$. Hence rank is at least two. This proves AC1 for $k=2$. In higher dimensions it gives only a rank-two lower bound. [The rank-drop construction](plucker-rank.md) shows that the distinction is real.

## 4. Every fixed power above four in sufficiently large dimensions

Here is a separate argument giving a projection failure when $k=d$, $n=2d$ and $d$ is sufficiently large, for **each** $p>4$. It does not by itself disprove AC1.

For a $d$ by $d$ orthogonal matrix $R$, let $\eta$ be the sum of the $p$th powers of all absolute minors of sizes $1,\ldots,d-1$. There are choices with $\eta=o(1)$ as $d\to\infty$. To see this take a Haar orthogonal matrix. Write $D$ for one $j$-minor. The standard Gaussian Gram–Schmidt calculation gives
$$
 \mathbb E |D|^{2r}=\prod_{\ell=0}^{r-1}\prod_{i=1}^j
 \frac{i+2\ell}{d-j+i+2\ell} \qquad(r=1,2,3).
$$
Indeed orthogonalize $j$ independent standard Gaussian columns in dimension $d$. Their $j$-volume is independent of the uniform orthonormal frame by rotational invariance, and the volume on projection to the first $j$ coordinates equals this volume times $|D|$. Squared volume is the product of independent chi-squares with degrees $d,d-1,\ldots,d-j+1$, by conditioning on each previous span. The projected Gaussian matrix has the analogous product starting at $j$. Taking the ratio gives the formula.

For $j\le d/2$ each product over $i$ is at most $\binom dj^{-1}\binom{j+2\ell}{2\ell}$. Interpolating moments four and six by Hölder (or using $|D|\le1$ for $p>6$), the expected contribution of size $j$ is at most
$$
 (j+4)^6\binom dj^{-\min((p-4)/2,1)} .
$$
This tends to zero for fixed $j$, with a summable majorant since $\binom dj\ge 2^j$. Complementary minors have equal absolute values by orthogonality. Summing proves the claim.

Use the frame $X(R)=[I_d\,;\,R]$ and again write $L_T=[I-HR,H]$. Then $Z=HR$ has diagonal entries $1/2+O(\eta)$ and off-diagonal entries $O(\eta)$ uniformly. Indeed differentiating along $R\mapsto R(I+uE_{ij})$ replaces one selected column by another. The determinant term contributes $\delta_{ij}$ to the log derivative numerator, the denominator is $2+\eta$, and the intermediate terms contribute at most $\eta$ by Hölder. For a fixed column replacement, nonzero replacement minors among the intermediate terms occur without repetition.

Now let $D_0=\operatorname{diag}(2,1/2,1,\ldots,1)$. The graph of $RD_0$ has area to power $p$ between $2$ and $2+2^p\eta$ since the endpoint minors are unchanged and each intermediate one scales by at most two. The projected area factor is
$$
 \det(I+Z(D_0-I))=(1+Z_{11})(1-Z_{22}/2)+Z_{12}Z_{21}/2\ \longrightarrow\ 9/8.
$$
The ratio of unprojected areas tends to one. This proves strict failure for large enough $d$. The same coordinate embedding gives the result whenever both dimension and codimension are large enough.

## 5. Checks and limits

[Plucker.lean](Plucker.lean) checks the strict rational inequality, existence of the stretch root, both scalar stationarity equations, the graph averaging identity, the two-row determinant estimate after Hölder and the final two-column estimate. The differential geometry, probability, Hölder step and implications between named conditions are hand arguments. [plucker.py](plucker.py) directly differentiates all minors in small examples as a separate check. The full range of powers in dimension four remains undetermined here. For arbitrary strictly polyconvex integrands in codimension two see [the separate quadratic counterexample to JKL 11.8](atomic.md).
