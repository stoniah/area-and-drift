# A rank guarantee independent of the ambient dimension

**Question.** Measure a $k$-dimensional parallelotope by the $\ell_p$ norm of all its coordinate minors. Can an average of its first variation projections have rank below $k$? The answer is yes in some large dimensions for [small powers](small-power.md) and [large powers](haar-triple.md). Here is a positive result in the other direction. **For every fixed plane dimension, or every fixed codimension, an explicit interval around two is safe in all ambient dimensions.**

| Assumption | Guaranteed range of powers for AC1 |
|---|---|
| Two-planes | $1<p<\infty$ |
| Three-planes | $6/5\le p\le6$ |
| Four-planes | $4/3\le p\le4$ |
| Codimension two | $11/10\le p\le11$ |
| Codimension three | $9/7\le p\le9/2$ |

Any one row suffices. These are convenient sufficient intervals. We have no proof of sharpness. AC1 denotes the rank inequality alone. In particular at $p=11/10$ the codimension-two bound is compatible with [failure of the equality condition in dimension four](plucker.md). The two-plane conclusion already follows by the argument of [De Rosa and Tione, Theorem 6.1 and Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26). The other rows and general bounds below are proposed results. Priority is unresolved.

## 1. Two tests for rank loss

Use real coordinates and $1<p<\infty$. Write $m=n-k$, $\theta=|2/p-1|$. Assume $k,m\ge1$. Let $\bar P$ be a probability average of the [normalized first variation projections](plucker.md) for the coordinate power area. Each has trace $k$. A rank below $k$ requires **both**
$$
 1\le\theta^2(k\sqrt{k-1}-k+1),\qquad
 1\le\theta^2 m(\sqrt{m+1}-1). \tag{1}
$$
For $k=1$ the rank bound follows directly from trace. For $k>1$ substitution in (1) gives the table. For example $k=3$ and $\theta\le2/3$ would require $1\le(4/9)(3\sqrt2-2)$, whereas $\sqrt2<17/12$. The bounds have no dependence on the larger of the two dimensions when one is fixed.

The main tool is a test projection onto an arbitrary $r$-dimensional subspace $V$ of $\mathbb R^n$. Put $b=\min(k,r)$ and $B=k\sqrt r$. We construct a projection $L$ onto $V$ such that, for **every** $k$-plane $T$,
$$
 \operatorname{tr}(L P_T)\le b+\theta^2(B-b). \tag{2}
$$
Section 4 gives a second bound which improves the asymptotic dependence on dimension near two.

Given (2), suppose $\bar P$ has rank below $k$. Choose $V$ of dimension $k-1$ containing its image. Then $L\bar P=\bar P$, so $k\le k-1+\theta^2(k\sqrt{k-1}-k+1)$. For the other test, take $V$ of dimension $m+1$ in the kernel of $\bar P^\top$. Passing to orthogonal complements sends $P_T$ to $I-P_T^\top$ for the **same** power on $m$-planes. To see this, the Hodge star is a signed permutation of coordinates and sends an ambient action $G$ to $\det(G)G^{-\top}$ in the complementary exterior representation. Differentiate the log area at the identity. Thus $(I-\bar P^\top)L=L$ and cyclicity of trace together with (2) at plane dimension $m$ gives the second inequality of (1). The argument tests the same averaging probabilities on the complementary planes. It never asserts that complementing a projection preserves the rank of an average.

The same reasoning bounds deeper failures. For rank $r=k-h<k$ one may use the actual image and the full transpose kernel. This gives
$$
 h\le\theta^2(k\sqrt r-r),\qquad
 h\le\theta^2 m(\sqrt{m+h}-1).
$$

## 2. Interpolating a projection and a volume derivative

Take a frame for $V$ in [Lewis position](lewis.md) in the ambient $\ell_p$ norm. Its rows have the form $c_i^{1/p}e_i^\top$ with $c_i\ge0$, $|e_i|=1$,
$$
 \sum_i c_i e_i e_i^\top=I_r,\qquad \sum_i c_i=r .
$$
Here $e_i$ denote unit directions in $\mathbb R^r$, which can be arbitrary on zero rows. The frame exists by maximizing log determinant minus the sum of row norms to power $p$ divided by $p$ over positive changes of basis, as detailed in the linked proof. This normalization is classical, see also [Cohen and Peng, Sections 2–4](https://arxiv.org/pdf/1412.0588#page=6). We use it only to choose a test projection. The area on $T$ remains the ordinary coordinate power norm.

For a real signed array $a$, use $a^{[z]}=\operatorname{sgn}(a)|a|^z$ entrywise, with every power of a zero coordinate set to zero here, including at the endpoints. Consider the matrices
$$
 L(s)_{ij}=c_i^s c_j^{1-s}\langle e_i,e_j\rangle,\qquad
 P(s)_{ij}=\sum_K t_{iK}^{[ps]}t_{jK}^{[p(1-s)]}.
$$
The $t_I$ are coordinates of a simple $k$-vector for $T$ normalized by $\sum_I|t_I|^p=1$. The sum is over increasing $(k-1)$-sets. Placing $i$ first gives the alternating sign, and repeats give zero. At $s=1/p$ the first matrix is a projection onto $V$ by the frame identity. The second is $P_T$ by differentiating a row replacement. Both matrices transpose under $s\mapsto1-s$. Consequently $F(s)=\operatorname{tr}(L(s)P(s))$ is symmetric about $1/2$.

At $s=1/2$ the first matrix is an orthogonal projection. The second is a positive semidefinite contraction of trace $k$, even though the transformed exterior vector need not be simple. In fact for **any** unit exterior vector $u$ the matrix $\sum_K u_{iK}\overline{u_{jK}}$ has those properties. The quadratic form in a unit direction is the squared norm of contraction by that direction. In orthonormal coordinates beginning with the given direction, this is the sum of squared coordinates over subsets containing the first index. It lies between zero and one. Summation over the directions counts every coordinate $k$ times. This familiar one-particle density bound is the reason no ambient dimension enters. It gives $0\le F(1/2)\le b$.

At $s=1$ bound the sum of **absolute values of all individual terms** of the trace. It is at most
$$
 \sum_{j,K}|t_{jK}|^p \sum_i c_i |\langle e_i,e_j\rangle|
 \ \le\ \sum_{j,K}|t_{jK}|^p\sqrt r=k\sqrt r.
$$
Indeed the inner sum of weighted squares is one. Terms with a zero factor may be discarded, so the convention at zero causes no difficulty. Symmetry gives the same bound at $s=0$.

## 3. The elementary estimate

Pair terms by exchanging $i,j$ and put $s=(1+z)/2$. The trace becomes a finite sum
$$
 F((1+z)/2)=\sum_\ell a_\ell\cosh(z x_\ell),
 \qquad x_\ell\in\mathbb R,\quad a_\ell\in\mathbb R.
$$
Each nonzero term has the form of a signed constant times a positive exponential. Its paired term has opposite exponent and the same coefficient. The endpoint bound therefore gives $\sum |a_\ell|\cosh x_\ell\le B$ and the middle bound gives $\sum a_\ell\le b$.

For $0\le\theta\le1$,
$$
 0\le\cosh(\theta x)-1\le\theta^2(\cosh x-1),
$$
by the power series or convexity of $\sinh$ on the positive half-line. Thus
$$
 \begin{aligned}
 F((1+\theta)/2)&\le\sum a_\ell+\theta^2\sum |a_\ell|(\cosh x_\ell-1)\\
 &\le(1-\theta^2)\sum a_\ell+\theta^2 B
 \le (1-\theta^2)b+\theta^2 B .
 \end{aligned}
$$
By symmetry this proves (2). In particular all rows of the table use only real-variable inequalities.

## 4. A logarithmic improvement for large dimensions

The same projection satisfies
$$
 \operatorname{tr}(L P_T)\le
 b\cosh^2\!\left(\theta\,\operatorname{arsinh}\sqrt{B/b}\right). \tag{3}
$$
For $r=k-1$ this gives a sufficient neighborhood in $\theta$ of order $1/(\sqrt k\log k)$ for large $k$, compared with $k^{-3/4}$ from (1). Explicitly it suffices that
$$
 \theta\operatorname{arsinh}\sqrt{k/\sqrt{k-1}}<
 \operatorname{arsinh}(1/\sqrt{k-1}).
$$
For codimension $m$ replace the inner ratio $k/\sqrt{k-1}$ by $\sqrt{m+1}$ and replace $k-1$ on the right by $m$.

For a proof let $G(z)=F((1+z)/2)$. This is an entire finite exponential sum bounded on the strip $0\le\operatorname{Re}z\le1$. On the imaginary boundary the two matrices are again an orthogonal projection and a positive contraction of trace $k$. The coefficients have acquired phases but the two powers are complex conjugates. The exterior vector is still alternating and has squared norm one. Thus $G$ is **real in $[0,b]$** on this boundary. On the other boundary the same absolute sum estimate gives $|G|\le B$.

Apply Hadamard's three-lines theorem to $T_j(2G/b-1)$ for the Chebyshev polynomial of degree $j$. Its modulus on the first boundary is at most one. For a complex argument $w$ the polynomial has modulus at most $\exp(j u)$ where $\cosh u=(|w-1|+|w+1|)/2$. Indeed take $w=(\zeta+\zeta^{-1})/2$, $|\zeta|\ge1$, and $u=\log|\zeta|$. Then $T_j(w)=(\zeta^j+\zeta^{-j})/2$, and the distance sum formula follows by factoring $(\zeta\pm1)^2$. On the second boundary we can take $u=\operatorname{arcosh}(1+2B/b)$. Therefore, if $G(\theta)>b$,
$$
 \cosh\!\left(j\operatorname{arcosh}(2G(\theta)/b-1)\right)
 \le\exp\!\left(j\theta\operatorname{arcosh}(1+2B/b)\right).
$$
Take logs, divide by $j$ and let $j$ grow. The double-angle formulas yield (3). When $G(\theta)\le b$ the bound already holds.

## 5. Checks and scope

[RankWindow.lean](RankWindow.lean) checks the hyperbolic inequality by differentiation, the signed finite-sum step and four endpoint comparisons. The use of exterior contraction, Lewis position, the trace tests and complex interpolation are hand proofs. Run [rank_window.py](rank_window.py) with Python 3.11 and NumPy 2.2.5. It checks 198 small cases including the complement identity, the complex phases on the middle line and both real bounds. Those tests are diagnostic. They do not prove the inequalities.

The estimates do not show AC1 for all dimensions at any fixed $p\ne2$. The exact safe intervals and the equality condition remain open here.
