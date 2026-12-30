# Exactly three planes can defeat the rank test for a coordinate power norm

For every fixed $p\ge6$ and all sufficiently large powers of two $d$, take the ordinary $\ell_p$ norm of all coordinate minors of a frame of size $6d$ by $3d+1$. There are **three distinct planes with equal weights** whose average normalized first variation has rank exactly $3d$. A concrete choice is $p=1024$, $d=128$, giving rank 384 instead of 385. The dimension is large. The number of planes is the least possible, even allowing unequal weights, by [the two-projection obstruction](atomic-three.md).

The question about rank in [De Rosa–Tione 6.4](https://arxiv.org/pdf/2011.09922#page=26) concerns a prescribed, highly symmetric norm. [The earlier coordinate counterexample](plucker-rank.md) used symmetry by averaging a large orbit of different planes. Here we use the symmetries fixing each of three planes. They reduce the whole rank computation to two scalar equations. The result is a hand proof, with selected exact checks. Priority remains open.

## 1. Three frames of unequal size

Use the notation and normalized projection $P$ of [the coordinate note](plucker.md). In dimension $2d$ put $W_{ij}=(-1)^{i\cdot j}/\sqrt d$ for binary vectors indexing the two halves. Let zero be the special index. Use the graph of
$$
 A=\operatorname{diag}(c,b,\ldots,b)W
$$
and the graph of $A^{-\top}=\operatorname{diag}(1/c,1/b,\ldots,1/b)W$. For a third plane use the graph of $aW$ enlarged by the bottom coordinate vector at zero. Equivalently set the zero row of $aW$ to zero and include that axis. Here $c,a\ge1$ and $0<b<1$.

We may compute each projection in top coordinates $Wx$ and unchanged bottom coordinates $y$. This is a basis for analyzing the computed maps. The norm is always applied in the **original** coordinates. Simultaneous translation of top indices and sign modulation by the corresponding character on the bottom indices fixes each plane, since $W$ exchanges these operations. They are signed permutations, so the projections commute with them. In the new coordinates their joint character spaces are exactly the pairs $(Wx)_i,y_i$, of dimension two. In particular the projections separate into blocks of size two. Invertible binary linear changes of bottom labels paired with their inverse transpose on top fix the planes as well. They act transitively on nonzero labels so all ordinary blocks coincide.

For one graph of slope $t>0$ in a pair, let $u$ be the probability of including that bottom coordinate in a minor drawn with weights equal to the $p$th powers of the absolute minors. Row scaling shows that the bottom diagonal entry of the normalized projection is $u$. Its image and trace then give the block
$$
 P(t,u)=\begin{pmatrix}1-u&u/t\\ t(1-u)&u\end{pmatrix}.
$$
For the second graph in the same pair the slope is $1/t$ and the probability is $1-u$. Indeed this plane is the orthogonal complement of the first graph reflected in the bottom coordinates. Complementary maximal minors for orthonormal frames have equal absolute values and the weights are basis invariant after normalization. Thus the sum of the two graph blocks has diagonal one and both off-diagonals equal to
$$
 g(t,u)=t(1-u)+u/t.
$$

Write $C(c)=g(c,u_0)$ and $B(c)=g(b,u_1)$ for the special and ordinary values with $b$ fixed. The third plane has identity on the special pair and $P(a,v)$ on the ordinary pairs. Its $v$ depends continuously on $a$. Put $D(a)=g(a,v)$. The determinants of the summed blocks are
$$
 4-C(c)^2,\qquad 2-B(c)^2-B(c)D(a). \tag{1}
$$
Neither block can vanish, by its trace. We want both determinants zero.

## 2. Crossing both targets

Let $\eta$ be the sum of $p$th powers of all absolute proper positive-size minors of $W$. Uniformly for $1\le c\le c_*$ and $1\le a\le a_*$,
$$
 u_i\le (c_* b^{d-1})^p+c_*^p\eta,\qquad
 v\le a_*^{(d-1)p}\eta . \tag{2}
$$
For the first graph the empty minor contributes one and the determinant has magnitude $c b^{d-1}$. All intermediate minors scale by at most $c_*$. For the enlarged graph only minors omitting the special bottom row in the graph matrix enter after expansion in the extra axis. The determinant term disappears. The empty minor contributes one and each other minor scales by at most $a_*^{d-1}$.

[The Walsh minor bound](plucker-rank.md) gives $\eta\to0$ for fixed $p\ge6$. Explicitly use the same sum as in (4) there with $\binom{d}{j}$ replacing $\binom{d-2}{j-1}$ and no $a^p$. Its proof of convergence uses this larger binomial throughout. Set
$$
 c_*=3,\qquad b=1-2/d,\qquad a_*=1+16/d.
$$
The first upper bound in (2) tends to $(3e^{-2})^p<1/8$ and the second tends to zero. For large $d$ both occupancies are below $1/8$. Thus $C(1)=1$ and $C(3)>2$. Choose $c$ with $C(c)=2$ by continuity. Since $b\ge1/2$ and $u_1<1/8$, one has $b\le B(c)<1$. The second target $2/B(c)-B(c)$ lies in $(1,2/b-b]$. We have
$$
 2/b-b=1+(1-b)(1+2/b)\le1+10/d,\qquad
 D(a_*)\ge1+(a_*-1)(1-2v)\ge1+12/d.
$$
Since $D(1)=1$, continuity supplies $a$ reaching the second target. This gives rank exactly $d$ for the sum.

## 3. An explicit finite regime

Take
$$
 d=128,\quad p=1024,\quad
 a_*=56/55,\quad b=509/512,\quad c_*=81/40 .
$$
Each proper nonempty Walsh minor has squared magnitude at most $1/d$, by the complementary Hadamard bound in [the earlier construction](plucker-rank.md). Their squares sum to $2^d-2$ by Cauchy–Binet. Thus $\eta\le2^{128}/128^{511}$. The following integer comparisons suffice:
$$
 a_*^{127}<10,\quad c_*b^{127}<97/100,\quad
 2000(97/100)^{1024}<1,\quad 2000\cdot 10^{1024} 2^{128}<128^{511}.
$$
Both bounds in (2) are below $1/1000$. Then $g(c_*,1/1000)>2$ and $g(a_*,1/1000)>2/b-b$, so the same two crossings hold. The existence proof specifies intervals and equations for the two slopes. It requires no evaluation of an enormous list of minors.

## 4. Equal ranks from cyclic direct sums

Call the planes $T_1,T_2,T_3$. In the orthogonal sum of three copies of the coordinate space take the three cyclic permutations of
$$
 T_1\oplus T_2\oplus T_3.
$$
Each has dimension $3d+1$. Its normalized projection is the direct sum of the corresponding projections. Indeed the norm factors on these frames. A maximal minor selecting the wrong number of rows in a block is zero and contributes zero derivative since $p>1$. In a nonzero minor the first derivative for changes between blocks vanishes by block diagonality. This proves the claimed formula for all ambient deformations. Each of the three coordinate spaces now sees the sum in (1), of rank $d$. Dividing by three preserves rank. All three area multipliers are equal as the planes differ by coordinate permutations.

[PowerTriple.lean](PowerTriple.lean) checks the ordinary determinant, the explicit endpoint estimates, the integer comparisons and the two successive intermediate value arguments given continuous scalar functions with the stated bounds. [power_triple.py](power_triple.py) checks these numerical inequalities with fractions and tests the block formulas by differentiating every maximal minor at $d=4$ using [haar_identity.py](haar_identity.py). The symmetry, estimates for $\eta$ and passage to the direct sum are hand arguments. The minimum ambient dimension and the range of powers below six for this three-plane result remain unresolved here.
