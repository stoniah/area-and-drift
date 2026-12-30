# Why the nine equations for three planes lose one independent constraint

[Minimal example and notation](atomic-three.md) · [Two computations](atomic_fixed.py) · [Perturbation argument](atomic-robust.md)

A four-dimensional anomaly with only three equally weighted planes survives small changes of the quadratic area, even though the usual nine-equation implicit function test **must** fail. The reason is a hidden relation among the three observations. We describe every such quadratic example for three equal weights and two-planes in four dimensions. A small nonquadratic perturbation restores all nine derivatives and gives an open set of failures under general $C^1$ perturbations, still with three equal weights.

## 1. Normal form for any rank-one triple

Let $G$ be positive definite on $\Lambda^2\mathbb R^4$. Take three planes with equally weighted mean normalized first variation of rank one. Write $M_i$ for the coefficient matrices of the first variations, as in [the definition](atomic.md). Work with $P_i=M_i^\top$, the projections onto the planes. Equivalently the first variations act by $L\mapsto\operatorname{tr}(P_i L)$. Thus $P_i$ undergo similarity under a basis change and the rank of the mean is unchanged. The mean has trace two. Thus it is twice a projection onto a line along a complementary three-space $W$. Choose $e_0$ on the line and any basis in $W$. Trace variation is invariant under a simultaneous change of coordinates, including pulling back the exterior metric. The mean of the coefficient matrices of the trace functionals in these coordinates is $\operatorname{diag}(2,0,0,0)$.

Choose representatives $z_i=(x_i,y_i)$ of unit $G$-length, with the six coordinates $01,02,03,23,31,12$. Put $n_i=(p_i,q_i)=G z_i$ in dual coordinates. Write $X,Y,P,Q$ for the three-column matrices of $x_i,y_i,p_i,q_i$, respectively. Here $P$ without subscript is a block of covectors. Since the upper left mean is two, $\sum x_i^\top p_i=6$ and $\sum y_i^\top q_i=-3$. The spatial block and the two shear blocks of the mean give
$$
 PX^\top-YQ^\top=3I,\qquad XQ^\top=QX^\top,\qquad YP^\top=PY^\top .
$$
For the shear equations, each off-block map acts on the exterior coordinates by applying a skew matrix to the opposite triple. All three-by-three skew matrices occur. The spatial block follows from $K_L(x,y)=(Lx,(\operatorname{tr}L-L^\top)y)$ for a spatial endomorphism $L$.

Set
$$
 U=\begin{pmatrix}X&Q\\ Y&P\end{pmatrix},
 \qquad \Omega=\begin{pmatrix}0&I\\ -I&0\end{pmatrix}.
$$
The three relations say $U\Omega U^\top=3\Omega$. Inverting gives $U^\top\Omega U=3\Omega$. Thus $X^\top P-Y^\top Q=3I$. Since $X^\top P+Y^\top Q$ is a positive semidefinite Gram matrix, $X^\top P$ is positive definite. In particular $X$ is invertible.

Now choose the basis of $W$ to be the three $x_i$. This is an ordinary basis change in the original four-space. All displayed relations remain valid with the transformed coordinates, and $X=I$. We have
$$
 Y=Y^\top,\qquad Q=Q^\top,\qquad P=3I+YQ,\qquad YQ=QY.
$$
The first follows from the upper left block of $U^\top\Omega U$. The last follows from symmetry of the Gram matrix $3I+2YQ$. Simplicity gives $Y_{ii}=0$ and unit length gives $(YQ)_{ii}=-1$.

The three numbers $Y_{ij}Q_{ij}$ for $i<j$ must each be $-1/2$, by adding and subtracting the three diagonal equations. Thus $Y$ is invertible, with determinant $2Y_{12}Y_{13}Y_{23}$. The off-diagonal entries of $Q$ coincide with those of $-Y^{-1}$. The difference is diagonal and commutes with $Y$, hence scalar because all off-diagonal entries of $Y$ are nonzero. We obtain the normal form
$$
 \boxed{Z=\binom{I}{Y},\qquad GZ=N=\binom{2I+cY}{-Y^{-1}+cI},\qquad
 Z^\top GZ=I+2cY\succ0.}
$$
The $c$ term is the wedge pairing, vanishing on simple inputs in the quadratic form.

Conversely, take any symmetric hollow $Y$ with all three off-diagonal entries nonzero, any $c$ satisfying the displayed strict inequality, and any symmetric positive definite completion $G$ of $GZ=N$. Such completions exist. In the basis $[Z,\binom{0}{I}]$ the first three columns are prescribed, the upper block is positive definite, and the remaining symmetric lower block can be chosen by the Schur complement. The three columns of $Z$ are simple, of unit length, and the equations for the mean give exactly the claimed rank-one mean. This gives both directions.

## 2. A dimension count with a smooth inverse

The space of pairs consisting of a full positive definite metric and an ordered triple of planes has dimension $21+12=33$. Near any rank-one example the rank condition is the vanishing of the nine entries of the lower Schur complement of the mean in a fixed adapted chart. Nevertheless the incidence set is a smooth manifold of dimension **25**.

Here are local coordinates with their dimensions.

* The line and complementary three-space of the mean give six parameters. Choose a smooth local unit vector on the line using a fixed auxiliary metric.
* Three ordered basis vectors $x_i$ of the complementary space give nine.
* The three off-diagonal entries of $Y$ and the scalar $c$ give four.
* The last symmetric block of the metric in the indicated exterior basis gives six.

All constraints on these parameters are open. Fix signs locally for the three normalized representatives. The forward parameterization is smooth. Its inverse is smooth on the incidence set and extends locally to ambient data. Indeed take the line and complementary space from the separated simple eigenvalue near two and its spectral projection, normalize the plane representatives, then extract the $x_i$, the off-diagonal entries of $Y$ and the last metric block. Recover $c$ from $\operatorname{tr}(Q+Y^{-1})/3$. These operations are smooth near the example, including when evaluated off the incidence set, with the chosen local signs. This supplies a smooth left inverse on a parameter neighborhood. It also recovers every sufficiently near solution by Section 1. Discrete choices of sign introduce no tangent directions.

It follows that the derivative of the nine Schur equations with respect to **all** variables has rank at most eight, because it annihilates this 25-dimensional tangent space. In particular the derivative in the twelve plane variables alone can never have rank nine.

At the example $H_{12}=1,H_{13}=2,H_{23}=3$ of [the three-plane proof](atomic-three.md), the first eight plane columns are independent by the nonzero determinant after adjoining a weight. Thus the plane derivative has rank exactly eight. On the 25-dimensional incidence manifold the differential of projection to the metric variables has kernel of dimension at most $12-8=4$. Hence its rank is 21 and projection is a submersion. **Every nearby positive definite metric still admits a rank-one mean with three equal weights.** No perturbation of weights is needed for this conclusion.

## 3. Restoring transversality for general integrands

Use the original coordinates and $G$ of the last example with $g(z)=G(z,z)$. Consider
$$
 \phi_\varepsilon(z)=\sqrt{g(z)+\varepsilon x_1^2x_2^2/g(z)}
$$
off zero and extend by zero. For sufficiently small positive $\varepsilon$ the Hessian of its square is positive definite off zero, by compactness of the Euclidean unit sphere and homogeneity. Convexity on lines through zero follows directly from even degree-two homogeneity of the square. Its unit ball is therefore strictly convex and the gauge is this norm. All three plane values and first variations stay unchanged because $x$ is proportional to a coordinate vector there. The second derivatives do change.

Use the cyclic charts of [the example](atomic-three.md), flattening the lower block by rows. For the first nine plane variables, the determinant of the Schur derivative is
$$
 \frac{35\varepsilon(31008\varepsilon+611)}{43046721}.
$$
[The code](atomic_fixed.py) calculates it by symbolic differentiation. An independent check interpolates the unperturbed squared frame energies by rational shear differences. Only two entries in this minor change. At the first chart the perturbation contributes $(16/3)\varepsilon$ to the derivative in $x_2$ of the spatial shear $(2,1)$, and at the second it contributes the same amount to the derivative in $x_1$ of shear $(1,2)$. Indeed $g=2$, the nonzero coordinate is four, and the coefficient is $4^3/(3g^2)$. This makes the determinant at most quadratic. Three exact evaluations determine the polynomial.

For any sufficiently small fixed $\varepsilon>0$ the determinant is nonzero. Freezing the last three plane coordinates and applying [the inverse map and Brouwer argument](atomic-robust.md) gives persistence for all sufficiently close positive $C^1$ integrands, with three fixed equal weights. Only the center is asserted to be strictly polyconvex under unrestricted perturbations. This and the preceding submersion are hand proofs with exact arithmetic subclaims. Neither gives failure for every metric or every strictly polyconvex norm.
