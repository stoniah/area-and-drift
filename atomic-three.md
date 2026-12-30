# Three planes suffice, and two cannot suffice

**Claim, with two exact coordinate checks.** For every $2\le k<n$ with $n-k\ge2$ three distinct planes with equal weights suffice to violate [the rank inequality in Definition 4.3(a)](https://arxiv.org/pdf/2607.22782v1#page=10) for a positive definite quadratic area. This is the least possible number of planes, even for general first variation projections of any integrand.

For the lower bound suppose $0<p<1$ and $P,Q$ are projections of rank $k$. If $pP+(1-p)Q$ has rank below $k$, its kernel meets the image of $P$ in a nonzero vector $v$. Then $Qv=-p v/(1-p)$, impossible for an idempotent. Taking transposes preserves rank.

In the notation of [the four-plane example](atomic.md) take an invertible symmetric three-by-three matrix $H$ with zero diagonal and set $C=H^{-1}$. On the six bivector coordinates take
$$
 G(t,t)=|x+Cy|^2+\tfrac19|Cy|^2.
$$
For each of three standard unit vectors $e_i$ in the coordinate three-space use $x=4e_i$ and $y=-3He_i$. Simplicity follows from $H_{ii}=0$. The associated covector has blocks $p=e_i$, $q=(2/3)Ce_i$, and $G(t,t)=2$.

The normalized first variation has top entry $p\cdot x/2=2$ and lower block $(px^\top-yq^\top+(q\cdot y)I)/2$. Summing the numerators gives $4I+2HC-6I=0$. The off-diagonal blocks of the mean vanish as well. A shear replacing a spatial factor by $e_0$ pairs $p$ with a skew matrix applied to $y$, and a shear replacing $e_0$ by a spatial vector pairs $q$ with a skew matrix applied to $x$. Both sums vanish since the sums of $yp^\top$ and $xq^\top$ are symmetric. Thus the mean has rank one. The lifting from [the previous proof](atomic.md) adds $k-2$ dimensions and any extra ambient dimensions may be given orthogonal exterior summands contributing zero.

**Robust variant.** In [the exact SymPy check](atomic_three.py) take $H_{12}=1,H_{13}=2,H_{23}=3$. The twelve plane variables alone give derivative rank eight in the Schur-complement calculation. Allowing one weight to vary, compensating with the third, raises this to nine. In cyclic charts fixing $x_i=4$ and varying the remaining two $x$ and $y$ coordinates, the first two planes and this weight give determinant $455/459165024$. The same Brouwer proof as in [the robust four-plane note](atomic-robust.md) therefore gives stability with three nearby positive weights. The highly symmetric choice with all off-diagonal entries one fails this last test. [Independent shear interpolation](atomic_triple_check.py) checks the mean and determinant. The energy per representative is two because the coordinate vector has unit length. The earlier sign vectors had squared length three. The [normal form and perturbation argument](atomic-normal.md) explains the missing derivative, proves persistence with fixed weights and restores rank nine outside the quadratic class.

[Triple.lean](Triple.lean) checks the two-projection obstruction and three scalar implications for the normal form and the perturbed minor. The geometric translations, the classification and the differential arguments are hand proofs. Priority is unresolved.
