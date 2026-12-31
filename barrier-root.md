# Reducing a random spectral threshold to two ordinary integrals

The [projection threshold](barrier-spike.md) for a tilt concentrated in one direction was expressed as a zero $d_*$ of the expected minimum of an infinite random quadratic form. The numerical simulations suggested a value close to $1/2$. We can now **exclude** that value by the certified bounds
$$
 .48<d_*<.49 .
$$
Numerical quadrature gives $d_*\approx .48713325$, hence a leading factor $2\sqrt{d_*}\approx1.3959$ in the Frobenius radius. Only the displayed interval is certified here. The underlying result is a two-dimensional distribution formula for the real Wishart hard edge, the small end of a covariance spectrum. This may also be useful for other questions about subtracting one or two directions from a nearly singular matrix.

This is a computer-assisted hand proof. The distributional reduction uses exact integrals and does not depend on numerical estimates. The inequality for the root uses integer enclosures in [barrier_root.py](barrier_root.py). The background and unresolved priority are discussed below.

## 1. Random matrix statement

Let $A$ be a $(k+r)$ by $k$ matrix of independent standard real Gaussians, with $r\ge0$ a fixed integer. Put $B=kA^\top A$, take a separate $k$ by two matrix $V$ of independent standard normals, and set
$$
 R_k(t)=V^\top(B+tI)^{-1}V,\qquad t\ge0 .
$$
For each fixed $t$ the limiting law of this two by two matrix is as follows. Draw
$$
 R=(H^\top H)^{-1},\quad H\text{ standard Gaussian of size }(2+r)\times2 .
$$
Reweight its law by
$$
 W_t(R)=e^{-t\,\operatorname{tr}R/2}
 \sum_{l\ge0}\frac{r!\,t^l}{(l+r)!\,l!}
 \big(1+l\operatorname{tr}R + l(l-1)\det R\big) . \tag{1}
$$
This density integrates to one. The assertion is for one value of $t$ at a time.

For $r=0$ this gives both sides of the limiting distribution of
$$
 Y_k(D)=\lambda_{\min}(B-VDV^\top)
$$
for any fixed positive semidefinite two by two matrix $D$. Denote its limit in law by $Y(D)$. With $Z$ a chi-square variable of one degree of freedom, for $t\ge0$ we have
$$
 \Pr(Y(D)>t)=e^{-(t+\operatorname{tr}D)/2}
  \mathbb E\left[\frac{e^{-t/(2Z)}}{\sqrt{\det(I+D/Z)}}\right], \tag{2}
$$
$$
 \Pr(Y(D)<-t)=\mathbb E\left[W_t(R)
        \mathbf1_{\{\lambda_{\max}(D^{1/2}R D^{1/2})>1\}}\right]. \tag{3}
$$
At $D=\operatorname{diag}(0,d)$ this is precisely the $L(d)$ of the [two-constant theorem](barrier-spike.md). Formula (2) also works for any fixed number of columns with the corresponding size of $D$.

## 2. Why using two columns helps

Given $A$, introduce $U=(B+tI)^{-1/2}V$. Its two columns are centered normal vectors of precision $B+tI$. The density of $U$ is proportional to
$$
 \det(B+tI)\,\exp\big(-\operatorname{tr}(U^\top B U)/2-t\operatorname{tr}(U^\top U)/2\big).
$$
Two columns give a first power of the determinant, so we can average it by minors. Write $R=U^\top U$ temporarily. At fixed $U$, tilting the law of $A$ by the first exponential gives independent rows with covariance $C=(I+kUU^\top)^{-1}$. The normalization of that tilt is independent of $t$. Hence the ratio of the densities of $U$ at $t$ and at zero is $e^{-t\operatorname{tr}R/2}$ times the ratio of the two expected determinants under this row covariance.

In a diagonalizing basis of $C$, a principal minor of size $j$ of $B$ has expected determinant $k^j (k+r)!/(k+r-j)!$ times the product of the selected variances. Indeed Cauchy–Binet selects $j$ rows and the expected squared determinant of a standard square Gaussian of size $j$ is $j!$ by the permutation expansion. Thus the exact ratio of expected determinants is
$$
 \sum_{l=0}^k \frac{r!}{(r+l)!}\left(\frac tk\right)^l e_l(C^{-1}),
$$
where $e_l$ is the elementary symmetric polynomial of the eigenvalues. We used $e_{k-l}(C)=\det C\, e_l(C^{-1})$. Expanding
$$
 \det(I+sC^{-1})=(1+s)^k\det\big(I_2+ksR/(1+s)\big)
$$
gives
$$
 e_l(C^{-1})=
 {k\choose l}+k{k-1\choose l-1}\operatorname{tr}R+
 k^2{k-2\choose l-2}\det R .
$$
We take $k\ge2$ and use zero for out-of-range binomial coefficients. Each term after dividing by $k^l$ is bounded above by its limit, respectively $1/l!$, $l\operatorname{tr}R/l!$, and $l(l-1)\det R/l!$. This proves locally uniform convergence of the density ratio to (1). For $t>0$ the exponential dominates the degree-two polynomial in the trace, so the ratios are bounded uniformly in $k,R$ for that fixed $t$. For $t=0$ the ratio is one. The ratio depends only on the Gram matrix and hence also reweights its law.

At zero the law of $R_k(0)$ converges to that of $(H^\top H)^{-1}$. To check, write $V=Q(V^\top V)^{1/2}$ with $Q$ an orthonormal two-frame. Conditional on $V$, rotate $Q$ to the first two coordinate vectors. The leading two by two block of $(A^\top A)^{-1}$ is the inverse Gram matrix of the first two columns of $A$ after projecting off the remaining $k-2$ columns, by the Schur complement. The remaining ambient dimension is $r+2$, giving exactly the asserted inverse Gram law before congruence by $(V^\top V/k)^{1/2}\to I$. Bounded reweighting now proves (1), including normalization. The same proof at zero applies to a single column.

## 3. Negative and positive thresholds

For (3), conjugate $B+tI-VDV^\top$ by $(B+tI)^{-1/2}$ and use equality of the nonzero spectra of a product and the reversed product. A negative direction exists exactly when the test in (3) holds with $R_k(t)$. The equality boundary has probability zero under (1), since it lies on a proper determinant zero set and the inverse Gram law has a density.

For (2), take $r=0$. The ordinary real square Wishart density of $B$ on positive definite matrices is proportional to
$$
 (\det B)^{-1/2}e^{-\operatorname{tr}B/(2k)} .
$$
For example, write $A$ as an orthogonal matrix times an upper triangular $T$ with positive diagonal. By successive independent Gaussian columns and projection onto the previously generated span, the entries above the diagonal are independent standard normals and $T_{ii}$ are independent chi variables of degrees $k-i+1$, independent of those normals. The Jacobian of $T\mapsto T^\top T$ is $2^k\prod_i T_{ii}^{k+1-i}$. For each successive column $i$, holding preceding columns fixed, the triangular Jacobian block has diagonal $T_{11},\ldots,T_{i-1,i-1},2T_{ii}$. Dividing the density of $T$ by this Jacobian leaves the factor $\prod_i T_{ii}^{-1}$ times the trace exponential. Scaling by $k$ gives the stated density.

Condition on $V$ and translate $B$ by the positive shift $S=tI+VDV^\top$, so the event of interest becomes positivity of the translated variable. The trace factor gives $e^{-\operatorname{tr} S/(2k)}$. The remaining integral relative to its unshifted value equals
$$
 \mathbb E_{B'} \sqrt{\frac{\det B'}{\det(B'+S)}}
 =\mathbb E_{B',x}e^{-x^\top S x/2},
$$
where $B'$ has the original law, independent of $V$, and $x$ conditional on $B'$ is centered Gaussian with covariance $(B')^{-1}$. This follows by an ordinary Gaussian integral. The scalar version of the zero-parameter calculation in section 2 gives $\|x\|^2\Rightarrow1/Z$. Also $\operatorname{tr}S/k\to t+\operatorname{tr}D$ in probability. We can replace its exponential by the limiting constant in expectation by boundedness. Conditional on $x$, the vector $V^\top x$ has covariance $\|x\|^2 I$ and is Gaussian, giving (2) by another Gaussian integration. This step uses no restriction to two columns.

For completeness the limiting law exists independently of these formulas. Use the $\ell^1$ convergence of the Gaussian reciprocal eigenvalues in [section 2 of the preceding note](barrier-spike.md). In the eigenbasis of $B$ the two columns are again independent standard Gaussians. At fixed $t$ below the smallest limiting eigenvalue, the matrix $V^\top(B-tI)^{-1}V$ converges in law on that event to the sum of the independent Gaussian outer products weighted by $(\Lambda_i-t)^{-1}$. Indeed couple the eigenvalues to converge almost surely, share the Gaussian rows and bound differences by conditional first moments. Apply the same rank test as for (3). Above the smallest eigenvalue the shifted matrix already has a negative direction. For $D\ne0$ the limiting test matrix on the range of $D$ has a density there by conditioning on all but two Gaussian rows. Its norm increases continuously from zero to infinity as $t$ increases from $-\infty$ to $\Lambda_1$, with strict increase on that range almost surely. Thus its crossing gives the limit, agreeing with the earlier one-column formula in the rank-one case. For zero $D$ use the unperturbed limit. The limit has no atom at zero by the test at zero. This also explains why the two survival formulas agree there.

## 4. Integrating out the infinite spectrum

Take $D=\operatorname{diag}(0,d)$ and write $G(d)=\mathbb E Y(D)$. Integrate (2) in $t$, and in the density of $Z$ shift the integration variable from $z$ to $z+d$. This gives
$$
 G_+(d)=\mathbb E(Y(D))_+
   = 2\,\mathbb E\left[\frac{(Z-d)_+}{1+(Z-d)_+}\right].
$$
For the negative part, put $a=\operatorname{tr}R/2$ and $b=\det R$. Integrate (3) by Tonelli. The integral of $W_t(R)$ for $r=0$ is
$$
 \frac{e^{1/a}}a\left(3+\frac b{a^2}\right).
$$
Indeed the $l$-th term after integrating has the factor $1/(a^{l+1}l!)$. The three polynomial terms then give the exponential series, its first factorial moment and its second factorial moment. The additional indicator is $dR_{22}>1$.

Write
$$
 R^{-1}=\frac{s}{2}
 \begin{pmatrix}1+x\cos\theta & x\sin\theta\\
                 x\sin\theta & 1-x\cos\theta\end{pmatrix}.
$$
The three independent variables have densities $s e^{-s/2}/4$ on $(0,\infty)$, $x/\sqrt{1-x^2}$ on $(0,1)$, and uniform on $[0,2\pi]$. This follows by inserting the determinant $s^2(1-x^2)/4$ and the Jacobian $s^2x/4$ in the two by two Wishart density. Now $1/a=s(1-x^2)/2$, $b/a^2=1-x^2$, and the indicator becomes $s<2d(1+x\cos\theta)/(1-x^2)$. Integration in $s$ gives
$$
 G_-(d)=\mathbb E(-Y(D))_+
 =\int_0^1\frac{2\sqrt{1-x^2}(4-x^2)}{x^5}
  \left[\frac1\pi\int_0^\pi
  P_3\left(\frac{d x^2(1+x\cos\theta)}{1-x^2}\right)d\theta\right]dx ,
$$
$$
 P_3(z)=1-e^{-z}(1+z+z^2/2).
$$
Here $P_3(z)=\int_0^z t^2 e^{-t}\,dt/2\le\min(1,z^3/6)$, so the integral is finite at both ends. In particular $G=G_+-G_-$. We have passed from the limiting distribution directly to the expectation. This calculation needs no interchange of an unbounded statistic and convergence in law.

## 5. A certificate with no numerical integration library

Run **python3 -S -W error -B barrier_root.py**. The [script](barrier_root.py) gives
$$
 G(.48)\ge .009097,\qquad G(.49)\le -.001083 .
$$
By [strict decrease and continuity](barrier-spike.md) this proves the interval claimed above.

For the positive term use the unnormalized half-Gaussian in the variable $\sqrt Z$ on $[0,8]$ with mesh $1/4096$. Bound the decreasing density and the increasing fraction separately, including the normalization integral. The omitted density tail is at most $e^{-32}/8$ by integrating $x e^{-x^2/2}/8$.

For the negative term use 1024 equal subintervals of $[1/20,1]$ and 512 equal angular cells. The argument of $P_3$ increases in $x$ and decreases in $\theta$. For the former check the extremes $\cos\theta=\pm1$ since the derivative is affine in the cosine, giving the increasing functions $d x^2/(1\mp x)$. Thus each rectangle has rigorous endpoint bounds on $P_3$. Use one for the upper endpoint at $x=1$. The prefactor integrates exactly by differencing $2(1-x^2)^{3/2}/x^4$, whose derivative is its negative. On $0<x<1/20$ the cubic bound gives an upper integral of $2d^3(1/20)^2/[3(19/20)^3]$.

All bounds use integer floors and ceilings at scale $10^{31}$. The cosine table uses half angles and integer square roots. At exponential arguments above 64 use monotonicity of $P_3$. Up to 64, bracket $e^{-u}$ by $1-u$ and $1-u+u^2/2$ at the argument divided by $2^{31}$, then square 31 times with directed rounding.

For a separate floating-point check run **python3 -W error -B barrier_root.py --float** with NumPy 2.2.5 and SciPy 1.15.3. After $x=\sin v$, Gauss–Legendre orders 128, 256 and 512 all gave $d_*\approx .48713325178$ and $G(1/2)\approx-.02377298$. The extra digits are estimates.

For independent simulations run **python3 -W error -B two_probe_check.py** with NumPy 2.2.5. The [script](two_probe_check.py) uses seed 625310 and 40000 samples per setting. It compares three statistics from direct shifted inverses with the finite reweighting at four matrix sizes and offsets. These include the crossing test with two unequal nonzero entries in $D$. It also checks the normalization of (1) at nine settings, using 48 terms. This diagnostic is separate from the integer computation.

## 6. Background and scope

The real Gaussian small-eigenvalue input comes from [Ramírez and Rider](https://arxiv.org/pdf/0803.2043#page=4). The Schur complement at zero and the determinant and Gaussian integral identities are standard. [Fyodorov and Ossipov](https://arxiv.org/pdf/cond-mat/0310149#page=1) study a related resolvent observable in the complex chiral unitary model. [Fyodorov and Nock](https://arxiv.org/abs/1410.5645) analyze half-integer determinant ratios for the Gaussian orthogonal ensemble. The [spiked covariance problem](https://arxiv.org/abs/1506.04988) varies the population covariance. Our random perturbation is an additive subtraction at the real hard edge. The two-column reweighting, signed-mean formula and projection application are proposed derivations. Their historical priority remains unverified.

[EdgeRoot.lean](EdgeRoot.lean) checks seven selected implications. They include the exponential bracket and powering, monotonicity of the gamma factor and its angular argument in $x$, two determinant identities, and the final implication from strict decrease and endpoint signs. The probability laws, integration steps and Python enclosures are outside Lean.
