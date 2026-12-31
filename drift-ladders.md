# Exactly any prescribed finite number of jump lengths

**Proposed theorem.** Every integer $n\ge2$ occurs as the number of distinct lengths in a **unique optimal jump law**, at infinitely many caps approaching one half. The lengths form an arithmetic progression. For fixed $n$, the conclusions below apply for sufficiently large integer labels. The proof gives no explicit starting label.

The [odd](drift-resonance.md) and [even](drift-even.md) cases use two and three lengths. To get arbitrarily many, equalize a finite collection of peaks in the Fourier test. Then give each peak two roles in a supporting inequality by using two frequencies with the same phases on the proposed lattice. The crucial sign and interpolation facts come from a quartic polynomial expressed in the variable $\sin^2(\pi u/2)$.

## 1. Precise statement and recipe

As before, $C(M)$ denotes the maximum of $\int (2x-x^2)\,d\sigma$ over positive measures of mass at most $M$ with
$$
 |z(t)|=\left|\int(1-e^{-itx})\,d\sigma\right|\le1\qquad (t\in\mathbb R).
$$
It is the [best rotation efficiency](drift-global.md) with the diagonal cap $M$. The ratio in the network problem is a supremum at vanishing rotation, distinct from attainment of this measure optimum.

Fix $q\ge2$ and $0<p<q$ relatively prime to $q$. Put
$$
 \xi=2p/q,\quad T=(2J+1)q+2p,\quad h=q/T,\quad
 m=\lfloor q/2\rfloor,\quad u_j=1-2j/q\quad (0\le j\le m).
$$
For all sufficiently large integers $J$, a cap $M_h=1/2+\pi^2h^2/8+O_q(h^4)$ admits a unique optimizer, supported at **all** $q+1$ points
$$
 1-h,\ 1-h+2/T,\ \ldots,\ 1+h .
$$
Let $V$ take values $u_0,\ldots,u_m$ with probabilities $w_0,\ldots,w_m$. Given $V$, take $X=1\pm hV$ with respective probabilities $(1\mp hV)/2$. Coincident lengths at $V=0$ count once. The optimizer is $M_h$ times this probability law, and
$$
 C(M_h)=M_h(1-h^2\mathbb E V^2).
$$
We characterize the weights and cap by a nonsingular finite system. For $n=2$ use the odd family instead. For $n\ge3$ take $q=n-1$ and for instance $p=1$.

## 2. Equalizing the peaks

Write
$$
 Z(t)=\mathbb E(1-e^{-itX})=1-e^{-it}(A(t)+iB(t)),\quad
 A(t)=\mathbb E\cos(hVt),\quad B(t)=\mathbb E[hV\sin(hVt)] .
$$
The period $\pi T$ follows from the integer parity of the labels. For $1\le k\le q-1$, take the nearest integer $l_k$ to $k/h$ with $l_k+k$ odd. This is unique since $k\xi$ is not even. Put $\delta_k=l_k-k/h$, independent of $J$. Set $l_0=1$, $\delta_0=1$. Then
$$
 \delta_k^2=1-b(k\xi),\qquad b(x)=d(x)(2-d(x)),\quad d(x)=\operatorname{dist}(x,2\mathbb Z).
$$

Write $w_j=h^2 c_j$ for $j>0$, $w_0=1-\sum_{j>0}w_j$. Near each $l_k\pi$ solve
$$
 \sin t_k=B(t_k),\qquad t_k=l_k\pi+e_k,\qquad
 D_k=(-1)^k(A(t_k)-\cos t_k).
$$
Here $e_k=O(h^2)$ and is analytic in $h,c$ near $h=0$ and bounded fixed $c$, by the implicit function theorem. Indeed use $h t_k=k\pi+h(\delta_k\pi+e_k)$ and $\sin t_k=(-1)^{k+1}\sin e_k$ throughout, so the implicit derivative at zero is $\pm1$. The branch of $D_k$ is positive, $|Z(t_k)|=D_k$ and its direction is $(-1)^{k+1}e^{-it_k}$. The expansion is
$$
 D_k=2-h^2\left[\frac{\pi^2}{2}\delta_k^2+
 \sum_{j=1}^m c_j(1-\cos(2\pi kj/q))\right]+O_q(h^3).
$$
For $k=0$ the error is $O_q(h^4)$. Solve $D_k=D_0$ for $1\le k\le m$, after division of each difference by $h^2$. The limiting equations are
$$
 \sum_{j=1}^m c_j(1-\cos(2\pi kj/q))=\tfrac{\pi^2}{2} b(k\xi). \tag{1}
$$
This matrix is invertible. A homogeneous solution would give a cosine polynomial with frequencies up to $m$ vanishing on all $q$ grid points by symmetry, including zero. Discrete Fourier orthogonality makes all the coefficients zero, including the unpaired frequency at $q/2$ for even $q$.

The limiting solution is strictly positive in every coordinate. Indeed
$b(x)=4\sum_{n\ge1}(1-\cos(n\pi x))/(\pi^2 n^2)$ by the periodic quadratic Fourier series. Thus $c_j$ at zero is the sum of $2/n^2$ over positive integers $n$ such that $np\equiv\pm j\bmod q$, counting each integer once. In particular every class occurs. The implicit function theorem gives positive weights for all sufficiently small $h$ in our sequence, uniquely near these leading coefficients. By symmetry $t_{q-k}=\pi T-t_k$ for $k\ne0$, so all $D_k$ are equal. Define $M_h=1/D_0$.

## 3. Checking every real frequency

The derivative factors as
$$
 (|Z|^2)'=2\mathbb E[(1-h^2V^2)\cos(hVt)]\,(\sin t-B(t)).
$$
Indeed $A'=-B$, so differentiating $1+A^2+B^2-2A\cos t-2B\sin t$ leaves $2(A-B')(\sin t-B)$. At a global maximum, $|Z|\ge D_0=2-O(h^2)$. Since $|B|\le h$ and $A=\cos(ht)+O(h^2)$, one has $ht=k\pi+O(h)$. Reduce by periods to $0\le k<q$. The first factor in the derivative is bounded away from zero there, so $\sin t=B(t)=O(h^2)$ since $\sin(ht)=O(h)$ on the dominant term. Thus $t=l\pi+O(h^2)$ for some integer $l$ with $l+k$ odd, $l-k/h=O(1)$. The preceding expansion of the modulus applies with $\delta_k$ replaced by $l-k/h$. Except for the chosen nearest integer, or its tie at $k=0$, the square of this offset is strictly larger by a fixed gap for fixed $q$. Only finitely many offsets are in the bounded range. Hence a global peak must be one of the chosen solutions or the reflection at zero. This proves feasibility and identifies every active class.

## 4. A supporting inequality at the proposed lengths

Put $y=x-1$ and $u=y/h$, now a real variable of either sign. Project each disk at $t_k$ onto the active direction. Its integrand is
$$
 L_k(y)=(-1)^k(\cos(t_k y)-\cos t_k).
$$
Seek positive coefficients $\lambda_0,\ldots,\lambda_{q-1}$ such that
$$
 F_h(u)=h^2(u^2-1)+
 \sum_{k=0}^{q-1}\lambda_k(-1)^k
 [\cos(t_k h u)-\cos(t_k h)]\ \ge0. \tag{2}
$$
We want equality precisely at $u=\pm u_j$. Write
$$
 \lambda_0=\lambda_*+h^2\Lambda,\quad
 \lambda_*=\frac{2h}{t_0\sin(t_0 h)},\qquad
 \lambda_k=h^4\beta_k\quad (1\le k<q).
$$
On every bounded interval, $F_h/h^4$ and its first two derivatives converge for fixed parameters to
$$
 G(u)=\frac{\pi^2}{12}(u^2-1)^2-\frac{\pi^2}{2}\Lambda(u^2-1)
 -\sum_{k=1}^{q-1}\beta_k[1-\cos(k\pi(1-u))]. \tag{3}
$$
This follows by expansion of the first cosine about $y^2=h^2$, where its weighted derivative cancels the linear term in $y^2$. The others have $h t_k\to k\pi$.

Impose $F_h'(1)=0$, then value zero at the other nonnegative nodes $u_j$ and derivative zero at each interior node $0<u_j<1$. The value at one is automatic and so is the derivative at zero. There are exactly $q$ linear equations for $q$ unknown parameters. In the limit $G'(1)=0$ fixes $\Lambda=0$. The remaining equations are interpolation of the quartic by the cosine sum in (3). In
$$
 v=\sin^2(\pi u/2)
$$
this sum spans all polynomials of degree at most $q-1$ vanishing at $v=1$, by the Chebyshev basis. The interior nodes have multiplicity two, $v=1$ has multiplicity one, and $v=0$ has multiplicity one when present. There are $q$ nodes with multiplicities. Interpolation is unique since a polynomial of degree at most $q-1$ with these zeros vanishes identically. Thus the finite systems are nonsingular for sufficiently small $h$ and their solutions converge to the unique limiting coefficients.

## 5. All limiting weights in the dual are strictly positive

The elementary quartic Fourier series on $0\le u\le1$ is
$$
 \frac{\pi^2}{12}(1-u^2)^2=
 \frac4{\pi^2}\sum_{n\ge1}\frac{1-\cos(n\pi(1-u))}{n^4}. \tag{4}
$$
This follows by integration by parts on the period, or [the Bernoulli formula](https://dlmf.nist.gov/24.8). Its first derivative converges absolutely. Frequencies divisible by $q$ contribute zero value and derivative at every node. Group the remaining terms by residues $\pm k$ modulo $q$, $0<k<q/2$. Express them with signed index $n=k+lq$, $l\in\mathbb Z$. Set
$$
 S=\sum_{l\in\mathbb Z}(k+lq)^{-4},\qquad B=\sum_{l\in\mathbb Z}(k+lq)^{-3}.
$$
At the nodes the values agree with those for frequency $k$, and derivatives are its sine factor times the signed index. Thus the group can be replaced at every node, for values and derivatives, by positive multiples of the two terms with indices $k,q-k$. The two coefficients after removing $4/\pi^2$ have sum $S$ and signed first moment $B$ with indices $k,k-q$. Positivity follows from
$$
 (k-q)S<B<k S.
$$
Indeed $B-kS=\sum_{l\ge1}lq[(k+lq)^{-4}-(k-lq)^{-4}]<0$. Apply the same comparison at $q-k$ for the other bound. At the single residue $k=q/2$ for even $q$, the sine factors at the nodes vanish, so retain the entire positive group mass at this index. By uniqueness these are the limiting coefficients in (3). All are strictly positive.

## 6. The interpolation error has the required sign

In the variable $v$ the function to interpolate apart from a positive factor is
$$
 H(v)=\left(1-\frac4{\pi^2}(\arcsin\sqrt v)^2\right)^2 .
$$
**Every nonconstant Taylor coefficient of $H$ at zero is strictly negative.** To verify this let $f(v)=(\arcsin\sqrt v)^2$ and write $A_n,B_n$ for the Taylor coefficients of $f,f^2$. The operator $\mathcal D=v(1-v)\partial_v^2+(1/2-v)\partial_v$ satisfies $\mathcal D f=1/2$ and $\mathcal D(f^2)=3f$ by the chain rule. Comparing coefficients gives $A_1=1$,
$$
 (n+1)(n+1/2)A_{n+1}=n^2 A_n,\qquad
 \frac{B_{n+1}}{A_{n+1}}=\frac{B_n}{A_n}+\frac3{n^2}
 \quad(n\ge1).
$$
Thus $A_n>0$ and $B_n/A_n=3\sum_{j<n} j^{-2}<\pi^2/2$. This gives the sign. The power series are valid on $0\le v<1$ by the arcsine series, and converge at one by monotone convergence for $f,f^2$.

Let $P$ denote the Hermite interpolation polynomial for $H$ at the nodes above. For $0\le v\le1$ the nodal product $\omega(v)$ of degree $q$ is nonpositive, with simple factor $v-1$, paired interior factors and possibly the simple factor $v$. Each monomial $v^n$, $n\ge q$, has interpolation remainder $\omega(v)$ times a nonnegative function, by the ordinary Hermite remainder formula for polynomials. For $n=q$ the quotient is one. Interpolating Taylor partial sums and taking limits gives
$$
 H(v)-P(v)\ge |[v^q]H|\,|\omega(v)|.
$$
Only values, and derivatives at interior $v$, enter the limit. No high derivative at the singular endpoint is required. In $u$ this bound gives strict positivity of (3) away from the nodes on $[0,1]$ and strictly positive second derivative at each node, including endpoints since the map to $v$ has quadratic contact there.

On $1<u\le2$ reflect to $2-u$. The cosine sum is unchanged while $(u^2-1)^2$ is strictly larger. For $u>2$ the same conclusion follows from periodicity and $(u^2-1)^2>1$. The limit (3) is even. This proves its global sign and exact zeros.

## 7. Persistence, optimality and uniqueness

On any fixed bounded $u$ interval, strict second derivatives, exact interpolation with derivative matching, and $C^2$ convergence preserve strict positivity away from the prescribed zeros for sufficiently small $h$. For completeness, if $|u|\to\infty$ the first two terms of (2) using just $\lambda_*$ give
$$
 B(y)=y^2-h^2+\lambda_* (\cos(t_0 y)-\cos(t_0 h)).
$$
For $|y|$ small this is at least $c(y^2-h^2)^2$ for a fixed $c>0$ by the Taylor remainder in $y^2$. The $\Lambda$ correction is $O(h^2|y^2-h^2|)$ and the other terms are $O_q(h^4)$. Thus the positive term dominates along any such escaping sequence with $y\to0$. For $y$ bounded away from zero the limiting expression $y^2-2(1-\cos(\pi y))/\pi^2$ is strictly positive, uniformly on compact sets there, and the quadratic dominates at infinity. This completes the proof of (2).

The inequality is exactly $2x-x^2\le H_h+\sum\lambda_k L_k(x-1)$ with $H_h=1-h^2-\sum\lambda_k L_k(h)$. Here $H_h\to1-4/\pi^2>0$. Integrate against any feasible law of mass at most $M_h$. The proposed law has equality everywhere required. Every optimizer must therefore have full mass, those same complex disk values and support contained in the $q+1$ proposed positions. The difference of any two optimizers has a weight polynomial of degree at most $q$ on this grid. It vanishes at one by equal mass and at the $q$ points $e^{-2it_k/T}$ by equality of Fourier values. These are distinct from each other and from one for sufficiently large $J$, since $0<t_0<t_1<\cdots<t_{q-1}<\pi T$. This proves uniqueness.

## 8. Limits of the conclusion

The proof allows the required size of $J$ to depend on the fixed pair $p,q$. It gives exact families, without classifying every cap or proving existence of an infinite-support optimizer at a specific cap. The result concerns the efficiency problem on the line. It does not assert attainment of the sharp skew norm or exact realization by a fixed finite network.

## 9. Context and checks

The inverse sine coefficient identity is classical. See Borwein and Chamberland, [Integer Powers of Arcsin](https://carmamaths.org/resources/jon/arcsins.pdf), equations (3) and (4), after matching the scaling. Hermite interpolation with signed error and nonnegative harmonic coefficients is a standard tool in extremal geometry, for instance [Cohn and Kumar, section 2](https://arxiv.org/pdf/math/0607446). Their optimization concerns potential energy of points on spheres. Here the equal peaks come from a complex disk constraint on the entire real line. The proof also needs signed derivative matching across aliases and stability at nonzero $h$. No claim of historical priority is made.

[JumpLadder.lean](JumpLadder.lean) checks the two-coefficient alias calculation and strict paired comparison, the Taylor coefficient sign from the two recurrences and a strict Basel sum bound, two steps of the limiting kernel argument, and two finite moment implications in [the isolation proof](drift-lock.md). All other arguments here are hand proofs. Run **python3 -W error -B drift_ladders.py** with mpmath 1.3.0 and NumPy 2.2.5. The [script](drift_ladders.py) solves 54 finite systems, checks contact residuals, positivity and curvature, samples the two global inequalities and compares the loss with the predicted [sixth-order profile](drift-satellites.md). Sampling does not certify inequalities between test points. The large-label assertion has no numerical cutoff in the proof.

A separate [root diagnostic](drift_grid_roots.py), run with **python3 -W error -B drift_grid_roots.py** using the same packages, checks seven larger denominators from 10 to 17 at $J=8$. It forms the actual defect polynomial, computes the squared modulus by autocorrelation, and finds stationary points in the cosine variable. The largest observed absolute peak error was below $2\cdot10^{-14}$. This calculation is numerical. The interpolation and uniform estimates in the proof are needed for the theorem.
