# Exact optima approaching the unrestricted exit rate

There is a second, fully explicit family of efficient jump laws. Here **all** successive multiples of a common step occur, from the first to the last. Their number tends to infinity as the cap approaches one. We give both the distribution and a formula for the best efficiency. The upper bound compares with arbitrary distributions on the real line. The proof uses a polynomial on the frequency side and interpolation with two branch cuts on the jump side.

## 1. Statement

Let $C(M)$ be the maximum of $\int(2x-x^2)\,d\sigma$ over positive measures on the line with mass at most $M$ and
$$
 |z(t)|=\left|\int(1-e^{-itx})\,d\sigma\right|\le 1\qquad (t\in\mathbb R).
$$
This is the [best rotation efficiency](drift-global.md) under a diagonal cap, with the normalization used there. For each integer $N\ge3$ put
$$
 a=\frac{\pi}{2N},\qquad \alpha=\cos a,\qquad M_N=\alpha^N .
$$

**Theorem.** At these caps,
$$
 \boxed{C(M_N)=\frac{\cot a}{N}.}
$$
There is a unique optimum. It has exactly $N-1$ distinct jump lengths $2j/N$, $1\le j<N$. The caps are corners of the concave function $C$. They increase to one, and their efficiencies approach the [unrestricted value](drift-parabola.md) $2/\pi$. In particular the convergence of the optimal laws to the unique unrestricted law is weak, by compact support, compactness and uniqueness. The cases $N=3,4$ recover the first [two-point](drift-resonance.md) and [three-point](drift-even.md) laws.

Explicitly define
$$
 p_j=\frac N2\sum_{k=1}^{\min(j,N-j)}
 \frac{(-1)^{k-1}\tan^{2k}a}{k}
 \binom{j-1}{k-1}\binom{N-j-1}{k-1}.
$$
The mass at $2j/N$ is $M_N p_j(2-2j/N)$.

## 2. A feasible law

Let $T_N$ and $U_{N-1}$ denote the Chebyshev polynomials with $T_N(\cos v)=\cos(Nv)$ and $U_{N-1}(\cos v)=\sin(Nv)/\sin v$. Set
$$
 D(t)=T_N(\alpha\cos(t/N)).
$$
The following expansion includes strict signs,
$$
 D(t)/M_N=\cos t-\sum_{j=1}^{N-1}p_j e^{i(1-2j/N)t},
 \qquad p_j=p_{N-j}>0,\quad\sum_j p_j=1 . \tag{1}
$$
For a proof put $\rho=\tan a$, $w=e^{it/N}$ and take the matrix
$$
 B=\begin{pmatrix} w&\rho w\\ -\rho w^{-1}&w^{-1}\end{pmatrix}.
$$
Its determinant is $\alpha^{-2}$ and its trace is $2\cos(t/N)$. Hence $\operatorname{tr}(B^N)/2=D(t)/M_N$. Expand the trace by circular binary words with labeled positions. The two constant words give $\cos t$. A word with $j$ minus positions and $k$ runs of each sign contributes $(-\rho^2)^k w^{N-2j}$ before dividing by two. Mark the beginning of a minus run, choose the marked position and the two ordered lists of positive run lengths, then divide by $k$. This gives the stated binomial coefficients. For fixed $j$, the ratio of successive absolute terms is
$$
 \rho^2\frac{(j-k)(N-j-k)}{k(k+1)}\le N^2\tan^2(a)/8<1.
$$
Indeed $N\tan(\pi/(2N))\le3\tan(\pi/6)=\sqrt3$ by monotonicity of $\tan v/v$. Thus every $p_j>0$. At zero $D(0)=0$, giving the sum.

Since $p$ is symmetric, the proposed masses sum to $M_N$. Differentiating (1) shows that the resulting defect is
$$
 z(t)=e^{-it}(D(t)-iD'(t)).
$$
To check the sign, the derivative of $e^{i(1-2j/N)t}$ contributes the additional factor $1-2j/N$ after multiplication by $-i$. Writing $\psi=\arccos(\alpha\cos(t/N))$ gives
$$
 |z(t)|^2=1-\frac{1-\alpha^2}{1-\alpha^2\cos^2(t/N)}\sin^2(N\psi).
$$
In the interval $0<t<N\pi$ the contacts are precisely
$$
 b_j=j\pi/N,\quad x_j=\cos b_j/\alpha,\quad
 \theta_j=\arccos x_j,\quad t_j=N\theta_j,\qquad
 z(t_j)=(-1)^j e^{-it_j}\quad(1\le j<N).
$$
All contacts repeat with period $N\pi$ for the defect. Finally $D''(0)=-\cot a/N$ and $D$ is even. Expanding $z$ at zero gives both the first and second moments equal to $\cot a/N$, as claimed.

## 3. What the dual must accomplish

Use $r=N(x-1)$ for an arbitrary real jump $x$, so the score density is $1-r^2/N^2$. The projected disk test at $t_j$ has integrand
$$
 L_j(r)=(-1)^j[\cos(N\theta_j)-\cos(r\theta_j)].
$$
For positive weights $\lambda_j$ we will prove
$$
 R(r)=r^2-r_*^2+
 \sum_{j=1}^{N-1}(-1)^{j+1}\lambda_j[\cos(r\theta_j)-\cos(r_*\theta_j)]\ge0,\tag{2}
$$
where $r_*=0$ for even $N$ and $r_*=1$ for odd $N$. The precise zeros will be $-N+2,-N+4,\ldots,N-2$.

Indeed (2) means that
$$
 1-r^2/N^2\le H+N^{-2}\sum_j\lambda_j L_j(r),\qquad
 H=R(N)/N^2 .
$$
Positive $H$ and equality at the proposed lengths suffice for optimality. Integrating only the **equality** over the proposed law also gives the useful identity
$$
 H M_N+N^{-2}\sum_j\lambda_j=\cot a/N. \tag{3}
$$

## 4. Interpolation weights

Write $\epsilon=(-1)^N$, $W(X)=U_{N-1}(\alpha X)$, with roots $x_j$. Its Lagrange weights for evaluation at 1 are
$$
 \frac{W(1)}{(1-x_j)W'(x_j)}=(-1)^{j+1}\ell_j,\qquad
 \ell_j=\frac{\sin^2 b_j}{\alpha N\sin a(1-x_j)}>0 .
$$
Take $c=2/3$, or any slightly larger $c<1$ as specified below. Set
$$
 \omega(X)=1-c(1-X^2),\qquad
 P(\theta)=\frac{(\pi-\theta)\omega(\cos\theta)+\sin\theta\cos\theta}{\pi},\quad
 \lambda_j=2(\ell_j+\ell_{N-j})\frac{P(\theta_j)}{\sin^2\theta_j}.
$$
Every weight is positive. For $0<\theta\le\pi/2$ this follows for $P(\theta)$ immediately. For $P(\pi-\theta)$ at $c=2/3$ use
$$
 \theta(1-\tfrac23\sin^2\theta)-\sin\theta\cos\theta>0 .
$$
The expression vanishes at zero and has derivative $(4/3)\sin\theta(\sin\theta-\theta\cos\theta)>0$. Positivity persists at our finite list of nodes for every sufficiently small increase of $c$.

For $0\le r\le N$ define, first on $-1<X<1$ with $\theta=\arccos X$,
$$
 F_r(X)=\frac{P(\theta)\cos(r\theta)+
 \epsilon P(\pi-\theta)\cos(r(\pi-\theta))-\omega(X)\cos(r_*\theta)}
 {1-X^2}.
$$
It has parity $\epsilon$, since $\cos(r_*\theta)$ equals $1$ or $X$. Since $P(\pi-\theta)=O(\theta^3)$ as $\theta\downarrow0$, its continuous endpoint value is
$$
 F_r(1)=-(r^2-r_*^2)/2.
$$
Let $I_r$ be the polynomial of degree at most $N-2$ matching $F_r$ at all $x_j$. Pairing the two terms in its Lagrange formula by $j\leftrightarrow N-j$ gives exactly
$$
 R(r)=2[I_r(1)-F_r(1)]. \tag{4}
$$
This formula includes a possible middle node, since both terms of the numerator contribute there.

At integer $r$ of the correct parity the two cosines in the formula combine and
$$
 F_r(X)=\omega(X)\frac{T_r(X)-T_{r_*}(X)}{1-X^2}.
$$
For $r\le N-2$ this is a polynomial of degree at most $N-2$, giving every required equality. At $r=N$ the leading coefficient is $-c\,2^{N-1}$. Parity, the zeros at the interpolation nodes and the leading coefficient of $W$ give
$$
 F_N-I_N=-c\,\alpha^{1-N} XW(X),\qquad
 H=\frac{2c}{N^2\alpha^{N-1}\sin a}>0. \tag{5}
$$
This also proves (3) before we use any inequality away from the support.

## 5. The sign inside the interval

We give details of the interpolation remainder, since an estimate at integer jumps alone would be insufficient. Extend $\theta=\arccos X$ analytically to the plane cut along $(-\infty,-1]$ and $[1,\infty)$, using the branch real between the cuts. Use the same trigonometric formula for $F_r$. For $0\le r<N$ integrate
$$
 \frac{F_r(X)}{(X^2-1)W(X)}
$$
around a large circle with both cuts removed and small circles around their endpoints. This integrand is odd. At large modulus $F_r(X)=O_r((1+|X|^r)\log(2+|X|))$ for $r\ge1$ and $O((1+|X|)\log(2+|X|))$ otherwise. This follows from $|\operatorname{Im}\theta|\le\log(2|X|+2)$ and bounded real part of $\theta$. Thus the large circle vanishes since $r<N$. At either endpoint the value of $F_r$ is its continuous limit plus $O(|X\mp1|^{1/2})$, by the same expansion as at one in section 4.

The two clockwise endpoint arcs contribute $-2\pi i F_r(1)/W(1)$ together. At the interior nodes the sum of residues is $-I_r(1)/W(1)$ by partial fractions of $1/(X^2-1)$ and parity. Explicitly the $1/(X-1)$ terms sum to $-I_r(1)/(2W(1))$, and the $-1/(X+1)$ terms give the same. The upper lip of the positive cut runs from one to infinity, and the negative cut gives an equal contribution. Thus
$$
 \frac{F_r(1)-I_r(1)}{W(1)}
 =\frac2\pi\int_1^\infty
 \frac{\operatorname{Im}F_r(X+i0)}{(X^2-1)W(X)}\,dX .\tag{6}
$$
The endpoint remainder and the large-circle bound give convergence.

For $X=\cosh s>1$ on that upper lip, $\theta=-is$. Direct substitution gives
$$
 \operatorname{Im}F_r(X+i0)=
 -\frac{[s(1+c\sinh^2s)-\sinh s\cosh s]\,
        (1-\epsilon\cos(\pi r))\cosh(rs)}
       {\pi\sinh^2s} .
$$
The square bracket is positive for $s>0$. At $c=2/3$ it starts at zero and its derivative is $(4/3)\sinh s(s\cosh s-\sinh s)>0$. Increasing $c$ only increases the bracket. Finally $W(X)>0$ on $[1,\infty)$, since all its zeros lie strictly below one and its leading coefficient is positive. Equations (4) and (6) prove (2) up to $N$, with exactly the specified zeros.

## 6. No escape beyond either endpoint

For $0<v\le N$, compare $R(N+v)$ with $R(N-v)$. Their difference is at least
$$
 4Nv-2v\sum_j\lambda_j\theta_j|\sin(N\theta_j)|.
$$
For $\theta=\theta_j\le\pi/2$ one has $b_j\ge\theta$ and
$$
 |\sin(N\theta)|\le N(b_j-\theta)
 \le N(1-\alpha)\cot\theta ,
$$
since $\cos\theta-\cos b_j=(1-\alpha)\cos\theta\ge(b_j-\theta)\sin\theta$. The reflected frequency has the same absolute sine. The two weights have ratio $P(\theta):P(\pi-\theta)$, so their weighted average frequency in angle units is
$$
 \frac{2\theta(\pi-\theta)}{\pi}-
 \frac{(\pi-2\theta)\sin\theta\cos\theta}{\pi\omega(\cos\theta)}
 \le2\theta.
$$
A middle frequency contributes zero sine. Thus the sum above is bounded by $2N(1-\alpha)\sum_j\lambda_j$, using $\theta\cot\theta\le1$. By (3) and (5),
$$
 (1-\alpha)\sum_j\lambda_j
 <\frac{\pi^2}{8N^2}\cdot\frac{2N^2}{\pi}=\pi/4<1.
$$
This proves strict positivity through $2N$. For $r\ge2N$ compare with $R(N)$ directly. The increase is at least $3N^2-2\sum_j\lambda_j>0$. Evenness covers negative arguments.

## 7. Uniqueness and corners

Every optimizer has full mass and the same contacts by the positive multipliers. Equality in (2) forces it onto the stated grid. The difference of two optimizers has a weight polynomial $\sum_{j=1}^{N-1}d_j Z^j$ vanishing at every $e^{-2i\theta_k}$ by equality of the complex defects and mass. These $N-1$ distinct roots and the additional zero at the origin force the polynomial to vanish. Varying $c$ upwards slightly in (5) now gives distinct supporting slopes at the same cap, proving a corner. The caps increase to one since $\log(\cos a)+a\tan a>0$ for $a>0$ in this range, by differentiation. All statements concern the limiting measure problem. The original ratio is still approached at vanishing rotation.

This is a hand proof pending independent verification. No assertion about priority is made.

## 8. Prior work and verification

The cap and the underlying extremal polynomial have a precise classical origin. For polynomials $P$ of degree at most $n$ vanishing at one, [Lachance, Saff and Varga, *Inequalities for Polynomials with a Prescribed Zero* (1979)](https://www.math.kent.edu/~varga/pub/paper_113.pdf) found the maximum of $|P(0)|$ subject to unit uniform norm on the circle. It is $\cos^{n+1}(\pi/(2(n+1)))$. See also [Bergman and Rubin, equation (8)](https://arxiv.org/pdf/2309.02047#page=3). With $n=N-1$, setting $Z=e^{-2it/N}$ makes the defect in section 2 such a polynomial in $Z$, with constant term $M_N$. Thus this part recovers a known extremal value. In particular no larger feasible mass is possible on these fixed nonzero lattice labels, by their theorem.

What needs a separate argument is that these coefficients give positive jump masses and **maximize the moment score over all real jump lengths**, without a lattice assumption, at precisely that cap. The dual must control every real $r$, including values between integers and outside the support. Sections 4–6 supply that argument. The [isolation criterion](drift-grid-lock.md) additionally restricts all nearby optimizers. The priority of these extensions is unresolved.

[ChebJump.lean](ChebJump.lean) checks both strict trigonometric and hyperbolic signs at $c=2/3$ by differentiating twice, a modulus identity implication, the reflection comparison and two alias moment implications in the isolation proof. The interpolation contour argument, its application to measures and the whole theorem have not been formalized. Run **python3 -W error -B drift_chebyshev.py** with NumPy 2.2.5 and mpmath 1.3.0. The [program](drift_chebyshev.py) checks twelve sizes through $N=70$, enumerates stationary values of the squared modulus via polynomial roots and checks moments, dual contacts and the inverse row. It also integrates the branch-cut formula separately at sixteen noninteger test points, for two values of $c$ at each of four sizes and two arguments. Quadrature is truncated at both ends and is a diagnostic only.
