# How large are the corners in the efficiency curve?

The sharp efficiency $C(M)$ is concave in the diagonal cap. An increase of the cap is worth more just before a corner than just after it. We can compute the leading size of this change for a dense set of phases as the cap decreases to one half.

**Proposed theorem.** Use the [grid laws](drift-ladders.md) with $p,q$ fixed in lowest terms, $0<p<q$, $h=1/(2J+1+2p/q)$ and $J\to\infty$. Include also $p=0,q=1$ with the [odd two-point laws](drift-resonance.md) and $M_h=M(h)$. At these exact caps,
$$
 \boxed{C'_-(M_h)-C'_+(M_h)
 =\left(\frac{16\zeta(3)}{\pi^2 q^3}+o(1)\right)h^3 .} \tag{1}
$$
This strengthens the existence assertion of [the isolation proof](drift-lock.md). A limit can have a corner even when all approximants are smooth. Here an actual corner accounts for the **entire** corresponding jump in the limit. The key is to use a finer interpolation grid in the dual while leaving the optimizing law unchanged.

## 1. An upper bound from the limiting value

Write $M(r)$ and $E(M)$ for the continuous envelope parametrization and $\Phi$ for the [loss profile](drift-satellites.md). Inverting $M(r_h)=M_h$ gives $r_h=h+O_q(h^3)$. For fixed bounded $z$ put $m_h(z)=M_h-\pi^2 h^3 z/4$. Then
$$
 \frac1{r(m_h(z))}-1=2J+2p/q+z+O_q(h)
$$
by $M(r)=1/2+\pi^2 r^2/8+O(r^4)$ and analyticity in $r^2$. The rescaled concave functions
$$
 F_h(z)=h^{-6}\left[C(m_h(z))-E(M_h)+\frac{\pi^2h^3}4 E'(M_h)z\right]
$$
converge locally uniformly to
$$
 F(z)=\frac{\pi^4}{32}E''(1/2)z^2-\frac12\Phi(2p/q+z).
$$
Bound the left derivative at zero from above by a left secant, the right derivative from below by a right secant. First pass to the limit and then shrink both secants. The upper limit of the slope drop is at most that of $F$, namely $4\zeta(3)/q^3$ by the series for $\Phi$. Since the slope drop for $F_h$ is $\pi^2/(4h^3)$ times that for $C$ at $M_h$, this proves the required upper bound.

## 2. A finer interpolation grid

On $0\le u\le1$ write $P(u)=\pi^2(1-u^2)^2/12$ and $D_n(u)=1-\cos(n\pi(1-u))$. For each positive integer $N$, the [quartic interpolation argument, sections 5–6](drift-ladders.md) gives
$$
 G_N=P-\sum_{n=1}^{N-1}\beta_{n,N}D_n\ge0
$$
on the entire real line, with positive coefficients, exact zeros at $1-2j/N$ for $0\le j\le N$ and strictly positive second derivative there. For $N=1$ take the empty sum.

For each fixed $n$, $\beta_{n,N}\to 4/(\pi^2 n^4)$. Indeed for $N>2n$, the total in the class $\pm n$ converges to $4/(\pi^2 n^4)$ by the absolutely convergent fourth-power series, and its signed first moment converges to $4/(\pi^2 n^3)$ by the third-power series. The fraction sent to $N-n$ tends to zero by the two-equation folding rule.

Fix a multiple $N>q$ of $q$ and $0<\eta<1$. Use
$$
 G=\eta G_q+(1-\eta)G_N=P-\sum_{n=1}^{N-1}a_n D_n.
$$
The finer grid contains the original grid. Thus $G$ has exactly the original zeros and strictly positive second derivatives there. Every $a_n$ is positive. Both $N$ and $\eta$ stay fixed as $h\to0$.

## 3. Two ways to lift the same limiting certificate

Use the actual active frequencies $t_0,\ldots,t_{q-1}$ of the grid law. For $q=1$ use $t_0=s(h)$ and $T=1/h$. If $n=k+lq$ with $0\le k<q$, the frequency $\tau=t_k+\pi T l$ has the **same disk value** as $t_k$ on the grid, since $T(1\pm h u_j)$ is even. For arbitrary $y=x-1$ its projected test is
$$
 L_\tau(y)=(-1)^k[\cos(\pi T l+\tau y)-\cos t_k].
$$
The limiting cosine difference $L_\tau(hu)-L_\tau(h)$ is $-D_n(u)$ since $T\equiv q\bmod 2$. At every grid point the added phase is a multiple of $2\pi$ when combined with the frequency shift. At the outer point specifically,
$$
 L_\tau'(h)=-(-1)^k \tau \sin(t_k h).
$$
For each $n=1,\ldots,N-1$ take this alias for the index $n$. In a second construction replace every **multiple of $q$** by the alias for index $-n$, leaving the others unchanged. Negative frequencies are allowed by conjugation. Since $D_{-n}=D_n$, both constructions have the same limit.

In either construction give the high tests coefficients $h^4 b_n$. Keep $b_n=a_n$ for $n\ge q$. Use a separate low test at $t_0$ with coefficient $\lambda=\lambda_*+h^2\Lambda$ as in the grid proof. Impose value matching and derivative matching on the original grid by solving for $\Lambda,b_1,\ldots,b_{q-1}$. Matching on the negative nodes follows from evenness since $\pi T l$ is an integer multiple of $\pi$. The limiting matrix, after division by $h^4$ in the variable $u$, is exactly the invertible original one. The new right side gives $\Lambda\to0$, $b_n\to a_n$ because $G$ satisfies the interpolation conditions. For $q=1$ the only equation is derivative matching at one with a nonzero limiting coefficient for $\Lambda$.

The rescaled gaps converge in $C^2$ on compact intervals to $G$. Section 7 of the grid proof applies verbatim, using the positive second derivatives at the exact zeros and $O_{N,q}(h^4)$ total high weight to control the tails. Thus both constructions are genuine positive certificates for all sufficiently small $h$. Their constant terms are supporting slopes of $C$ because each inequality holds for all laws at every cap and is exact at $M_h$.

## 4. Extracting the slope difference

Call the positive and negative choices $+$ and $-$. Matching the derivative at $y=h$ gives
$$
 \lambda^\pm t_0\sin(t_0 h)
 +h^4\sum_n b_n^\pm (-1)^{k_n}\tau_n^\pm\sin(t_{k_n}h)=2h.
$$
For nonmultiples the difference of the summed terms is $o(1)$ because $b_n^+-b_n^-\to0$, $\tau=O(1/h)$ and $\sin(t_k h)=O(h)$. At multiples $n=lq$ the two frequencies differ by $2\pi n/h$, with coefficients $a_n$ fixed. Consequently
$$
 (\lambda^+-\lambda^-)/h^3\longrightarrow -2\sum_{q\mid n,\ 1\le n<N} n a_n ,
$$
using $t_0\to\pi$ and $\sin(t_0 h)/h\to\pi$. The intercepts are given by subtracting all weighted test values at $h$ from $1-h^2$. The low test value tends to two and the high contributions are $O(h^4)$. The slope drop divided by $h^3$ therefore has lower limit at least
$$
 4(1-\eta)\sum_{q\mid n,\ 1\le n<N}n\beta_{n,N}.
$$
Keep any fixed number of multiples first. Let $N$ grow through multiples of $q$, then include arbitrarily many terms and let $\eta$ decrease to zero. Positivity and the fixed-index limit from section 2 give $16\zeta(3)/(\pi^2q^3)$ as required. This argument needs no uniform cutoff in the grid theorem.

## 5. Where the remaining curvature goes

The limiting curvature measure in the phase coordinate is
$$
 -F''=4\,dz+
 4\zeta(3)\sum_{b\ge1}\ \sum_{\substack{a\in\mathbb Z\\(a,b)=1}}
 b^{-3}\delta_{2a/b-2p/q}.
$$
Indeed $M(r)=1/2+\pi^2 r^2/8+(\pi^4/48-\pi^2/8)r^4+O(r^6)$, so $E''(1/2)=-16/(3\pi^2)-64/\pi^4$. Substitute the distributional derivative of $\Phi$. Local uniform convergence implies distributional convergence of the second derivatives, hence vague convergence for these positive curvature measures. Every fixed atom is accounted for by (1) at the corresponding rational phase, with location tending to that atom in the present coordinates.

Over a phase period of length two the atomic mass is $4\zeta(2)$ by summing the original series for the slope jumps. The continuous part has mass eight. Thus the rational grid corners account in the limit for a fraction $\pi^2/(12+\pi^2)$ of the total curvature on a period with irrational endpoints, taking first any finite list of denominators, then all denominators. The remaining part can include limits of many smaller corners. This does **not** show that any interval of the original curve has a continuous curvature density.

This is a hand proof pending independent review. It uses no numerical fit to derivatives.

## 6. Reproduction

[JumpLadder.lean](JumpLadder.lean) checks the finite secant comparison, the algebraic slope difference under the matching equations and the rational-separation implication in the [profile proof](drift-satellites.md). The limiting arguments and the full theorem are hand proofs. Run **python3 -W error -B drift_corners.py** with [drift_ladders.py](drift_ladders.py), mpmath 1.3.0 and NumPy 2.2.5. The [script](drift_corners.py) uses $N=5q$ and $\eta=1/5$ for fourteen synthetic checks, solves both interpolation systems and samples each gap. The measured quantity is the separation of two supporting lines proposed by the finite construction. At these choices of $N,\eta$ it approaches about 78.45 percent of the predicted full jump. A finite experiment cannot check all real arguments or determine the full derivative interval.
