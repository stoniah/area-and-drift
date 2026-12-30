# Two jumps, one active frequency, and a finite attainment split

Suppose each diagonal entry of a directed network is at most $M$, after normalizing the numerical radius or operator norm to at most one. For a Markov Laplacian this bounds the fastest exit rate. How much dissipation is unavoidable at small rotation speed? There is a smooth upper envelope for the efficiency, with **infinitely many exact contacts and strict gaps between them**. At a contact, two jump sizes also determine infinitely many exact exposed points of the numerical region. An odd polygon, with some arcs reversed, realizes them with numerical radius. No finite operator contraction realizes any of these points.

These are hand proofs. They use the [circle reduction](drift-proof.md), but do not require a computation of the universal skew constant. The same efficiency and limiting left boundary apply to [a graph of allowed transitions](drift-graph.md) with vector chromatic number $T=1/(1-M)$, whenever such a graph exists. The finite constructions here assume a **diagonal cap**, with no type restriction. No realization of the resonant parameters by finite type graphs is asserted.

## 1. The real-line problem

Put $z_\tau(t)=\int (1-e^{-itx})\,d\tau(x)$, and for $1/2\le M\le1$ let
$$
 C(M)=\max\left\{\int (2x-x^2)\,d\tau:
 \quad\tau\ge0,\quad \|\tau\|\le M,\quad |z_\tau(t)|\le1\quad(t\in\mathbb R)\right\}. \tag{1}
$$
Here mass is denoted by $\|\tau\|$. One can equivalently maximize $m_1^2/m_2$ for the moments $m_i$ with $0<m_2<\infty$, by optimizing over dilations. Every optimizer of (1) has $m_1=m_2=C(M)$.

The measure $\delta_1/2$ gives $1/2$. Discard any mass $b>0$ outside $[-1,3]$ and divide the rest by $1+2b$. This keeps the disks by the triangle inequality and strictly improves the score because the discarded integrand is below $-2$ while the total score is at most one. Compactness gives existence. Mixing gives concavity. Completing a measure to a probability by adding mass at zero and using the [unique optimizer at $M=1$](drift-parabola.md) proves $C(M)<2/\pi$ at $M<1$. Mixing with that optimizer then proves strict increase. In particular every maximizing measure uses all its mass, with none at zero. At $M=1/2$ the unique solution is $\delta_1/2$ by the pointwise bound.

## 2. Envelope and exact equality set

Take $0<r\le1/3$. Define
$$
 \sin s=r\sin(rs),\qquad \pi/2<s<\pi,\qquad
 R=rs,\quad D=\cos R-\cos s,\quad M=1/D .
$$
There is a unique such $s$, by strict decrease of the difference on this interval. In fact $s>5\pi/6$. The derivative of $D$ along this family is $-s\sin R$, because the coefficient of $s'$ vanishes. Hence $M$ increases from $1/2$ to $3\sqrt3/8$ at $r=1/3$, where $\cos R=1/\sqrt3$ by the triple-angle identity.

**Theorem 1.** On this interval
$$
 C(M)\le E(M):= M(1-r^2).
$$
For $M>1/2$ equality holds precisely at $r=1/N$ for odd integers $N\ge3$. At these masses $M_N$ the unique maximizing measure has weights
$$
 p_-=\tfrac12 M(1+r),\quad p_+=\tfrac12 M(1-r)
 \qquad\text{at }1-r,1+r\text{ respectively}. \tag{2}
$$

*Dual certificate.* Put $w=-e^{-is}$ and
$$
 L(x)=\operatorname{Re}\big(\bar w(1-e^{-isx})\big)
     =\cos(s(x-1))-\cos s,\qquad \lambda=\frac{2r}{s\sin R}.
$$
The function $2x-x^2-\lambda L(x)$ has its only maxima at $1\pm r$. Reduce $u=s|x-1|$ to $[0,\pi]$ with the same cosine, strictly improving the quadratic if $u>\pi$. The derivative there has the sign of $\sin u/u-\sin R/R$, proving the claim by strict decrease on $(0,\pi)$. The maximum $h=1-r^2-\lambda D$ is positive. For example $\sin R/R>4/5$, $s>5\pi/6$ and $D<2$ imply $\lambda D<5/s^2<8/9$. Integrating gives $hM+\lambda=E(M)$. Equality forces full mass at the two points and $z_\tau(s)=w$. The imaginary part after multiplication by $e^{is}$ forces (2).

*All frequencies.* For these weights
$$
 Z(t)=z_\tau(t)/M=1-e^{-it}(\cos(rt)+ir\sin(rt)),\qquad
 (|Z|^2)'=2(1-r^2)\cos(rt)(\sin t-r\sin(rt)).
$$
If $r=1/N$ with $N$ odd, periodicity and conjugation reduce the test to $[0,N\pi/2]$. Until $s$ the derivative is positive in the interior, using $\sin(rt)\le\sin t$ up to $\pi/2$. At any later interior critical point the modulus is
$$
 |\cos t-\cos(rt)|\le\sqrt{1-r^2\sin^2(rt)}+\cos(rt)<D ,
$$
since the right-hand expression decreases strictly from $D$ at $s$. At the endpoint $|Z|\le 1+r<D$ by $R<\pi/3$ and $s>5\pi/6$. The only contacts are $\pm s$ modulo $N\pi$.

For irrational $r$, odd multiples $t=k\pi$ make $rt$ arbitrarily close to zero modulo $2\pi$, so $\sup|Z|=2>D$. For reduced $r=m/n$ with one of $m,n$ even use $t=n\pi$ to reach two. If both are odd and $m\ge3$, take an odd inverse $k$ of $m$ modulo $2n$. At $t=k\pi$ the real part is $1+\cos(\pi/n)>D$ since $\pi/n<sm/n=R$. Thus every remaining parameter fails. Compactness makes the inequality strict there.

*Consequence near the transition.* $D$ and $E$ are analytic in $r^2$ near zero by the implicit function theorem, and $M=1/2+\pi^2r^2/8+O(r^4)$. Consecutive odd reciprocals give spacings $O(r^3)$ in $M$. The secants of $E$ between them lie below $C$ by concavity. Bounded second derivative gives
$$
 0\le E(M)-C(M)=O((M-1/2)^3),\qquad C'_+(1/2)=1-4/\pi^2 .
$$
In particular $C$ cannot have a real analytic extension across $1/2$, by accumulation of contacts with $E$ and strict gaps.

## 3. Meaning for networks

Throughout, $B$ is a finite real matrix with nonpositive off-diagonals and positive semidefinite symmetric part. We allow all dimensions. Impose $B_{ii}\le M$ and either $w(B)\le1$ or $\|B\|_2\le1$. Write $x+iy=v^*Bv$ for a complex unit vector $v$. Define $x_M(y)$ as the minimum $x$ at height $y$ in the closure of this union.

For left support lines the problem is exactly to vary nonnegative measures $\tau$ on the circle with mass at most $M$ and $|z_\tau(k)|\le1$ at every integer $k$, using $x+iy=z_\tau(1)$. Indeed write $v_i=a_i e^{-i\theta_i}$ with $a_i\ge0$. Use weights $-B_{ij}a_i a_j$ on increments $\theta_j-\theta_i$ for distinct indices. Their sum $m$ is at most $d=\sum B_{ii}a_i^2\le M$ by testing $a$. Multiplying all phases by $k$ gives the numerical value $d-m+z_\tau(k)$. Removing $d-m\ge0$ preserves the disks since every real part is nonnegative, and moves left. Conversely use the [positive linear interpolation to a uniform grid](drift-proof.md) and circulant Laplacians with total jump weight at most $M$. The same circle problem describes the left boundary in the type-constrained model by [Theorem A there](drift-graph.md), setting $d=m$.

**Theorem 2.** For every fixed $M\in[1/2,1]$,
$$
 2x_M(y)=y^2/C(M)+O(y^4)\qquad(y\to0).
$$
For the upper bound send a maximizing real-line law to the circle by $x\mapsto h x$. Its imaginary part is $C(M)h+O(h^3)$ with positive derivative at zero, and twice its real part is $C(M)h^2+O(h^4)$. Invert locally.

For the other direction take $h>0$ small and bound the maximum of
$$
 \int F_h(\theta)\,d\tau,\qquad
 F_h(\theta)=\frac{2h\sin\theta-2(1-\cos\theta)}{h^2}.
$$
The integrand is at most one by $\sqrt{1+h^2}\le1+h^2/2$. For the representative in $[-\pi,\pi]$ with $u=\theta/h$ it is at most $2|u|-4u^2/\pi^2$, hence below $-2$ at $|u|>7$. Discard and rescale as in section 1. In the variable $u$ the remaining law is supported on $[-7,7]$ with disks at all multiples of $h$. Its transform has second derivative bounded by 49. Linear interpolation therefore gives modulus at most $1+49h^2/8$ at all real frequencies. Dividing by this factor makes (1) applicable. Taylor expansion on the bounded interval gives $\int F_h\,d\tau\le C(M)+O(h^2)$ including for the original law. Taking $h=y/C(M)$ for $y>0$ proves the bound, and conjugation handles $y<0$.

## 4. Infinitely many exact support lines

Fix $M=M_N$ as in Theorem 1. For each integer $j\ge2$ set $c=s/j$.

**Theorem 3.** In both normalizations the sharp inequality is
$$
 \sin c\,y-\cos c\,x\ \le\ M(\cos(cr)-\cos c). \tag{3}
$$
In the closed region it exposes a unique point, given by weights (2) at angles $c(1\pm r)$. These points are distinct as $j$ varies, since the real part increases strictly with $c$ over this range.

The score per unit mass is $\cos(\theta-c)-\cos c$. Take disk $j$ in direction $w$ as before, with multiplier $\lambda_j=\sin(R/j)/(j\sin R)$. We must maximize
$$
 \cos(\theta-c)-\cos c-\lambda_j(\cos(j(\theta-c))-\cos s).
$$
Take $|\theta-c|\le\pi$ modulo $2\pi$. Reducing $u=j|\theta-c|$ to $[0,\pi]$ at fixed $\cos u$ only improves the first term, strictly if it changes $u$. On $(0,\pi)$ the ratio $\sin(u/j)/(j\sin u)$ is strictly increasing because $v\cot v$ decreases on $(0,\pi)$. Thus the maxima are exactly at $u=R$. Their value is strictly positive, since
$$
 \cos(R/j)-\cos(s/j)=\int_R^s \frac{\sin(u/j)}{j\sin u}\sin u\,du>\lambda_j D .
$$
Equality forces the full mass at the two jumps and $z_\tau(j)=w$. As in Theorem 1 the weights are forced. Feasibility follows from the real-line law sampled at multiples of $c$. Compactness and the left reduction prove the claim, including uniqueness.

## 5. The smallest realization and the obstruction

**Theorem 4.** For the diagonal cap, numerical radius needs exactly $N$ vertices for equality in (3). No finite matrix attains it with operator norm at most one. This includes all normal contractions.

*Construction.* Around an undirected $N$-cycle orient $(N+1)/2$ edges forward in cyclic order and the rest backward, in any arrangement. Let $A$ have entry one on each directed arc and zero elsewhere. Set $B=M(I-A)$. Its symmetric part is positive semidefinite since $(A+A^\top)/2$ is stochastic. In $\operatorname{Re}(e^{it}B)$, meaning the Hermitian part, the weighted adjacency has phases $\pm t$ in cyclic order, of total $t$. Conjugate by diagonal unitary phases to spread this total evenly. The adjacency after division by two has eigenvalues $\cos((t+2k\pi)/N)$ for $k=0,\ldots,N-1$. For $0\le t\le\pi$ its least eigenvalue is $-\cos((\pi-t)/N)$ because $N$ is odd. Conjugation symmetry gives
$$
 w(B)=M\max_{0\le t\le\pi}\{\cos t+\cos((\pi-t)/N)\}=M D=1.
$$
The maximum occurs at $\pi-t=s$ by the derivative test in section 2. Assign a phase increment $c(1-r)$ in the direction of each forward arc and $c(1+r)$ in the direction of each backward arc. The signed sum around the polygon is zero, so phases exist. With equal amplitudes $1/\sqrt N$ this gives (2) and equality in (3). The matrix typically fails the Markov balance requirement.

*Rigidity.* In any finite example equality forces $d=m=M$ and hence $B_{ii}=M$ on the positive amplitude support. All arcs there have the two specified increments. The number $s/\pi$ is irrational. Otherwise $2\cos R$ is an algebraic integer, and the recurrence $P_0=1$, $P_1=X$, $P_{k+1}=XP_k-P_{k-1}$ gives the algebraic integer $P_{N-1}(2\cos R)=\sin(NR)/\sin R=1/N$, impossible. Write $k=(N-1)/2$. The increments are $k\delta,(k+1)\delta$ for $\delta=2c/N$ of infinite order modulo $2\pi$. On each connected component the phases therefore have integer labels relative to a base vertex in units of $\delta$. Every arc increases the label. With operator norm at most one, the unit vector with phases multiplied by $j$ gives the unit-modulus numerical value $w$, so it is an eigenvector with eigenvalue $w$. At a largest label no outgoing arc goes to a positive amplitude, forcing $w=M$, a contradiction.

For the numerical radius lower bound, write $v_i'=a_i e^{-ij\theta_i}$. Equality implies $\operatorname{Re}(\bar w B)v'=v'$ for the Hermitian part. Multiply the $i$-th equation by $\overline{v_i'}$ and take imaginary parts. For an outgoing arc the factor $\bar w e^{-ij(\theta_\ell-\theta_i)}$ is $-e^{iR}$ on short jumps and $-e^{-iR}$ on long jumps. Incoming arcs give conjugates. Consequently the positive arc weights $-B_{i\ell}a_i a_\ell$ form a circulation **after reversing all long jumps**. This nonempty finite directed graph contains a simple directed cycle. Every step on the cycle adds $k$ modulo $N$ to the integer label, because $-(k+1)\equiv k$. Since $k$ is coprime to $N$, the length is a multiple of $N$. The construction is minimal.

In fact the necessity argument proves more. Under the original orientation the active support is acyclic. Thus no balanced directed Laplacian attains these points, even with numerical radius. Indeed $d=m$ gives $\operatorname{sym}(B)a=0$, so no arc crosses from the positive support to its complement in either direction by the off-diagonal signs. Balance on the support would require a directed cycle.

## 6. Comparisons, open questions and checks

The phase change on the polygon and its adjacency spectrum are classical. See [Reff, formula (5.1)](https://arxiv.org/pdf/1110.4554#page=11). [Cameron, Robertson and Wiedemann](https://thomasrcameron.com/pubs/RNR.pdf) study the restricted numerical range of a directed graph Laplacian. The example here has fixed diagonal even at a sink and uses all complex unit vectors. In [*Spectral delineation of Markov Generators*, equation (27)](https://arxiv.org/pdf/2504.07903#page=7), the scale is the maximum exit rate. For a nonzero classical generator $K$ their normalization gives the spectral disk centered at $-1$ with radius one for $K/\max_i|K_{ii}|$. Here the sign is reversed and the numerical radius or operator norm bound is imposed **in addition** to a diagonal cap. For example, the diagonal cap by itself would allow the one-jump law of mass $M$ to have efficiency $M$. The simultaneous disk constraints strictly reduce this for $M>1/2$ in the range of Theorem 1.

The proposed results concern optimality over arbitrary size, the exact contact set and the difference in finite attainment. Priority is unresolved. The optimizer between the listed masses, the general finite-type attainment problem, and the full left boundary remain open here. A [separate argument](drift-global.md) now establishes the sharp global parabola for all caps. [The two-jump classification](drift-two.md) also excludes all other two-point maximizers and proves corners at the listed caps.

[Resonance.lean](Resonance.lean) checks a finite dual bound and equality support, the two moments, derivative factorization, cubic identity, discard estimate, impossibility of a finite strictly increasing walk without a sink, and the size bound for labels advancing by one. For the last reduction multiply the labels in section 5 by $-2$ modulo $N$. The full measure, frequency, algebraic integer and matrix arguments are hand proofs.

Run **python3 -W error -B drift_resonance.py** with NumPy 2.2.5 and SciPy 1.15.3. The [numerical diagnostic](drift_resonance.py) tests 222 cycle orientations, compares Hermitian eigenvalues with the phase formula, exercises the support bounds, and explicitly violates a disk in 3,877 excluded rational cases. The finite scans do not certify bounds between sampled arguments.
