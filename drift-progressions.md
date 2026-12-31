# Classification of optimal three-term arithmetic progressions

The [even family](drift-even.md) gives three optimal jumps, equally spaced. Does any other cap have a three-jump optimum with equal spacing? **No**, assuming the line dual and one-pattern obstruction in [the rank result](drift-rank.md). The argument also gives a necessary arithmetic condition for arbitrary finite supports. It applies to the optimization of
$$
 \int (2x-x^2)\,d\sigma \quad\text{subject to}\quad \sigma\ge0,\quad\|\sigma\|\le M,\quad
 |\int(1-e^{-itx})\,d\sigma|\le1\quad(t\in\mathbb R)
$$
with $1/2<M<1$. Every optimizer uses full mass, with positive jumps and value greater than $1/2$.

## 1. No common shift of the phases

Write the distinct locations as $x_i$, the relative weights as $p_i$ summing to one and $V=\sum p_i(1-x_i)^2$. If the closure of the phase group $(t x_i\bmod 2\pi)_i$ contains a constant vector with angle $\pi-\delta$, $|\delta|\le\pi/2$, translate that vector by $(\delta x_i)_i$ and use the real part of the disk. This gives
$$
 1/M\ge 1+\sum p_i\cos(\delta(1-x_i))\ge 2-\tfrac12\delta^2 V .
$$
But $M(1-V)>1/2$ implies $1/M<2-2V$, impossible. Every nontrivial subgroup of common angles contains such a vector, since a finite cyclic subgroup of order at least two does, and an infinite one is dense.

By Kronecker's theorem the integer relations on $x$ therefore have coefficient sums generating all of $\mathbb Z$. Equivalently, **there is an integer relation whose coefficients add to one**. For lengths $d k_i$ with relatively prime integer labels, this says that the differences have greatest common divisor one. Indeed if all differences have a common divisor $g>1$, the common residue is coprime to $g$, and testing at $2\pi/(g d)$ gives a nontrivial common phase. Conversely a relation of coefficient sum one immediately precludes any common divisor of the differences when the labels are primitive.

By [the three-jump rank theorem](drift-rank.md) an optimal triple is commensurate. Thus an arithmetic progression must have the form $d(N-1,N,N+1)$ for some integer $N\ge2$.

## 2. First peak for arbitrary weights

Consider the relative Fourier defect
$$
 Z(t)=1-e^{-iNt}P(t),\qquad
 P(t)=1-a+a\cos t+i b\sin t ,
$$
where $0<a<1$, $|b|<a$, with relative masses $(a+b)/2,1-a,(a-b)/2$. Up to conjugation we need $0\le t\le\pi$ only.

For $N\ge3$, on $[0,\pi/(N-1)]$ the vector $P$ has positive real part and argument between $-t$ and $t$. Thus there exists $t_0$ in this interval with $N t_0-\arg P(t_0)=\pi$. In particular $|Z(t_0)|=1+|P(t_0)|$.

There is just one peak of $|Z|^2$ on $[0,\pi/(N-1)]$. To prove it, write $p_j>0$ for the three weights at the three consecutive labels. Half the derivative is
$$
 \sum_j p_j j\sin(jt)-\sum_{j<k}p_jp_k(k-j)\sin((k-j)t).
$$
It is positive near zero, since the defect vanishes simply there. At $\pi/(N-1)$ it is negative. In the interior, terms from the second sum are negative. Each sine in the first sum can change from positive to negative at most once. On each interval of constant signs compare the sum of positive terms with the sum of absolute values of negative terms. Each ratio of a positive term to the absolute value of a negative term is nonincreasing, and at least one decreases strictly, as detailed below. Cross multiplication and summation over the two groups give strict decrease of the aggregate ratio.

In detail, for a positive high sine $\sin jt$ versus a low $\sin t$ or $\sin 2t$, this follows from strict decrease of $x\cot x$ on $(0,\pi)$ (the indices could agree at two, in which case that individual ratio is constant). For positive $\sin jt$ versus negative $\sin kt$ we have $j<k$, $k-j=1$ or $2$. The derivative numerator of $\sin jt/(-\sin kt)$ is
$$
 \tfrac12[(k-j)\sin((j+k)t)-(j+k)\sin((k-j)t)]<0.
$$
For difference one, use $|\sin(mt)|<m\sin t$ for integer $m>1$ and $0<t<\pi$ by the geometric sum. For difference two, $j+k=2N$ and the same inequality applies at $2t$. The low term with frequency one gives strict decrease in the aggregate. At a sign change the ratio is continuous since the switching term vanishes. This proves the peak claim.

## 3. Other possible peaks

The squared envelope $|P|^2$ is a strictly convex quadratic in $\cos t$ with positive quadratic coefficient $a^2-b^2$. If $N$ is even and $a>1/2$, then $|Z(\pi)|=1+|P(\pi)|$. For $t_0<t<\pi$ the envelope $1+|P(t)|$ is strictly less than the larger of its two endpoint values. If $a\le1/2$, then $|P(\pi)|=1-2a<1-a\le |P(t_0)|$, excluding the endpoint as well, regardless of parity. Thus for even $N\ge4$ there is at most one maximizing class besides $\pi$. For $N=2$ the same conclusion follows because $|Z|^2$ is a cubic polynomial in $\cos t$ with nonzero leading coefficient and is zero at $t=0$.

For odd $N$ it remains to exclude competition in the reflected interval when $a>1/2$. For $t_0\le t\le\pi-t_0$ the envelope at $t_0$ dominates, strictly in the interior, since $|P(\pi-t_0)|\le|P(t_0)|$. For $0\le t\le t_0$ we have
$$
 |Z(t)|^2-|Z(\pi-t)|^2=4(1-a)(a\cos t-\cos Nt).
$$
Thus the reflected point cannot compete unless $\cos Nt\ge a\cos t\ge0$. Since $0\le Nt\le3\pi/2$, this requires $Nt\le\pi/2$, apart from $Nt=3\pi/2$ with $t=\pi/2$, a point equal to its reflection. In the former range,
$$
 |Z(\pi-t)|^2=(\cos Nt-a\cos t+1-a)^2+(\sin Nt-b\sin t)^2
 \le 4(1-a)^2+(1+a/2)^2 < (2-a/2)^2 .
$$
Here $t\le\pi/6$ and $\cos Nt\le\cos t$. The last strict inequality follows from $(4a-1)(1-a)>0$. Testing at $\pi/N$ gives $|Z(\pi/N)|\ge 2-a/2$. This excludes a second maximizing class for odd $N$.

## 4. Consequences of optimality

A three-point optimizer requires at least two maximizing phase classes up to conjugation by [the single-pattern obstruction](drift-rank.md). Thus $N$ is even and there are exactly two classes, one at $\pi$ and one interior, at $t=R$. The endpoint fixes the outer sum at $1/2$, so $a=1/(2M)>1/2$.

The derivative calculation in [section 5 of the even theorem](drift-even.md) applies without proximity. The endpoint contributes zero to all three derivatives. The interior aliases give a vector proportional to $\sin(\gamma+jR)$ for $j=N-1,N,N+1$, where $\gamma=\arg Z(R)$. Its centered second difference must vanish. Hence $\sin(\gamma+NR)=0$ and the middle length is one. Equality of the first and second moments now forces $b=a/N$.

Write $s=NR$, $r=1/N$. Reality of $e^{is}Z(R)$ gives $\sin s=ar\sin R>0$. We have $s<2\pi$ for $N=2$ and $s\le N\pi/(N-1)<2\pi$ otherwise, so $0<s<\pi$ and $\cos R>0$. Since $2a>1$ the real value $\cos s-(1-a+a\cos R)$ must be negative, and $\cos s<0$. Equality with the endpoint gives $1-a+a\cos R-\cos s=2a$. Thus $\cot(s/2)=r\sin R/(3-\cos R)\le1/4$ and $s>5\pi/6$. These equations uniquely specify the [even resonance](drift-even.md). The converse was proved there.

This classifies progressions only. A nonconsecutive triple with coprime gaps still has to be considered. This is a hand proof pending independent review.

## 5. Even the nonconsecutive triples have locally bounded labels

Let $I$ be a compact subset of $(1/2,1)$ containing no odd resonance. There are only **finitely many** primitive positive integer triples that can occur as the labels of a three-point optimum anywhere in $I$. The bound is nonconstructive.

Otherwise take a sequence of distinct increasing primitive triples $k_n$ with optima having lengths $d_n k_n$ and caps converging in $I$. Pass to limits of weights and lengths by compact support. Continuity of the value function makes the limit optimal, hence it has three distinct positive lengths and three positive weights by the exclusion of two-jump optimizers. By [the rank theorem](drift-rank.md) the limit is commensurate. Write its lengths as $d k$ with $k$ primitive. Rescale the varying lengths so their middle entry equals $k_2$. They have the form $k+\delta_n$, with $\delta_{n,2}=0$, $\delta_n\to0$, $\delta_n\ne0$. Let $v$ be a limit of $\delta_n/\|\delta_n\|$.

As in [the locking proof](drift-even.md), test at frequencies $t+2\pi h_n$ with $2\pi h_n\|\delta_n\|\to u$. The limit disk bound holds on the closure of the two-dimensional phase family $tk+uv$ for all $t,u$. The vectors are independent because of their middle coordinates. Full torus closure is impossible since the mass is above $1/2$. By Kronecker the closure therefore has just one primitive relation. Its coefficient sum must be odd. Every actual active frequency of the limiting optimizer maximizes the modulus on that larger torus. By the one-relation phase lemma and the single-pattern curvature argument in [sections 4 and 6.1](drift-rank.md), this forces at most two support points, a contradiction.

[JumpProgression.lean](JumpProgression.lean) checks six scalar steps, including the derivative numerator and the affine derivative obstruction. The global peak count and compactness arguments are by hand. Run **python3 -W error -B drift_progressions.py** using NumPy 2.2.5. The [diagnostic](drift_progressions.py) tests the predicted peak bound by polynomial roots for 3,300 random weight triples. It is not a root-count certificate.
