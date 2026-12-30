# The chord transition has no finite extremizer

**Result.** In [the chord theorem](drift-chord.md) the parameter $\alpha_*$ at the first-disk crossing is irrational. Thus the optimizer of the circle problem at that transition has infinitely many atoms. No finite matrix can realize that score with the corresponding type constraint, should such a finite template exist. This does **not** show that $t_*$ itself is irrational, or that a finite template of this parameter exists.

Here is a proposed hand proof. The argument avoids trying to distinguish a real number from a nearby rational by numerical approximation.

## 1. Conjugate the equality

Suppose $\alpha_*=k/n$ in lowest terms. Then $4k<n<5k$ by the endpoint calculations and strict monotonicity of the Turán parameter. In particular $k\ge2$. Put $h=\pi/n$. In the rational formula for the chord law use the index $r=jk\bmod n$ in the range $0,\ldots,n-1$, and denote its unnormalized weight by $b_r=s_j$. The crossing is
$$
 \left(\sum_{r=1}^{n-1}b_r\sin(rh)\right)^2=2\sum_{r=0}^{n-1}b_r-1 .
$$
Apply the cyclotomic automorphism sending $\exp(ih)$ to its $u$th power, with $u=k$ for odd $k$ and $u=k+n$ for even $k$. In the second case $n$ is odd, so both choices are coprime to $2n$. The square on the left is expressible using differences of powers of $\exp(ih)$ and a factor $-1/4$. We need no assumption on the image of $i$.

The original cosine roots have indices $\lfloor ln/k\rfloor$ with $1\le l<k$. Multiplication by $u$ takes these indices modulo $n$ to the negatives of $ln\bmod k$, a permutation of $-1,\ldots,-(k-1)$. Likewise $uj\equiv r\bmod n$. Consequently the conjugate identity is
$$
 L^2=2T-1,\qquad
 L=\sum_{r=1}^{n-1} w_r\sin(urh),\quad T=1+\sum_{r=1}^{n-1} w_r,
$$
where
$$
 w_r=\prod_{l=1}^{k-1}\left(1-\frac{\sin^2(rh)}{\sin^2(lh)}\right).
$$
Only $k\le r\le n-k$ contribute. These weights have sign $(-1)^{k-1}$.

## 2. A lower bound in the middle

Choose two distinct integers within one of $n/2$. For both, $\sin(rh)>9/10$ and
$$
 \sin^2(rh)-\sin^2(lh)
 \ge \cos((l+1)h)\cos((l-1)h)>1/2.
$$
Since $h<\pi/(4k)$ and $\pi^2<10$, we get
$$
 |w_r|\ge B_k:=\prod_{l=1}^{k-1}\frac{4k^2}{5l^2}
 \ \ge\ (16/5)^{k-1}
$$
by the arithmetic-geometric mean inequality for $1,\ldots,k-1$. This already makes $T<0$ for even $k$, impossible.

For odd $k$ let $W_r=\sin(rh)w_r$ on $1,\ldots,n-1$ and $W_0=W_n=0$. Define
$$
 A_j=\sum_{r=0}^{n-1} W_r e^{2ijrh}.
$$
These are real, even and $n$-periodic. Since $\sin(kh)>\sin(\pi/5)>1/2$,
$$
 A_0\ge(9/5)B_k>1,\qquad
 2T-1\le1+4A_0<5A_0 . \tag{1}
$$
We will obtain $L^2>5A_0$.

## 3. Controlling the oscillating sum

Write $k=2s+1$. The identity for $\sin(kx)/\sin x$ gives
$$
 L=A_0+2\sum_{j=1}^s A_j.
$$
Up to a fixed factor $W_r$ is $\prod_{l=-(k-1)}^{k-1}\sin((r+l)h)$. Thus
$$
 \sin((r-k+1)h)W_{r+1}=\sin((r+k)h)W_r .
$$
Multiply by $\exp(i(2j+1)rh)$ and sum over $0\le r<n$. The endpoint terms vanish. Writing sine as a difference of exponentials gives
$$
 A_{j+1}=-\frac{\sin((k-j-1/2)h)}{\sin((k+j+1/2)h)}A_j . \tag{2}
$$
Up to $j=\lfloor n/2\rfloor-1$ the denominator is positive. For $0\le j<k$ the magnitudes decrease and signs alternate. For $k\le j<\lfloor n/2\rfloor$ the signs stay negative and magnitudes do not increase, since $(j+1/2)h\le\pi/2$.

Put $P=\prod_{j=0}^s (k-j-1/2)/(k+j+1/2)$. Decrease of $\sin x/x$ on $(0,\pi)$ gives $|A_{s+1}|\ge P A_0$. For $s+1\le j<k$ the absolute ratio in (2) is at most $(k-j-1/2)/k$. Indeed the sine ratio increases with $h$ up to $\pi/(4k)$ by decrease of $x\cot x$. At that endpoint its denominator is at least $\sin(3\pi/8)>\pi/4$ and the numerator is at most its argument. Thus these ratios are below $1/2$ and their product is at most $(s/(2k))^s\le4^{-s}$ by arithmetic-geometric mean.

As $\sum_{j=0}^{n-1}A_j=nW_0=0$, $-L$ is the sum of the omitted frequencies. Those with distances $s+1$ through $k-1$ occur twice. The alternating sum of this group has magnitude at least $|A_{s+1}|$ and sign $(-1)^{s+1}$. The rest all have negative sign, count $n-2k+1\le3k$, and absolute values at most $4^{-s}|A_{s+1}|$. For $s\ge3$ we have $3(2s+1)4^{-s}\le21/64<1/3$, giving
$$
 |L|\ge \tfrac23 P A_0. \tag{3}
$$

## 4. Finishing the inequalities

For $k\ge7$, pair each factor of $P$ with the one of reverse index. The function $\log((1-x)/(1+x))$ is concave on $[0,1/2]$, so the least pair product is at the extreme pair $x=1/(2k),1/2$. Hence
$$
 P^2\ge\left(\frac{2k-1}{3(2k+1)}\right)^{s+1}
 \ge(2/7)^{s+1}.
$$
Together (1) and (3) give $L^2/A_0\ge(4/9)(9/5)(16/5)^{2s}(2/7)^{s+1}>5$. The last bound is increasing in $s$ and exceeds five already at three.

For $k=5$ the omitted alternating group starts negative. The remaining terms help, so $|L|\ge P A_0$. Direct substitution gives $(9/5)B_5 P^2>5$ with $P=(9/11)(7/13)(5/15)$.

For $k=3$ we have $|L|/A_0=2\sin(5h/2)/\sin(7h/2)-1\ge3/7$. Improve the middle estimate in Section 2 to $2/3$ in place of $1/2$, since $\cos(\pi/4)\cos(\pi/12)>2/3$. Thus $A_0\ge(9/5)(4/3)^2 B_3$ and $(3/7)^2 A_0>5$. All cases contradict the conjugate equality.

## 5. Scope of the checks

[Crossing.lean](Crossing.lean) checks a sine product identity, induction for the tail and the large-case scalar bound, arithmetic for the two small odd cases and the final contradiction from the inequalities. The conjugation, Fourier recurrence and estimates connecting them to those inequalities are hand arguments. [crossing_test.py](crossing_test.py) checks 101 reduced fractions with $2\le k\le18$ at 95 decimal digits with mpmath 1.3.0. These finite numerical checks only test the identities and estimates.
