# How large a mass can six arbitrary jump lengths carry?

A classical polynomial extremum bounds the mass when the possible jumps are the first $n$ multiples of a common step. Does leaving holes in that list, or using lengths with irrational ratios, help? For up to six lengths **it cannot help**. The argument connects a prescribed zero problem for polynomials with the recent classification of barely lonely runners.

## 1. The claim and its dependencies

Let $x_i$ be $n$ distinct positive real numbers, $w_i>0$, $M=\sum_i w_i$, and
$$
 \left|\sum_i w_i(1-e^{-itx_i})\right|\le 1\qquad (t\in\mathbb R).
$$
For $1\le n\le6$,
$$
 \boxed{M\le L_n:=\cos^{n+1}\left(\frac{\pi}{2(n+1)}\right).} \tag{1}
$$
Equality requires the lengths to be $d,2d,\ldots,nd$ for some $d>0$. There is exactly one list of masses on these ordered lengths attaining equality, specified by [the Chebyshev law](drift-chebyshev.md) with $N=n+1$ for $n>1$. For $n=1$ the optimum is $1/2$. This question only asks for the mass. Optimality for the moment score at the same cap is a separate theorem.

**Status.** The consecutive case is classical. Our sparse extension uses the published mathematical literature and a recent preprint with computer-assisted classifications. We have checked the reduction against its stated results, without independently rebuilding the source authors' classifications. There is also a separate, small rational certificate for the remaining five- and six-element cases. The result is conditional on those external classifications being correct. Priority for the sparse statement is unresolved.

## 2. Two reductions

First, it suffices to prove the assertion for primitive positive integer sets. Indeed express the lengths in a rationally independent basis for their rational span, clearing denominators into the basis so that $x_i=a_i\cdot u$ for integer vectors $a_i$. Kronecker density and continuity give the disk inequality for phases $a_i\cdot v$ at every real vector $v$. In particular for every rational vector $b$ close to $u$ the positive numbers $a_i\cdot b$ satisfy the same test with the same weights, by using $v=tb$. Dilate and divide out the gcd. Equality for the original masses would force every such ordered rational approximation to be proportional to $(1,\ldots,n)$. This property passes to the limit.

Second, for integer labels $V$ put
$$
 \ell(V)=\max_{s\in\mathbb R}\min_{k\in V}\|ks\|_{\mathbb R/\mathbb Z},
$$
where the norm is distance to the nearest integer. Then
$$
 M\le 1-\ell(V). \tag{2}
$$
Indeed, for $d=\ell(V)>0$ take the periodic tent $K(x)=(1-\|x\|_{\mathbb R/\mathbb Z}/d)_+$. Its Fourier coefficients are nonnegative, their sum is one and the constant coefficient is $d$, by convolving the indicator of an interval of length $d$ with its reflection and dividing by $d$. Take a maximizing $s$. Average the nonnegative quantity $1-\operatorname{Re}z(2\pi l s)$ over integers $l$ with probabilities $\widehat K(l)$. Each $K(ks)$ vanishes so the result is $1-M$. The $l=0$ term alone is $d$. This proves (2). It needs only the real parts of the disks.

## 3. Consecutive labels

By [Lachance, Saff and Varga (1979)](https://www.math.kent.edu/~varga/pub/paper_113.pdf) the bound for consecutive labels follows already from the norm and the prescribed zero of the polynomial at one. Here is a direct proof in the real case to record the equality conditions. Use $N=n+1$, $\alpha=\cos(\pi/(2N))$, write $z(2\theta)=M-\sum_{j=1}^n w_j e^{-2ij\theta}$, and set $X=\cos\theta$. Its rotated real part is
$$
 B(X)=M T_N(X)-\sum_j w_j T_{|N-2j|}(X).
$$
It is bounded in absolute value by one and vanishes at $X=\pm1$ by the mass identity. Compare with $T_N(\alpha X)$, which also vanishes there. At $X_j=\cos(j\pi/N)/\alpha$, $1\le j<N$, their difference $B-T_N(\alpha X)$ has weak sign $(-1)^{j+1}$. Divide the difference by $1-X^2$. The polynomial has degree at most $N-2$, and the coefficient of degree $N-2$ is nonnegative by the Lagrange formula on these descending nodes. This coefficient is $2^{N-1}(\alpha^N-M)$. At equality all individual terms must vanish, hence the rotated real values at the nodes are $(-1)^j$, forcing the whole complex values by the disks. The difference of two weight polynomials now vanishes at $N-1$ distinct points of modulus one and at zero, so it is zero. The [explicit construction](drift-chebyshev.md) realizes it.

## 4. Small sets of speeds

In the rest of the proof the labels are primitive and nonconsecutive.

* For two coprime speeds $u,v$, choose $s$ so $us$ and $vs$ are opposite modulo one and $us$ has residue $\lfloor(u+v)/2\rfloor/(u+v)$, possible since $u$ is invertible modulo $u+v$. As $u+v\ge4$, this gives $\ell\ge2/5$.
* For three speeds, [Kravitz, Theorem 7.2 and Corollary 7.3](https://arxiv.org/pdf/1912.06034v1#page=11) give $\ell\ge2/7$ off the consecutive set.
* For four, [Yi, Gill, Kim and Bu, v3, Corollary 1.3](https://arxiv.org/pdf/2610.40694v3#page=4) give $\ell\ge2/9$ except for the consecutive set and $\{1,3,4,7\}$. In this last case average the real-part test at $s=1/2,1/8,3/8$, equally weighted. The mean of $1-\cos(2\pi ks)$ is $4/3$ at every one of these four labels. Thus $M\le3/4$.

All three generic bounds in (2) are strictly below $L_n$. The closest comparison is $7/9<\cos^5(\pi/10)$.

## 5. From two infinite classifications to 164 finite cases

Use [Yi, Gill, Kim and Bu, v3, Theorems 14.10 and 14.11](https://arxiv.org/pdf/2610.40694v3#page=71). The five-speed classification in their Theorem 14.10 is credited there to Bonfioli. We specify the reduction so the finite enumeration can be checked against the source.

For five speeds we need only $\ell<4/21$, since $1-4/21<L_5$. Keep both families from parts (a) and (b) with $1\le s\le3$, and all twelve exceptions of (c), even those above the cutoff. The larger parameters have $\ell=s/(5s+1)\ge4/21$. Remove the consecutive set. There are 17 cases.

For six speeds we need only $\ell<8/49$, since $1-8/49<L_6$. Keep both families (a) and (b) with $1\le s\le7$, and the nine exceptions of (d). Higher parameters in both families have $\ell=s/(6s+1)\ge8/49$. The remaining family in (c) consists of the absolute values of
$$
 A,\ B,\ A+B,\ 2A+B,\ 3A+B,\ 3A+2B
$$
for coprime integers $A,B$ with additional congruence restrictions that we may ignore.

Here is a short direct bound for large parameters. Put $D=\max(|A|,|B|)\ge15$. Target the three pairs of phases $(1/2,0),(0,1/2),(1/2,1/2)$ modulo one, using $\theta=(As,Bs)$. For each target choose $s$ to hit the coordinate with the larger coefficient exactly. The other coordinates attainable in this way are a translate of the mesh of step $1/D$, by coprimality. Its error can therefore be made at most $1/(2D)$. Each of the six displayed forms has a nonzero coefficient vector modulo two. Hence on exactly two of the three targets it takes the value $1/2$ modulo one. On those two the actual phase error in radians is at most $3\pi/D$. Thus the sum of the three real-part test coefficients for each label is at least $4-(3\pi/D)^2$ by $\cos x\ge1-x^2/2$. It follows that
$$
 M\le\frac3{4-(3\pi/15)^2}< L_6 .
$$
For the remaining parameters enumerate $-14\le A,B\le14$. Include all sets of six distinct nonzero absolute values of gcd one, ignoring congruence restrictions. Together with the preceding two families and the nine exceptions, after removing duplicates and the consecutive set this leaves 147 sets.

## 6. Exact verification

For each remaining set $V$ the [integer certificate](sparse_witness.txt) gives positive integer weights $h_l$, unit complex numbers $z_l=(x_l+iy_l)/d_l$ and directions $u_l=(c_l+i s_l)/g_l$ with rational coordinates. For the label $k$ use
$$
 A_k=\sum_l h_l\operatorname{Re}(\overline{u_l}(1-\overline{z_l}^{\,k})).
$$
The weighted disk tests give $M\min_k A_k\le\sum_l h_l$ since the jump masses are positive. The verifier checks $\min A_k>0$ and
$$
 \frac{\sum_l h_l}{\min_k A_k}<
 \left(1-\frac{x^2}{2}+\frac{x^4}{24}-\frac{x^6}{720}\right)^{n+1},
 \qquad x=\frac{355}{226(n+1)}.
$$
This is below $L_n$ by the alternating cosine series and $\pi<355/113$. It checks the latter bound from Machin's identity by alternating sums. The same lower bounds verify the scalar comparisons in sections 4–5. The largest certified upper bounds are less than $0.810504808$ for five and $0.836728450$ for six.

Run **python3 -S -B sparse_verify.py** from this directory. The [verifier](sparse_verify.py) needs only [the enumerator](sparse_cases.py), the certificate and the Python standard library. The file format is one line per case, starting with the number of labels and their increasing list, followed by blocks of seven integers $x,y,d,c,s,g,h$. It checks exact unit lengths, all individual inequalities by rational arithmetic and exact coverage of the enumerated set. The link to the cited classifications is a hand reduction. To regenerate certificates separately, run **python3 -W error -B sparse_generate.py > candidate.txt** with NumPy 2.2.5 and SciPy 1.15.3, then **python3 -S -B sparse_verify.py candidate.txt**. The [generator](sparse_generate.py) uses [a linear search](drift_sparse.py). Only the verifier is needed to check the finite part.

## 7. What remains

At seven speeds this argument no longer reduces to sets with $\ell<1/n$ alone, because $1-L_7>1/7$. A classification only below $1/7$ is insufficient. The [finite search theorem](drift-finite-search.md) proves attainment, algebraicity and an effective bound on every maximizing list. We have no general proof of (1). For arbitrary $n$ the [packing bound](drift-endpoint.md) gives $M\le n/(n+1)$. The sparse question is distinct from the optimal moment score and from the maximum imaginary part of a numerical range.

[SparseJump.lean](SparseJump.lean) checks the finite weighted disk certificate implication with arbitrary numbers of tests and terms, the tent averaging implication, the packing algebra, the two-phase scalar comparison and the tight benchmark comparison for four labels. Neither the external runner classifications nor the specific rational table are claimed as Lean-verified here.
