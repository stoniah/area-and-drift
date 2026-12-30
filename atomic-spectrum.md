# An exact atomic condition for quadratic two-dimensional area

**What it determines.** Suppose area comes from a positive definite quadratic form on bivectors. To test the atomic condition, which quantifies over *all probability distributions of planes*, it suffices to check pairs. In fact it suffices to look for two planes with the same projection kernel. The four-dimensional eigenvalue test for area-decreasing projection decides this. There is also a precise distinction between positivity and uniform quadratic positivity.

The proof below is by hand. The extension from area contraction to the scalar atomic condition is the substantive step. The necessity uses an existing injectivity theorem and elementary first variation. See [the projection criterion](area.md) for the Hodge coordinates and [the first variation formula](atomic.md) for the normalization.

## Statement

Let $G$ be a positive definite inner product on $\Lambda^2\mathbb R^n$, $n\ge4$. For a nonzero simple bivector $s$ spanning $S$ write $F(S)=\sqrt{G(s,s)}/|s|$. Denote by $P_S$ the projection onto $S$ whose transpose represents the normalized first variation of $F$. Thus
$$
 \operatorname{tr}(P_S L)=G(s,K_Ls)/G(s,s),\qquad
 K_L(u\wedge v)=Lu\wedge v+u\wedge Lv .
$$
For each four-space let $D$ be the restriction of $G$ in orthonormal exterior coordinates. Let $\lambda_1\le\lambda_2\le\lambda_3$ and $\mu_1\le\mu_2\le\mu_3$ be the positive eigenvalues and the magnitudes of the negative eigenvalues of $D^{1/2}*D^{1/2}$, respectively. All six numbers are positive.

**Theorem.** For these areas the following are equivalent.

* The atomic condition AC.
* The exposed condition EC.
* The scalar atomic condition SAC, namely $\operatorname{tr}(P_S(I-P_T))>0$ whenever $S\ne T$.
* Distinct planes have distinct kernels $\ker P_T$.
* Every plane admits a linear projection nonincreasing for this area on simple inputs.
* On every four-space,
$$
 \max(\lambda_3-\lambda_1,\mu_3-\mu_1)\le\lambda_1+\mu_1.
$$

Moreover the uniform scalar atomic condition USAC and the quadratic exposed condition QEC are each equivalent to **strict** inequality on every four-space. USAC asks for a positive constant times squared distance between the orthogonal projections in the scalar inequality. We use [Jakimiuk, Kolasiński and Leśniak, hereafter JKL, Definitions 4.3, 4.9, 4.11, 9.3 and Remark 9.4](https://arxiv.org/pdf/2607.22782v1). The uniform estimate is of interest for regularity, see [De Rosa, Firester and Tsiamis, Theorem 1.1](https://arxiv.org/abs/2609.20459). We make no new regularity claim.

## 1. Necessity and first variation

The implications SAC implies EC implies AC are in JKL 4.13 and 4.18. AC forces distinct kernels by JKL 4.7. Indeed, if two projections have the same kernel $K$, each is the identity modulo $K$ and kills $K$. Their average is another projection of rank two. Its transpose is a forbidden average in AC part (b).

For a target $T$ represented by $t$, set $d=G(t,t)$. In the notation of [Section 1 of the area proof](area.md), the unique simple covector $y$ with $y(t)=d$ and $y=G(t,\cdot)$ on the cone tangent gives precisely $\Lambda^2P_T=t\,y^\top/d$. To verify this, use the projection $P$ defined by that covector. For a variation $K_Lt$ the coefficient of $\Lambda^2 P(K_Lt)$ along $t$ is the trace of $PL$ on the target, equal to $\operatorname{tr}(PL)$. Thus $P=P_T$ by the trace identity. Its kernel is the annihilator of $y$, meaning the common kernel of the two wedge factors.

If a fixed simple objective $A$ has two distinct positive stationary planes for $A(s)^2/G(s,s)$, both projections therefore have kernel equal to the annihilator of $A$. Conversely a common kernel fixes $A$ up to scale. The characterization in [area.md](area.md) now gives necessity of the eigenvalue test and the equivalence with area contraction. This identifies the obstruction causing failure of AC part (b). It is distinct from the rank drop in [the four-plane example](atomic.md).

## 2. First variation in the shifted metric

Assume the weak eigenvalue test. Given $S,T$ choose a four-space containing both. The canonical projection for a plane in this space is the restriction of its ambient projection, since the simple first variation covector restricts and still attains $d$. The product $P_S(I-P_T)$ maps into the four-space, so its trace can be taken there.

Use the coordinates in [Section 2 of the area proof](area.md) with $J=\operatorname{diag}(I_3,-I_3)$ for the wedge pairing. Divide the form by $\lambda_1+\mu_1$. Write $x=(u,v)$ for the target in these coordinates, $\|u\|=\|v\|=1$. The proof there produces a diagonal matrix $H$ with nonnegative blocks
$$
 a_i\in[\tau,1+\tau],\qquad b_i\in[1-\tau,2-\tau],\quad 0\le\tau\le1,
$$
which agrees with the scaled form on simple vectors, and maps $x$ to the scaled simple covector $y=Hx$. In particular $y^\top J y=0$, so
$$
 m=\sum u_i^2 a_i^2=\sum v_i^2 b_i^2,\qquad d=x^\top Hx>0.
$$
Write $s$ for a bivector of $S$ in the same coordinates. The shift by a multiple of $J$ changes neither the area nor its variation on simple inputs.

There is an exact identity
$$
 K_{I-P_T}=I-\frac{xy^\top}{d}+\frac{Jy\,x^\top J}{d}.
$$
Indeed, on the splitting $T\oplus\ker P_T$, this derivation has eigenvalues $0,1,2$ on the three exterior blocks with zero, one or two kernel factors. The two rank-one operators are the projections onto the first and last blocks. For the last, $Jy$ spans the exterior square of the kernel by wedge duality and $x^\top J$ kills the first and mixed blocks. Its value at $Jy$ is $d$. These facts are preserved by the change of coordinates carrying the wedge pairing to $J$.

Put $w=s-x(y^\top s)/d$. Since $x^\top H w=0$, $x^\top J x=y^\top J y=0$, the trace numerator becomes
$$
 s^\top H K_{I-P_T}s=w^\top Hw+
 \frac{(w^\top Jx)(w^\top H Jy)}d .
$$
If $H$ is singular, $x$ has no component in its kernel. For example, at $\tau=0$ the two second moments force $a_i=1$ wherever $u_i\ne0$ and $b_i=1$ wherever $v_i\ne0$. At $\tau=1$ the roles reverse. Below, inverse powers vanish on the kernel.

Let $B=x^\top H^\dagger x$ and $C=x^\top H^3 x$. In the variable $H^{1/2}w$, the two linear factors have representing vectors $H^{\dagger/2}Jx$ and $H^{1/2}Jy$ with squared norms $B,C$ and inner product $d$. Their product is bounded below by $(d-\sqrt{BC})w^\top Hw/2$. This follows by rescaling the two vectors to equal length, expanding the product as a difference of two squares and using Cauchy–Schwarz on the difference. Consequently
$$
 \operatorname{tr}(P_S(I-P_T))\ \ge\
 \frac{3-\sqrt{BC}/d}{2}\frac{w^\top Hw}{s^\top Hs}.
$$

## 3. Why the mixed term cannot reverse the sign

Regard the two blocks as random variables $a,b$ with probabilities $u_i^2,v_i^2$ respectively. Interchange the blocks to take $0\le t=\tau\le1/2$. We prove $BC/d^2\le27/4<9$. For $t=0$ both variables equal one almost surely. For $t>0$:

1. $C\le3m$ by $a^3\le(1+t)a^2$ and $b^3\le(2-t)b^2$.
2. On $[t,t+1]$ one has $(1+2t)a\ge a^2+t(1+t)$, and likewise for $b$ with $t$ replaced by $1-t$. Thus
$$
 d\ge m\left(\frac1{1+2t}+\frac1{3-2t}\right)
 +\frac{t(1+t)}{1+2t}+\frac{(1-t)(2-t)}{3-2t}
 \ge m+\tfrac23.
$$
The coefficient of $m$ is at least one by the arithmetic-harmonic mean inequality. The constant term is concave in $t$ on $[0,1]$ and takes value $2/3$ at both ends. Hence $d^2\ge8m/3$.
3. By the secant bound for $z\mapsto z^{-1/2}$ on $[t^2,(1+t)^2]$,
$$
 \mathbb E(1/a)\le\frac{1+3t+3t^2-m}{t(1+t)(1+2t)}
 \le\frac{5+2t}{(1+t)(1+2t)}
$$
since $m\ge(1-t)^2$. Adding $1/(1-t)$ to the last expression gives at most six. Clearing the positive denominator leaves $6t(2-t-2t^2)\ge0$. This proves $B\le6$.

Combining gives the desired bound. Finally $w^\top Hw$ is positive on distinct planes. Otherwise $s$ differs from a multiple of $x$ only in the kernel of $H$. At a singular endpoint this increases the squared norm of just one block by the squared length of the kernel contribution. Simplicity rules it out. This proves SAC even on the spectral boundary.

## 4. Uniformity and its loss

If the test is strict everywhere then every shifted $H$ is positive definite, since neither endpoint multiplier is possible. Uniformity follows by compactness. Explicitly, in orthonormal four-frames the restrictions are a compact family bounded above and below by positive multiples of the identity. The eigenbases, normalized target blocks and multipliers satisfying the stated equalities form a closed subset of compact parameter sets. All coordinate changes and their inverses are uniformly bounded. A sequence of smallest shifted eigenvalues tending to zero would attain a forbidden endpoint in the limit. In original Euclidean coordinates this gives
$$
 \frac{w^\top Hw}{s^\top Hs}\ \ge\ c\,\frac{\operatorname{dist}(s,\mathbb R x)^2}{|s|^2}
$$
where $x,s$ on the right are understood in the original coordinates and $c>0$ is uniform. For principal angles $\alpha,\beta$, the last ratio is $1-\cos^2\alpha\cos^2\beta$, at least one quarter of squared Frobenius distance between the orthogonal projections. This proves USAC, hence QEC by JKL 9.4.

Conversely, QEC implies AC by JKL 9.7. At equality in the spectral test pick a four-space and, interchanging the blocks if needed, a top unit direction $u$ in the first block, a bottom unit direction $v$ in the second, and a perpendicular bottom unit direction $u_0$ in the first. With the normalization in Section 2 take $\tau=0$, $x=(u,v)$ and $x(\theta)=(u\cos\theta+u_0\sin\theta,v)$. Now $Hx=x$ and $Hx'(0)=0$. The normalized support at $x$ is $y=Hx$. The shifted squared error
$$
 x(\theta)^\top Hx(\theta)-\frac{(y^\top x(\theta))^2}{d}
 =1+\cos^2\theta-\frac{(1+\cos\theta)^2}{2}
 =\tfrac12(1-\cos\theta)^2
$$
is fourth order. This calculation is in the chosen four-space.

To rule out **all** ambient QEC witnesses, use the splitting $T\oplus K$ with $K=\ker P_T$ in the full ambient space. Parametrize nearby planes by graphs of maps $X:T\to K$. Let $f(X)$ be the logarithm of the area of the two graph lifts of a fixed basis of $T$. Since the canonical projection contracts area, $f$ has a minimum at zero. The curve above gives $X(\theta)=\theta V+O(\theta^2)$ with $V\ne0$, since its projective bivector has nonzero derivative. Graph lifts rescale $x(\theta)$ to have constant pairing with $y$ on the four-space (the restriction of the ambient simple support). The factor stays bounded above and away from zero. The fourth-order calculation thus gives $f(X(\theta))-f(0)=O(\theta^4)$. Positive semidefiniteness of the **ambient** Hessian now implies $D^2f(0)[V,\cdot]=0$, so $Df(X(\theta))=O(\theta^2)$.

In JKL 9.3 set $L=N(T)^\top$. The two annihilation conditions give $LP_T=P_TL=0$, so $L$ kills $T$ and maps into $K$. Its action on the graph lifts varies the graph by $LX$. Consequently
$$
 P_{S(\theta)}:N(T)=\operatorname{tr}(P_{S(\theta)}L)
 = Df(X(\theta))[LX(\theta)]=O(\theta^3),
$$
contradicting the QEC lower bound of order $\theta^2$. This uses the Hessian on all graph directions, avoiding any assumption that $L$ preserves the chosen four-space.

**Scope.** This is an exact characterization for positive definite quadratic two-areas, a special case of JKL Questions 11.2 and 11.6. It applies to any norm agreeing with such an area on simple inputs because the first variation depends only on the restriction. It neither equates AC and EC for general integrands nor requires the original ellipsoid to be totally convex on the full exterior space. The stationary-plane criterion, the implication from it to SAC and the classification at the boundary are proposed results. Priority remains to be established.

**Reproduction.** [SpectrumAC.lean](SpectrumAC.lean) checks scalar chord and moment estimates, the sign consequence of the mixed-term bound and the boundary identity. The trace reduction, compactness and geometric arguments are outside Lean. [Numerical stress test](atomic_spectral_test.py) compares independent ambient and shifted-coordinate calculations on 7,364 synthetic pairs, including both endpoint directions, and checks the sign and fourth-order transition for the classical example. Seed 349123. These samples are evidence only.
