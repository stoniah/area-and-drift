# Can we recover the extremal law by locating a few zeros?

The sharp directed-network bound is a problem about a probability on a circle. We know the maximizing angle distribution is unique, but do not have an explicit formula. The unused integer tests mark where the Fourier inequalities are strict. Can we recover the distribution from this discrete information?

Here is a **conditional** reduction. Under full contact, knowing the unused orders leaves one unknown real zero per **even** gap between them. Each such zero obeys an integral equation involving only the resulting product. Any finite group of these equations has a nonsingular derivative at the correct solution when all other zeros are held fixed. This last assertion needs some care because the integrals defining the derivative change sign. A dual identity turns them into a positive quadratic form.

There is also an **unconditional** observation about actual jump lengths. Allowing even slightly more than one revolution in either direction produces arbitrarily many independent changes of the jump law with no change in the optimum, even keeping the conditional mean zero at each angle.

## 1. Recovering a law from zeros

Use the [angle formulation](drift-proof.md) and [notation of the lift problem](drift-modes.md). The optimal angle law has a density $f$ for $dm=dt/(2\pi)$ on $[0,T]$, $T<\pi$. Use the transform with sign $e^{-izt}$, line convolution with $dm$, and checks for reflection. Set
$$
 Z=1-\widehat f,\qquad P(z)=1-Z(z)Z(-z)=\widehat p(z),
 \qquad p=f+\check f-f*\check f .
$$
We have $P(0)=1$. On positive integers $P(n)\ge0$, with $S=\{n\ge1:P(n)>0\}$ starting at $3,5,7$. At one, $Z(1)=u_1+i\Gamma$ has unit modulus with $u_1>0$. The transform $P$ may be negative between integers.

Full contact means that the supporting inequality of some summable optimal dual holds with equality on **all** of $[0,T]$. We do not know if it holds. Under this assumption [the residue argument](drift-residues.md) and [interlacing](drift-interlace.md) give the full zero list. Between successive $m,n$ of $S$ with $n-m$ even, there is one extra zero $\omega\in(m,n)$ of $P$, possibly a second copy of a mandatory integer zero. Write $L$ for the set of their squares. It follows that
$$
 P(z)=\prod_{j\ge1,\ j\notin S}(1-z^2/j^2)
      \prod_{\lambda\in L}(1-z^2/\lambda). \tag{1}
$$
Indeed $P(\sqrt w)$ is entire of order at most $1/2$ by evenness and compact support. Hadamard factorization gives a genus-zero product and the normalization fixes the constant. The gap allocation also gives convergence directly.

A genuine $P$ determines $f$, even without full contact. For $y>0$,
$$
 1-\int e^{-yt} f(t)\,dm(t)=
 \exp\left\{\frac y{2\pi}\int_{\mathbb R}
        \frac{\log(1-P(x))}{x^2+y^2}\,dx\right\}. \tag{2}
$$
In the closed lower half-plane $Z$ is zero only at zero, by positivity, absolute continuity and the one-sided support. It is a simple zero by the positive mean. Also $Z\to1$ uniformly at infinity there, by approximation by step functions. Apply the Poisson formula to the bounded harmonic function $\log|Z(z)(z-i)/z|$. For the removed factor $z/(z-i)$ the same formula follows by first replacing $z$ in the numerator by $z-i\epsilon$ and then taking the limit, using integrability of the logarithm at zero. Since $Z(-iy)>0$ this proves (2). Integer $y$ and the total mass already determine the pushforward under $t\mapsto e^{-t}$ by polynomial approximation.

## 2. The equations for the extra zeros

For $\lambda\in L$ put
$$
 D_\lambda(x)=-\frac{x^2P(x)}{x^2-\lambda}.
$$
Use removable values, including at a doubled integer. This is the derivative of (1) with respect to $\log\lambda$. A proposed system at the true zeros is
$$
 \boxed{\int_0^\infty \frac{D_\lambda(x)}
     {(1-P(x))(x^2-1)}\,dx=0\qquad(\lambda\in L).} \tag{3}
$$

For any finite real linear combination $D=\sum c_\lambda D_\lambda$, there is a real zero-mass perturbation $r$ of the density on $[0,T]$ whose first variation of $P$ is $D$. With $h(t)=\int_0^t r(s)\,ds$ and dual multipliers $a_n$ the stronger claim is
$$
 \boxed{\frac{u_1}{\pi}\int_0^\infty
 \frac{D(x)^2}{(1-P(x))^2(x^2-1)}\,dx
 =\sum_{n\ge1}a_n|\widehat r(n)|^2
 \ \ge c\,\|h\|_{L^2(dm)}^2 .} \tag{4}
$$
Here $c>0$ is independent of the combination. Both integrals are ordinary convergent integrals. The zero at one and double vanishing at zero remove the apparent singularities. For the latter use $1-P(x)\sim (\int t f\,dm)^2 x^2$. Infinity presents no issue because $P$ is bounded on the line and tends to zero.

Consequently any finite principal Jacobian of the left sides in (3) in the variables $\log\lambda$ is positive definite at the solution. Indeed for different indices $\lambda,\mu$ the mixed derivative of $P$ is $x^4P/((x^2-\lambda)(x^2-\mu))$, a linear combination of $D_\lambda,D_\mu$ by partial fractions. The repeated derivative is $-D_\lambda$. Their contributions vanish by (3), leaving exactly the bilinear form of (4) up to a positive constant. The $D_\lambda$ are independent by division by $x^2P$ and residues. Differentiation for finitely many moving factors is valid locally. The product and its first two parameter derivatives are finite linear combinations of the original product and the corresponding single-factor changes. The same integrable bounds apply, with $1-P$ still bounded away from zero outside a neighborhood of zero and comparable to $x^2$ inside.

If only finitely many gaps have even length and $S$ is known, these equations thus isolate the true parameters locally. Neither finiteness nor the whole set $S$ is known. A spurious solution need not give a nonnegative density, a supporting dual, or the largest objective.

## 3. Proof of the identities

### Locally invertible autocorrelation map

Work with real $L^2$ densities on $[0,T]$ of integral one, allowing signs. The map
$$
 g\longmapsto p_g=g+\check g-g*\check g
$$
takes values in the even $L^2[-T,T]$ functions of integral one. Its derivative at $f$ is an isomorphism between the respective zero-integral spaces. To see this, integrate a proposed even output derivative $d$ from zero to $t$, obtaining an odd primitive $q$ vanishing at both ends. With $r=h'$ the proposed input derivative, the equation is
$$
 q=h-\check h-h*\check f+\check h*f ,
$$
where $h$ on the right is extended by zero from the positive interval. This follows by differentiation, including the sign change for the reflected functions. There are no boundary terms for zero endpoint values.

On the positive interval this is exactly $(I-K)h=q$ of [the lift inverse, §1](drift-modes.md). Its proof of injectivity applies. The operator $K$ is compact also on $H^1_0[0,T]$. Its derivative is the sum of two integral operators on $h'$ with bounded kernels,
$$
 (Kh)'(t)=\int_0^{T-t}\big[h'(t+s) f(s)+f(t+s)h'(s)\big]\,dm(s).
$$
This follows first on smooth functions with zero endpoints and then by density. The endpoint values of $Kh$ are zero and the derivative operators are Hilbert–Schmidt. Thus the compact operator alternative gives the desired inverse with bounded norm. The map is polynomial and continuous by the convolution bounds on a finite interval, so the Banach inverse function theorem applies.

For a single $\lambda$ the odd primitive is the odd extension of
$$
 q_\lambda(t)=\int_t^T\cos(\sqrt\lambda(s-t))p(s)\,ds .
$$
It vanishes at zero and $T$ and belongs to $H^1_0$ on the positive interval. As in [the mode calculation](drift-modes.md), $-i\widehat q_\lambda=zP(z)/(z^2-\lambda)$, so $\widehat{q_\lambda'}=D_\lambda$. This proves the asserted solvability. In particular for the combination with transform $D$ we can take a smooth curve of real signed densities $g_s$, $g_0=f$, $g'_0=r$, with **exact** transformed output $P_s=P+sD$.

### Why the objective is stationary even with signed variations

Let $Z_s=1-\widehat g_s$. At every order with $a_n>0$ the zero $P(n)=0$ persists, since the extra factors can be removed without losing the mandatory zeros. Thus $|Z_s(n)|=|Z(n)|=1$. The [dual contact identity](drift-unique.md) integrated against $g_s-f$ gives
$$
 \operatorname{Im} Z_s(1)-\Gamma
 =\sum_{n\ge1} a_n\operatorname{Re}\big(\overline{Z(n)}(Z_s(n)-Z(n))\big)
 =-\tfrac12\sum_{n\ge1}a_n|Z_s(n)-Z(n)|^2. \tag{5}
$$
The equality on the entire support interval is essential for this step. No optimality assumption for signed densities is being made.

Write $\theta_s=\arg Z_s(1)$ continuously near $s=0$. Since $|Z_s(1)|=1$ and $u_1>0$, (5) gives $\theta'_0=0$ and $-u_1\theta''_0=\sum a_n|\widehat r(n)|^2$. Summability and differentiability in $L^1$ justify the derivatives. In particular $\widehat r(1)=0$. Since $\widehat r(n)=in\widehat h(n)$, the short-arc sampling inequality in [the uniqueness proof, §§3–4](drift-unique.md) bounds this sum below by $c\|h\|_2^2$. The set of nonzero indices with $n^2a_{|n|}$ uniformly bounded below meets every sufficiently distant consecutive pair. Here $h$ is real and supported on an interval shorter than $\pi$.

### Recovering the argument

The function $W_s=\log(Z_s/Z)$ is analytic in the lower half-plane and continuous on the boundary including zero. Indeed $Z_s/Z$ is uniformly close to one there for small $s$, using equal mass and the first-order bound on the transform difference at zero. At infinity $W_s\to0$ uniformly by the same step approximation as before. Cauchy's formula on a lower semicircle indented at one gives
$$
 \theta_s-\theta_0=\frac1\pi\int_0^\infty
     \frac{\log(1-sD(x)/(1-P(x)))}{x^2-1}\,dx.
$$
In detail the indentation contributes $i\pi W_s(1)$. Take real parts of the contour identity and combine the two halves using evenness of $\operatorname{Re}W_s=\tfrac12\log((1-P_s)/(1-P))$. Differentiating twice gives (3) and (4).

## 4. A separate fact about jumps exceeding one turn

Let $X$ have the [centered lift](drift-tails.md) of $f$. Conditional on angle $t$ it takes values $t,t-2\pi$ with mean zero. These probabilities are forced if $|X|\le2\pi$ and the conditional mean is zero, since there are only two representatives almost everywhere.

For **every** $R>2\pi$ the centered condition instead allows an infinite-dimensional convex set of optimum laws on $[-R,R]$. Take a nonnegative smooth bump $b$ compactly supported inside $(0,R-2\pi)$ where $f>0$ and both centered densities are positive. Such a short interval exists near zero. Move density $2\epsilon b$ from the central copy to equal parts on $t-2\pi$ and $t+2\pi$. This preserves the angles and conditional means and gives a probability for small positive $\epsilon$. The change to $1-\mathbb E e^{-ixX}$ is
$$
 4\epsilon \sin^2(\pi x)\widehat b(x).
$$
The original squared disk slack is at least $\operatorname{sinc}^2(\pi x)$ by [the interpolation estimate](drift-modes.md). Since $\widehat b=O((1+x^2)^{-1})$, the change in the complex value is at most one quarter of this slack for sufficiently small $\epsilon$. A displacement of modulus $d\le P_0/4$ costs at most $2d+d^2\le P_0$ for slack $P_0\in[0,1]$. Thus every real disk still holds. Disjoint bumps give arbitrarily many independent changes, and convex combinations remain feasible. This argument leaves unrestricted conditional means at exactly one turn and [the minimum radius](drift-reach.md) unresolved.

## 5. Scope and verification

Minimum-phase recovery is classical. Compare [Huang, Eldar and Sidiropoulos](https://arxiv.org/abs/1603.05215) for finite signals. Here the proposed contribution is the combination of the parity allocation, the exact signed local inverse and the positive curvature identity at the optimum. The numerical range reduction and different matrix normalizations are discussed in [the network proof](drift-proof.md). No priority claim is made.

These are hand proofs using earlier estimates, some computer-assisted. [PhaseInverse.lean](PhaseInverse.lean) checks eight algebraic steps including the finite contact identity, signs, strict positivity implication and splitting bounds. It does not formalize the complex analysis, operator inverse or sampling argument.

Run **OPENBLAS_NUM_THREADS=1 python3 -B -W error drift_inverse.py** with NumPy 2.2.5 and SciPy 1.15.3. [The script](drift_inverse.py) uses the [same rounded proxy](drift_modes.py), midpoint quadrature and the finite dual weights. For the first two candidate modes on 1,024 subintervals, frequency cutoff 192 and step $1/32$, the two curvature matrices agree within $1.1\cdot10^{-5}$ relative Frobenius distance. The eigenvalues are about $0.001625,0.01750$. The proxy does not satisfy the exact vanishing identities. This is a diagnostic of signs, scale and factors of two. It cannot certify full contact or locate the true zeros.
