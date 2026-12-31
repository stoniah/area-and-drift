# A one-sided cost at every jump scale

Let $X$ be a real random jump and suppose
$$
 Z(t)=1-\mathbb E e^{-itX},\qquad |Z(t)|\le1\quad(t\in\mathbb R).
$$
The largest possible $\operatorname{Im} Z(1)$ is the [network constant](drift-proof.md) $\Gamma\simeq0.633545252$. Allowing negative jumps makes a substantial difference. If both signs are allowed, there is an exact optimizer with $|X|\le2\pi$ and mean zero. If $X$ is nonnegative, **every** optimizer must have a heavy upper tail at every sufficiently large scale. Such optimizers exist by [the one-sided construction](drift-causal.md).

**Proposed quantitative result.** Put
$$
 \delta=\Gamma-\operatorname{Im}Z(1),\quad
 \Delta=\delta+\Pr(X<0),\quad T(R)=\Pr(X>R),\quad
 s=\frac{2}{\pi}\arctan(39/20)<0.7 .
$$
There are universal $c>0$ and $0<\beta<s$ such that
$$
 T(L)+\Delta\ge c(R/L)^\beta [T(R)+\Delta]\qquad (0<R\le L).
 \tag{1}
$$
In particular $T(L)+\Delta\ge c' L^{-\beta}$ for $L\ge1$. Any exact optimizer with jumps bounded above by $L\ge1$ must make negative jumps with probability at least $c' L^{-\beta}$. Any nonnegative exact optimizer has infinite $\beta$ moment. The earlier corner obstruction only gave divergence at $\kappa=1/2+\arcsin(\Gamma)/\pi>0.71$. The new result also excludes large downward steps of the survival probability over short multiplicative ranges. No claim is made that the exponent is optimal.

## 1. Why both signs suffice on a bounded interval

Given any feasible circle angle $t\in[0,2\pi)$, take $X=t-2\pi$ with conditional probability $t/(2\pi)$ and $X=t$ otherwise. This preserves the circle law, sets the conditional mean to zero and works for any law passing the integer disk tests. Indeed, as a function of $t$, the conditional characteristic function at frequency $u$ is
$$
 e^{-iut}\left(1-\frac{t}{2\pi}+\frac{t}{2\pi}e^{2\pi i u}\right)
 =\sum_{j\in\mathbb Z}\operatorname{sinc}^2(\pi(u-j)) e^{-ijt}.
$$
Here $\operatorname{sinc}(x)=\sin(x)/x$ with value one at zero. Integrate the left side over one period against $e^{ijt}$ to get the coefficients, equivalently integrating a triangular hat on $[-2\pi,2\pi]$. They are absolutely summable and sum to one by evaluation at zero. Thus every real-frequency test is a convex combination of the integer tests. Using the maximizing circle law proves the assertion. This interpolation is the same elementary identity as in [the clock proof](drift-causal.md), with the roles of the variables exchanged.

## 2. Four simultaneous contacts

Write $J=\{1,2,4,6\}$. By the [contact theorem](drift-contacts.md) the maximizing circle law has $w_j=u_j+i b_j$ on the unit circle at these four frequencies. For any feasible jump, wrapping it onto the circle gives a feasible law of the same deficit. Hence
$$
 0\le 1-\operatorname{Re}(\overline{w_j} Z(j))\le C\delta,\qquad
 \mathbb E R_*(X)\le \delta . \tag{2}
$$
Here $R_*$ is the periodic nonnegative dual slack in [the support proof](drift-structure.md). The first inequality uses the **linear** losses in the dual, since each corresponding multiplier has a fixed positive lower bound. Keeping only the squared distances between moments would lose a power of $\delta$. The slack is continuous, with its zero set in $[0,\pi]$ modulo $2\pi$.

Write $\omega_j=\arg w_j$. With $q=39/20$ consider
$$
 P(t)=\sum_{j\in J}\sum_{\sigma=\pm1}
 \lambda_{j,\sigma}\,[\cos(jt+\omega_j)+\sigma q\sin(jt+\omega_j)] .
$$
Use these nonnegative weights in order $1,2,4,6$.
$$
 10000\lambda_{j,+}=(3123,867,786,440),\qquad
 10000\lambda_{j,-}=(0,3106,1207,470).
$$
Then
$$
 P(t)\ge 1/200\quad(0\le t\le\pi). \tag{3}
$$
For verification use the [sine intervals](drift_arc.py) for $2,4,6$ and the sharp bounds for $b_1=\Gamma$. Each $b_j$ is within $.00045$ of $.63355,.078,.146,.185$, respectively. Use the positive real components since $1-\operatorname{Re}\widehat\mu(j)\ge0$. The rational test replaces each $w_j$ by a center of Euclidean error at most $.0008$, producing total error below $.002$. For the centered polynomial substitute $e^{it}=(1-x+ix)^2/((1-x)^2+x^2)$ for $0\le x\le1$, subtract $.007$ and clear the positive denominator to power six. The [certificate](drift_tails.py) verifies positivity by degree-12 Bernstein subdivision. The weights were found by finite linear programming. The proof uses only the displayed weights.

By compactness and (2)–(3),
$$
 \Pr\big(P(X)<1/400\big)\le C\delta . \tag{4}
$$
Indeed $R_*$ has a strictly positive minimum on the closed set where $P\le1/400$ if it is nonempty.

## 3. Fractional differences detect the direction of a jump

For $h>0$ let
$$
 D(h)=\sum_{j,\sigma}\lambda_{j,\sigma}
 \operatorname{Re}\{\overline{w_j}(Z(j+\sigma h)-Z(j))\}.
$$
By the disk tests and (2), $D(h)\le C\delta$. Integrate against $h^{-1-s}$ from $\epsilon/R$ to infinity for a small fixed $\epsilon>0$. The resulting upper bound is $C_\epsilon R^s\delta$. Interchanging the truncated integral with expectation is safe since the integrand before weighting is bounded.

For fixed real $x$ the full integral uses the identity
$$
 \int_0^\infty(1-e^{-i\sigma h x})\frac{dh}{h^{1+s}}
 = c_s |x|^s(1+i\sigma q\,\operatorname{sgn}x),
 \qquad c_s=\frac{\Gamma_{\rm Euler}(1-s)}s\cos(\pi s/2)>0 .
$$
This follows by integrating the Laplace identity by parts for a positive argument, extending to the right half-plane and taking the boundary limit by dominated convergence. The factor $q=\tan(\pi s/2)$ explains the choice of exponent. For background on these transforms see [Pinelis on positive-part moments](https://arxiv.org/abs/1603.07365).

For $0<x\le R$ multiply by $\overline{w_j}e^{-ijx}$, take real parts and sum. The full value is $c_s x^s P(x)$. The omitted integral is bounded in absolute value by
$$
 x(\epsilon/R)^{1-s}/(1-s)\le x^s\epsilon^{1-s}/(1-s),
$$
since the weights sum to less than one. Fix $\epsilon$ so this error is at most $c_s x^s/800$. Outside the exceptional set in (4), the truncated value is therefore at least $c_s x^s/800$. On the exceptional set it is bounded below by $-C_\epsilon R^s$. For $x>R$ the same rough bound holds by integrating the constant two. For $x<0$ the lower bound is $-C_\epsilon\min(|x|,R)^s$, by also integrating $\min(h|x|,2)$ over the full half-line. At zero the contribution is zero.

Combining the lower and upper estimates, absorbing the exceptional probability from (4) and adding the positive tail term gives
$$
 H(R):=\mathbb E\min(X_+,R)^s
 \le K\left[R^s(T(R)+\delta)+\mathbb E\min(X_-,R)^s\right].
 \tag{5}
$$
Here $X_-=\max(-X,0)$ and we can enlarge the absolute constant $K$ to be at least one. No integrability assumption on $X$ was made. For example, an exact optimizer with finite $s$ moments must have $\mathbb E X_+^s\le K\mathbb E X_-^s$, by dominated convergence for $R^sT(R)$.

## 4. Why the exponent improves itself

Let $F(R)=H(R)+\Delta R^s$. The layer integral gives
$$
 F(R)=\int_0^R s u^{s-1}(T(u)+\Delta)\,du.
$$
By monotonicity and (5),
$$
 R^s(T(R)+\Delta)\le F(R)\le (K+1)R^s(T(R)+\Delta).
$$
Thus $F'(R)\ge s F(R)/((K+1)R)$ almost everywhere. By local absolute continuity $F(R)/R^{s/(K+1)}$ is nondecreasing. This gives (1) with $\beta=s-s/(K+1)$. Finally $\Gamma-\delta=\mathbb E\sin X\le1/4+T(1/4)+\Pr(X<0)$, so we can start at $R=1/4$ with a uniform lower bound.

## 5. Scope and checks

This argument applies to all probability laws obeying the real-frequency tests, including discrete nonnegative jump polynomials evaluated on the whole unit circle after frequency rescaling. An arbitrary exactly mixing Markov chain need not have this representation. The theorem does not sharpen the general lower bound for such chains in [the clock proof](drift-causal.md).

Run **python3 -S -W error -B drift_tails.py**. The upstream enclosures and contact proof are checked with **drift_bluestein.py**, **drift_arc.py** and **disk_active.py** in the same way. [Lean](FractionalTail.lean) checks eight steps including the projection-loss calculation and comparisons of truncated quantities. The integral transform, probability inequalities and asymptotic conclusions are hand arguments. Fractional moment formulas and hat interpolation are standard. The use of several simultaneous active Fourier constraints to force a scale-by-scale lower bound is the proposed advance. Priority is unverified.
