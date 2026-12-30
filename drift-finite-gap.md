# Every finite graph parameter forces a gap on both sides

**Proposed structural result for the unsolved regime.** In [the graph problem](drift-graph.md) put $a=1/t$, $M=1-a$, $2\le t<\infty$ and $y=\gamma(M)$. Take any maximizing law $\mu$ with the positive orientation. Write $\mu=a\delta_0+\sigma$. The remaining measure $\sigma$ has mass $M$ by strict increase of $\gamma$.

1. All its angles lie strictly between zero and $\pi$, with a quantitative gap at **both** ends. In fact, for every angle $x$ in its support,
$$
 \sin x\ \ge\ \frac{\Gamma-y}{a(1+\sqrt2\,y)}>0 .
$$
2. At least $a$ of the original probability, in addition to the forced atom, is singular with respect to length. If the optimizer has infinite support, infinitely many disk inequalities are exact equalities. For finite support there are arbitrarily high orders arbitrarily close to equality.
3. For $t>t_*$, the first-disk crossing in [the chord theorem](drift-chord.md), the distribution of nonzero angles must be asymmetric. More precisely
$$
 \int\cos x\,d\sigma(x)\ \ge\ M-\sqrt{1-y^2}\ >\ M-(1-1/t_*) .
$$
Thus the angle distribution must lean toward shorter steps in this specific cosine sense. A symmetric solution of the chord problem cannot be continued through the transition.

These are restrictions on every optimizer. They leave its formula and finite attainment for $t>t_*$ unresolved. In particular a singular component could be either atomic or singular continuous.

## 1. The dual at positive prescribed mass

Parameterize the problem by nonnegative measures $\tau$ of mass $M$ without further restrictions on where they put mass. Impose
$$
 |z_j(\tau)|\le1,\qquad z_j(\tau)=\int(1-e^{-ijx})\,d\tau(x).
$$
Adding $a\delta_0$ recovers the probability. Write $z_j(\sigma)=u_j+i b_j$. There is a nonnegative summable sequence $\lambda_j$, supported at $|z_j(\sigma)|=1$, and a scalar $h$ with
$$
 hM+\sum_{j\ge1}\lambda_j=y,\qquad
 R(x)=h+\sum_{j\ge1}\lambda_j[u_j(1-\cos jx)+b_j\sin jx]-\sin x\ge0. \tag{1}
$$
This continuous function vanishes on the support of $\sigma$.

Here are the changes to [the unrestricted dual argument](drift-nonattainment.md). For the first $N$ tests separate the compact convex moment set for mass $M$ from the product of open disks and scores above the optimum $y_N$. The coefficient of the score can be normalized to one by testing $M\delta_0$. With complex multipliers $v_j$ the resulting bound is
$$
 \sin x\le h_N+\sum_{j=1}^N \operatorname{Re}(\overline{v_j}(1-e^{-ijx})),\qquad
 h_N=(y_N-\sum|v_j|)/M\ge0,
$$
by testing $M\delta_x$ and then $x=0$. Along a coordinatewise convergent subsequence the constant term on the right is
$$
 y_N/M-\sum (|v_j|/M-\operatorname{Re}v_j).
$$
Each loss is nonnegative. Integrate first against translated Fejér kernels so only finitely many oscillatory coefficients enter. Fatou and nested compactness, giving $y_N\downarrow y$, yield the limiting inequality with $h=(y-\sum|v_j|)/M$. Then take the kernel orders to infinity by absolute summability. Integrating against $\sigma$ forces equality and $v_j=|v_j|z_j(\sigma)$ at nonzero multipliers. This proves (1) with $\lambda_j=|v_j|$.

Apply (1) instead to any residual of mass $M'$ to see that $h$ is a supporting slope for $\gamma$. In particular $h\ge(\Gamma-y)/a>0$, using [nonattainment with positive atom](drift-nonattainment.md). The same dual works simultaneously for every maximizer at $M$.

## 2. Why the support stays in the upper half

Translate the **residual** $\sigma$ by $s$ and $-s$, integrate $R$ against the average and subtract its integral against $\sigma$. By (1) this gives
$$
 0\le y(1-\cos s)-
 \sum_j\lambda_j(1-Mu_j)(1-\cos js).
$$
Indeed the $j$th cosine integral is $M-u_j$ and the sine integral is $b_j$. The active coefficient is $u_j(M-u_j)-b_j^2=Mu_j-1$. Dividing by $1-\cos s$ and using Fatou at zero proves
$$
 \sum_j j^2\lambda_j(1-Mu_j)\le y . \tag{2}
$$
Since $1-Mu_j\ge a>0$, the dual function is twice continuously differentiable. This contrasts with the cusp in the [unrestricted dual](drift-structure.md).

By $b_j^2=1-u_j^2\le 2(1-Mu_j)$ on active indices and Cauchy–Schwarz,
$$
 \sum_j j\lambda_j|b_j|\le\sqrt{2y\sum_j\lambda_j}\le\sqrt2\,y<1 ,
$$
where $y\le2/\pi$ by the chord bound. The sine addition formula gives $|\sin jx|\le j|\sin x|$, and $u_j\ge0$. Thus $R(x)\ge h-\sin x-\sqrt2\,y|\sin x|$. At a support point this forces the claimed lower bound. More generally, if a feasible measure has residual mass $M$ and score deficit $\delta$, its residual mass on $\sin x\le0$ is at most $\delta/h$, including any extra atom at the origin.

## 3. Singularity and the transition

If there are only finitely many active disks then $R$ is a trigonometric polynomial with $R(0)=h>0$, so has finitely many zeros. This would make $\sigma$ a finite sum of atoms. Conversely a finitely supported law need not repeat exactly at arbitrarily large frequencies if its angles are irrational, so this observation alone does **not** prove infinitely many equalities. We give the precise alternative below.

For infinite support, there must be infinitely many nonzero multipliers, by the polynomial argument. On every active frequency,
$$
 |\widehat\sigma(j)|=|M-z_j(\sigma)|\ge1-M=a.
$$
Write $\sigma$ as its absolutely continuous and singular parts. By the Riemann–Lebesgue lemma the first transform tends to zero, so the second part has mass at least $a$. For finite support the singular mass is already $M\ge a$. In that case there are arbitrarily high frequencies approaching equality, by simultaneous recurrence of the finite list of phases applied to any active frequency. If there are no active frequencies, (1) forces support at $\pi/2$ and $2M\le1$ by the second disk, which itself then binds. For rational angles there is exact periodic repetition.

Finally $u_1=M-\int\cos x\,d\sigma(x)\le\sqrt{1-y^2}$. Strict increase of $y$ and equality at the transition give the last assertion of the statement.

[FiniteGap.lean](FiniteGap.lean) checks three scalar implications for the translated frequency coefficient, the sign and size of the sine at support points and the strict first-mode inequality. Dual existence, the limiting arguments, the mass estimate and recurrence are hand proofs. Priority remains unverified.
