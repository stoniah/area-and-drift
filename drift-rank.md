# How many integer relations must the optimal jumps obey?

In a rotation-efficient network, can one choose three jump lengths without locking all three to a common clock? The answer in the limiting [line problem](drift-resonance.md) is **no**. The disk condition by itself would only force one integer relation. Optimality forces at least two as soon as there are three or more distinct jumps. Away from the [odd resonances](drift-two.md) this leaves a countable search over integer patterns for any three-jump formula. The scale and weights are still real variables.

## 1. Statement

Let $1/2<M<1$, and maximize $\int f\,d\sigma$, where $f(x)=2x-x^2$, over positive measures of mass at most $M$ with
$$
 z(t)=\int(1-e^{-itx})\,d\sigma(x),\qquad |z(t)|\le 1\quad (t\in\mathbb R).
$$
Write $C=C(M)$ for the maximum. This gives the sharp constant $2C$ in the [network rotation bound](drift-global.md). Recall that every optimizer has mass $M$, no atom at zero and compact support in $[-1,3]$. Also $1/2<C<2/\pi$.

**Theorem.** Every optimizer has support in a compact subinterval of the positive half-line, bounded away from zero as in (3) below. At least $1-M$ of its mass is singular with respect to length. If the support is infinite, then infinitely many distinct positive frequencies give exact equality in the disk test. If the support consists of $n\ge3$ points, then
$$
 \dim_{\mathbb Q}\operatorname{span}_{\mathbb Q}\{x_1,\ldots,x_n\}\le n-2.
$$
In particular any three-point optimizer has lengths $d k_i$ with $d>0$ and positive integers $k_i$. One or two points at these caps are already classified in [the two-jump theorem](drift-two.md).

## 2. A dual certificate at actual frequencies

A near contact along a sequence tending to infinity cannot replace all true contacts. More precisely, for each optimizer there is a certificate
$$
 R(x)=h+\sum_j \lambda_j [u_j(1-\cos t_jx)+b_j\sin t_j x]-f(x)\ge0,\quad
 hM+\sum_j\lambda_j=C , \tag{1}
$$
where $h>0$, $\lambda_j>0$, $t_j>0$, $u_j+ib_j=z(t_j)$ has modulus one, and $R$ vanishes on the whole support. The same certificate works for every optimizer at this cap.

Here are details since all real frequencies are constrained. Work on $K=[-4,6]$, taking exact mass $M$ by padding at zero. This loses no optimum by [the compactness reduction](drift-resonance.md). Exhaust a countable dense set of positive frequencies by finite sets. By weak compactness and continuity of each test their optima $C_N$ decrease to $C$. Separate the compact convex moment image at mass $M$ from the product of open unit disks and the open score interval $(C_N,\infty)$. The score coefficient is nonzero since $M\delta_0$ puts every disk strictly inside. Testing the separating inequality on $M\delta_x$ gives
$$
 f(x)\le C_N/M+\int\left(\operatorname{Re}[\bar w(1-e^{-itx})]-1/M\right)d\nu_N(t,w)
$$
on $K$, with $\nu_N$ positive and finite on the test frequencies times unit directions. The weight of each test is the modulus of its complex multiplier. At zero this gives $\|\nu_N\|\le C_N$.

Pass to a weak limit on $[0,\infty]\times S^1$. Integrate the inequality first against any nonnegative smooth test density in the interior of $K$. The oscillatory term then extends continuously by zero at infinity by Riemann–Lebesgue. Mass there contributes at most $(1-1/M)$ times that mass per unit integral, strictly negative. Mass at frequency zero contributes $-1/M$ per unit mass. Discard both, keeping the slack in mind. The remaining finite measure gives a continuous bound, so it holds pointwise on $K$, including endpoints. Integrating against the optimizer forces zero discarded mass and $\operatorname{Re}(\bar w z(t))=1$ almost everywhere. Set $h=(C-\|\nu\|)/M$. Since $|z|^2-1$ is real analytic and negative at zero, contacts form a discrete set. This gives (1). Outside $K$ the right side majorizing $f$ is at least $-2C$, enough there. The bound at mass one gives $h\ge(2/\pi-C)/(1-M)>0$.

## 3. Where the jumps can lie

Translate the optimizer by $\pm s$, average and integrate (1). Subtract its equality at $s=0$. As in the [periodic case](drift-finite-gap.md) the cost of the translation bounds
$$
 \sum_j\lambda_j (1-Mu_j)(1-\cos t_js)\le M s^2,\qquad
 \sum_j\lambda_j t_j^2(1-Mu_j)\le2M . \tag{2}
$$
The second assertion follows by Fatou. In particular $R$ is twice continuously differentiable. Since $b_j^2\le2(1-Mu_j)$, Cauchy gives $\sum\lambda_j t_j|b_j|\le2\sqrt{MC}<2$. Also $u_j\ge0$. At a support point,
$$
 2x-x^2\ \ge\ h-2\sqrt{MC}\,|x|,\qquad
 x>0,\qquad x\ge h/(2+2\sqrt{MC}). \tag{3}
$$
The earlier compact bound $x\le3$ suffices for the right endpoint.

If only finitely many tests occur, $R$ is analytic and nonzero since $R(0)=h$. Its zeros in $K$ are finite. Otherwise there are exact contacts with $t_j\to\infty$ and $|\widehat\sigma(t_j)|\ge1-M$. Riemann–Lebesgue implies the singular mass claim in this case, and the finite support case is immediate.

An important extra observation is that **one positive test in the certificate permits at most two support points**. Up to constants and a change of variable the contact maximization is that of $-a y^2+\cos(y-\phi)$ on the real axis, $a>0$, centered at $y=0$. Reduce to $[-\pi,\pi]$ by periodicity and quadratic loss. On this interval three distinct global maxima would force at least five distinct zeros of the derivative by Rolle, since the endpoints are also interior points of the original line. Hence there would be at least four distinct zeros of $-2a-\cos(y-\phi)$ in the open interval, impossible. With no tests there is at most one maximizer.

## 4. A phase lemma

Suppose $n\ge3$, $p_i>0$, $\sum p_i=1$ and the nonzero distinct $x_i$ have rational rank $n-1$. There is one primitive relation $m\cdot x=0$. The closure of $(t x_i\bmod 2\pi)_i$ is exactly the subtorus $m\cdot\theta=0\bmod 2\pi$ by Kronecker's theorem. For feasibility at mass $M>1/2$, $\sum m_i$ must be odd or all phases could approach $\pi$ together.

**Claim.** On this torus the maximizers of $|1-\sum p_i e^{-i\theta_i}|$ form just one conjugate pair, allowing coincidence.

Project onto a unit direction $e^{i\gamma}$. Put $\theta_i=\pi-\gamma-\alpha_i$. The objective becomes $\cos\gamma+\sum p_i\cos\alpha_i$ and the constraint becomes
$$
 (\sum m_i)\gamma+\sum m_i\alpha_i=\pi\bmod 2\pi .
$$
A zero coefficient forces the corresponding maximizing angle to be zero. Flip signs of the other angles as necessary. This reduces to maximizing $\sum b_j\cos v_j$ for $b_j>0$ under $\sum n_j v_j=\pi\bmod 2\pi$, with positive integer $n_j$. There are at least three remaining terms, since at least two entries of $m$ are nonzero and the direction term remains.

Use representatives in $[-\pi,\pi]$. Since $\sum n_j |v_j|\ge\pi$, replacing the angles by their magnitudes scaled down to equality would strictly improve the value unless equality already held. Thus up to simultaneous sign all angles are nonnegative and their weighted sum is $\pi$. The first variation on the smooth torus gives $b_j\sin v_j=c n_j$ for a common $c\ge0$.

If a maximum has $c=0$, a single angle $v_j=\pi$ with $n_j=1$ occurs. Second variation at this point requires
$$
 b_j\sum_{i\ne j} n_i^2/b_i\le1
$$
by varying the other angles proportionally to $n_i/b_i$. This index is unique since there are at least two other terms. It precludes a solution with $c>0$, as such a solution would have
$$
 c/b_j=\sin v_j=\sin\Big(\sum_{i\ne j} n_i v_i\Big)
 <\sum_{i\ne j} n_i\sin v_i=c\sum_{i\ne j}n_i^2/b_i.
$$

For two positive solutions $u,v$ with $c_u<c_v$, an index $j$ has $u_j>v_j$, so $u_j>\pi/2$ and $n_j=1$. Put $k=c_u/c_v$. On $[0,\pi]$ the function $F(x)=\arcsin(k\sin x)$ is strictly concave since
$$
 F''(x)=-k(1-k^2)\sin(x)/(1-k^2\sin^2 x)^{3/2}.
$$
Hence $F(0)=0$ gives strict subadditivity for positive summands totalling at most $\pi$. But all $u_i$ other than $u_j$ are acute, giving
$$
 \pi-u_j=F(\pi-v_j)=F\Big(\sum_{i\ne j}n_i v_i\Big)
 <\sum_{i\ne j}n_i F(v_i)=\pi-u_j.
$$
Finally equal positive multipliers give the same acute representatives. A choice of supplement above $\pi/2$ would have coefficient one and replaces an acute angle equal to the sum of all the others. At most one angle can do this, and a genuine replacement changes the total, so there is no ambiguity. This proves the claim.

## 5. Conclusion

Rational rank $n$ would allow all phases to approach $\pi$. Rank $n-1$ with $n\ge3$ gives rational rank at least two, so $t\mapsto (t x_i\bmod 2\pi)_i$ has no nonzero period. By the phase lemma only one positive real time could possibly attain the disk maximum. By (1) and the one-test observation this forces at most two jumps. The contradiction proves the rank assertion.

The argument only uses a single integer relation in the excluded case. With several relations a constrained trigonometric sum can have several distinct conjugacy classes of maximizers. Nothing here proves commensurability for four or more atoms, nor existence of a three-point optimizer. A [separate construction](drift-even.md) gives infinitely many such optimizers.

## 6. A uniform separation that allows arbitrary numbers of jumps

**Stronger result.** Fix a cap outside the odd resonances $1/2<M<1$. Even if the number of jumps is unlimited, all finitely supported feasible competitors with at most one independent integer relation among their locations stay below $C(M)$ by a **strictly positive gap depending only on the cap**. Here the competitors may use less than full mass. The same holds for moment efficiency after dilation. No effective value for this gap is asserted.

Two further steps are needed. First, exact contacts at several frequencies may describe exactly the same configuration of phases. Second, the number of variables must be controlled as the number of atoms grows.

### 6.1. Several frequencies with the same phases still force two jumps

Suppose an optimizer has finite support. Suppose all the active tests in (1) have the same phase pattern up to simultaneous conjugation on the support. That is, for each $j$ the pair consisting of the complex direction $z(t_j)$ and the list $(e^{-it_j x_i})_i$ equals a fixed pair or its complex conjugate.

Write $u+ib$ for the reference direction and put
$$
 A_i=-u\cos(t x_i)+b\sin(t x_i),\qquad B_i=u\sin(t x_i)+b\cos(t x_i)
$$
at a reference test $t$. Then $A_i^2+B_i^2=1$. At test $j$ these values become $A_i,\epsilon_j B_i$ with a common sign $\epsilon_j$ for all $i$. Set
$$
 a=\sum\lambda_j,\qquad v=\tfrac12\sum\epsilon_j\lambda_j t_j,\qquad
 H=\sum\lambda_j t_j^2 .
$$
Here $a>0$, else the bound is a constant and the optimizer would be concentrated at one. By (2) all sums converge. Evaluating $R=R'=0$, $R''\ge0$ at the support gives
$$
 1-h-au = v^2(1-A_i^2)+aA_i,\quad
 1-x_i=v B_i,\quad H A_i\le2 .
$$
Cauchy gives $4v^2\le aH$. The quadratic in $A_i$ on the right of the first identity is strictly increasing on $[-1,1]\cap(-\infty,2/H]$. Its derivative is $a-2v^2 A_i$, nonnegative there and zero at most at the last point. Hence all $A_i$ agree. The second identity leaves at most two lengths. In particular every other optimizer needs genuinely different phase configurations, even on a lattice where frequencies repeat.

### 6.2. Compactness of one-relation patterns

Assume a sequence of such measures has scores tending to $C(M)$. Their masses $m$ tend to $M$ by strict increase and continuity, and eventually exceed $1/2$. Full rational rank is then impossible. A jump of length zero would leave the other locations rationally independent, bounding their total mass and score by $1/2$. Exclude this case. Write the single primitive relation as $k\cdot x=0$. Its coefficient sum is odd as above. Write $N=\sum|k_i|$. The angles
$$
 \theta_i=\pi-\operatorname{sgn}(k_i)\pi/N
$$
satisfy the relation modulo $2\pi$. Testing the real part gives
$m(1+\cos(\pi/N))\le1$. Thus $N$ is bounded independently of the size of the support. There are only boundedly many labels with nonzero coefficient.

Combine all zero-coefficient labels into one free label of the same total mass, and give it location one. This can only improve the score. It preserves the disk constraints because they held on the entire relation torus, including the case when every free angle has the same value. After passing to a subsequence and reordering, we now have a fixed integer vector $k$ with at most one free label. Each label with $k_i\ne0$ has weight at least $m-1/2$. Indeed set every other angle equal to $\pi$ and solve for its angle. The real part is at least twice the sum of the other weights. Thus all constrained lengths remain bounded since the weighted squared distances to one stay bounded.

Take a limit of the masses and lengths, dropping a zero-weight free label if necessary. The limit has score $C(M)$, relation $k\cdot x=0$ and all the torus inequalities by continuity. In particular it is an optimizer on the line. There is no atom at zero. Labels may coincide, and extra arithmetic relations may now hold, but the **original torus** still gives all the required inequalities. It has at least two constrained labels. The maximizer claim of section 4 uses just these torus data, so it remains valid. Every active frequency in (1) must maximize on that torus, with direction fixed by the complex value. Thus there is only one support phase pattern up to conjugation. By section 6.1 there are at most two distinct jumps, impossible at a cap outside the odd resonances. This proves the claimed separation.

## 7. Comparisons and verification

[Neuwirth](https://arxiv.org/abs/math/0703236) studies the maximum modulus of a trigonometric trinomial. Section 4 has an arbitrary number of terms with one relation. After expanding each integer multiplicity into equal angles, the comparison also resembles a weighted cycle optimization. [Hong, Lee and Wei, Theorem 2](https://arxiv.org/pdf/2109.02238#page=7) give the related rank-one threshold for a cycle in the Max-Cut semidefinite relaxation. The comparison here uses the uniqueness of a constrained phase pattern and a curvature test for the dual on the line. Priority for these steps and their combination remains unresolved.

[RankPhase.lean](RankPhase.lean) checks the positive support bound, a finite-sum proof ruling out unequal positive phase multipliers, and the final algebraic curvature obstruction and two lengths. For the finite-sum proof repeat the $i$th angle $n_i$ times for $i\ne j$. If $\sin u_i=k\sin v_i$, $k<1$ and the $u_i$ total at most $\pi/2$, then $u_i<v_i$. The sine addition formula and strict decrease of cosine give $\sin(\sum u_i)>k\sin(\sum v_i)$ for at least two summands and $\sum v_i\le\pi$. This supplies an independent proof of the strict contradiction from concavity. The duality, phase reduction, other branches of the phase proof and uniform compactness argument are by hand.
