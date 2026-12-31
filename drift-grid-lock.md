# Why a perfectly alternating jump law is isolated

Here is a common isolation criterion for the [explicit Chebyshev family](drift-chebyshev.md) near cap one and the [perturbative grids](drift-ladders.md) near one half. It avoids any uniqueness assumption on a dual certificate. Only the second derivative of the certificate at its zeros is needed. The key is that one row of a cosine interpolation inverse has strictly positive entries.

## 1. Hypotheses and conclusion

Take the real-line efficiency problem $C(M)$ of the linked notes, $1/2<M<1$. Suppose the unique optimum has all $q+1$ locations
$$
 x_r=1+r/N,\qquad r=-q,-q+2,\ldots,q,
$$
where $N>q\ge1$ are integers of the same parity. Write $z$ for its defect. Assume the only contacts in the open period $0<t<N\pi$ are the $q+1$ points $N\theta_j$, where
$$
 0<\theta_1<\cdots<\theta_{q+1}<\pi,\qquad
 z(N\theta_j)=(-1)^j e^{-iN\theta_j}.
$$
Assume these maxima of $|z|^2$ are nondegenerate. Conjugation gives $\theta_{q+2-j}=\pi-\theta_j$. Put $X_j=\cos\theta_j$ and let $W$ have positive leading coefficient, degree $q+1$, with the simple roots $X_j$. Assume $\theta_1<\pi/3$ and
$$
 \frac{XW(X)}{X^2-X_1^2}
 \quad\text{has strictly positive coefficients in the basis}\quad
 T_r(X),\quad 0\le r\le q,\quad r\equiv q\bmod 2. \tag{1}
$$
This criterion is unchanged under a small symmetric perturbation of the nodes. If $q=1$ the same formula gives a positive multiple of $X$.

**Conclusion.** In a punctured neighborhood of $M$ every optimizer requires at least $q+2$ distinct jumps, or has infinite support. This statement concerns the number of lengths in the measure problem. It imposes no uniform size on the neighborhood.

## 2. The ratio argument

Suppose there were optimal measures with at most $q+1$ atoms for different caps tending to $M$. By uniform compact support and continuity of the optimum their limits are optimal here. Uniqueness forces convergence to the stated law. Eventually each limiting atom has exactly one approaching atom of converging mass.

Divide the lengths by a common factor so the shortest is exactly $x_{-q}$. If the new vectors differ from $x$, take a subsequence written $x+\delta_n v_n$ with $\delta_n\downarrow0$, $|v_n|=1$, $v_n\to v$ and $v_{-q}=0$. Dilation preserves the disk conditions. Test at frequencies $t+N\pi l_n$ with $N\pi l_n\delta_n\to a$, for arbitrary real $t,a$ and integer $l_n$. The limiting disks therefore hold with every phase $tx_r$ replaced by $tx_r+av_r$.

At each contact project onto its original active direction and differentiate in $a$ at zero. With $m_r$ the limiting masses this gives
$$
 \sum_{r>0}(m_r v_r-m_{-r}v_{-r})\sin(r\theta_j)=0.
$$
After division by $\sin\theta_j$ this is a polynomial of degree at most $q-1$ in $X_j$ vanishing at $q+1$ nodes, since $\sin(r\theta)/\sin\theta=U_{r-1}(\cos\theta)$. Thus both outer entries of $v$ vanish.

Average each projected test over increasingly long intervals of $a$. The removed cosine terms had total contribution at least zero, since there was equality before averaging. Therefore
$$
 (-1)^{j+1}B(X_j)\ge0,\qquad B(X)=\sum_{v_r\ne0}m_r T_{|r|}(X).
$$
But $B$ has degree at most $q-2$ if any terms remain. The leading coefficient formula for polynomial interpolation gives $\sum B(X_j)/W'(X_j)=0$ and all summands have the same weak sign. Thus $B$ vanishes at all nodes and identically, impossible since $B(1)>0$ for a nonempty sum. This fixes the ratios for all sufficiently late members of the sequence.

## 3. Cosine and sine interpolation

We now consider one such nearby optimum. Its lengths are $s(1+r/N)$ with $s$ near one. Divide out $s$ from its lengths to define the unscaled defect $z_*(t)$. By periodicity, nondegeneracy and uniform smooth convergence on the period, all its contacts lie among the nearby peaks $N\theta_j$, now using $\theta_j$ for the slightly perturbed angles. These peaks still come in reflected pairs, possibly with an unpaired center. Use $W$ and $X_j$ for the perturbed nodes.

For indices $j$ with $\theta_j\le\pi/2$ use columns
$$
 C_{rj}=\cos(r\theta_j),\qquad S_{rj}=\sin(r\theta_j)
$$
at nonnegative rows of the given parity. Omit row zero and the middle column if present for $S$. Both square matrices are invertible. For $C$ use parity polynomials of degree at most $q$ and reflection. For $S$ divide by $\sin\theta_j$ and use the opposite parity polynomials of degree at most $q-1$, which also vanish at the omitted center if present.

Let $A=C^{-1}\mathbf1$. With $L_j=W(1)/[(1-X_j)W'(X_j)]$, one has
$$
 A_j=L_j+(-1)^qL_{q+2-j}
$$
for the paired nodes, and just $L_j$ at the center. All have strict sign $(-1)^{j+1}$. On an opposite-parity polynomial the difference of those two signed terms is $X_j A_j$, by reflection and the denominators $1\mp X_j$. Hence
$$
 (S^{-1}\mathbf r)_j=A_j\cot\theta_j ,
$$
by evaluating $U_{r-1}(1)=r$. The first row of $C^{-1}$ is strictly positive by (1). Indeed the cardinal polynomial for the first reduced node is exactly the polynomial in (1) divided by its positive value at $X_1$.

## 4. A single curvature test locks the scale and the active classes

Use the [line dual](drift-rank.md) at the nearby cap. Write its inequality in the variable $r$ for arbitrary length $s(1+r/N)$ and multiply by $N^2$. The objective density is then
$$
 \mathrm{constant}+b r-s^2r^2,\qquad b=2Ns(1-s).
$$
The supporting inequality is an equality at each support point with matching first derivative and majorizing second derivative there. The second moment of the dual is finite. For each reduced peak, choose the small phase $\phi_j$ with $z_*(N\theta_j)=(-1)^je^{-iN\theta_j+i\phi_j}$ when active, and set it to zero otherwise. At an unpaired middle peak the phase is zero by reality. Up to additive constants and conjugation the test terms in the scaled dual have the form
$$
 \lambda\,(-1)^{j+1}\cos(\phi_j+N\pi l+\tau r),\qquad
 \tau=\theta_j+\pi l,\quad l\in\mathbb Z,\quad \lambda\ge0.
$$
The integer shift vanishes modulo $2\pi$ at the nodes because $N+r$ is even. The full $\tau$ enters derivatives. Denote the class sums of $\lambda,\lambda\tau,\lambda\tau^2$, each multiplied by $(-1)^{j+1}\cos\phi_j$, by $V_j,H_j,B_j$ respectively. They are zero on absent classes. Put $g_j=\tan\phi_j$.

The even part of the values, the odd part of the derivatives and the even part of the second derivatives give
$$
 CV=\mathrm{constant}\,\mathbf1-s^2\mathbf r^2,\qquad
 SH=2s^2\mathbf r,\qquad CB\le2s^2\mathbf1 .\tag{2}
$$
The other two first-order equations are
$$
 S(Vg)=-b\mathbf r,\qquad C(Hg)=-b\mathbf1 ,\tag{3}
$$
where products are entrywise. For the sine equations ignore the center if present. Section 3 and (2) give, with one real scalar $c$,
$$
 V_j=2s^2 A_j(\csc^2\theta_j-c),\qquad
 H_j=2s^2 A_j\cot\theta_j\quad(\theta_j<\pi/2).
$$
For the first identity evaluate the polynomial $(T_r-T_{r_*})/(1-X^2)$ at 1 by the $A_j$ weights, with $r_*=0$ or $1$ according to parity. Its value is $-(r^2-r_*^2)/2$. Differences of the value equations give exactly this system up to addition of a multiple of $A$.

**Necessarily $c<1$.** The first row positivity gives $B_1\le 2s^2 A_1$ by (2). Also $H_1>0$, so $V_1>0$ and $H_1^2\le V_1B_1$ by Cauchy. Substituting shows $c\le1$. Equality would make the first class a single signed frequency, since its variance would be zero. That frequency must be $H_1/V_1=\tan\theta_1$. But
$$
 \theta_1<\tan\theta_1<\theta_1+\pi
$$
for $0<\theta_1<\pi/3$, so this is impossible in the class.

It follows that every $V_j$ is nonzero, including a possible middle one. Thus every peak is active. If $b\ne0$, equations (3) at the first component after inversion give $V_1 g_1=-b H_1/(2s^2)$ and $H_1g_1=-b A_1$, forcing $H_1^2=2s^2 A_1V_1$. This again forces $c=1$. Hence $b=0$, $s=1$, and $g_j=0$ on every class by (3) and the phase convention at the middle.

## 5. The weights and cap are fixed

Write $m_r$ for the actual nearby masses. The rotated value is real. Stationarity in frequency also implies that the derivative of its real part in the rotating frame vanishes, since its modulus is one and locally maximal. Comparing these equations gives
$$
 \sum_{r>0}\left[m_{-r}-m_r-\frac rN(m_{-r}+m_r)\right]\sin(r\theta_j)=0 .
$$
Thus the conditional probabilities on each pair are $(1\mp r/N)/2$ by invertibility of $S$. These same calculations apply to the original law.

For relative group probabilities $w_r$ summing to one, let
$$
 D(\theta)=\cos(N\theta)-\sum_{r\ge0}w_r\cos(r\theta).
$$
At all reduced peaks $D'(\theta_j)=0$ and $D(\theta_j)=(-1)^j d$ where $d$ is the reciprocal cap. These equations plus normalization have a locally unique solution in $w,\theta,d$. Indeed the first derivative equations have nonzero diagonal derivative in the angles. To check this at the original law, the squared modulus divided by mass squared is $D^2+(D'/N)^2$, so a nondegenerate peak with $D'=0$ requires $D''\ne0$. The linearization of the value equations contains no angle terms. A variation in $w$ gives a polynomial of degree at most $q$ vanishing at one by normalization. Its values at the full list of $q+1$ nodes would alternate with common absolute value $|\delta d|$. If this is nonzero there are $q$ interior roots and the additional root at one, impossible. Otherwise all variations vanish by interpolation. The implicit function theorem now proves local uniqueness, contradicting distinct caps.

## 6. Verification of the hypotheses

For the small-$h$ grids of [the grid theorem](drift-ladders.md) take $N=T$ in that notation. In a period include both $t_0$ and its reflection, as well as $t_1,\ldots,t_{q-1}$. Their signs alternate as required. The maxima are nondegenerate by the derivative factorization and its expansion in section 3 there. The nodes $X_j$ approach the extrema $\cos(k\pi/q)$, $0\le k\le q$. Up to positive scale the polynomial in (1) therefore tends to $X U_{q-1}(X)$, with positive coefficients in all required degrees by the sine quotient formula. The first angle tends to zero.

For the [explicit family](drift-chebyshev.md), take $q=N-2$ and $W(X)=U_{N-1}(\alpha X)$. The contacts and nondegeneracy follow from the formula for $1-|z|^2$, since $\psi$ has positive derivative inside the half-period of the cosine. We have $\theta_1<\pi/N\le\pi/3$. To prove (1), first differentiate (1) of the explicit family in $X=\cos(t/N)$. This expresses $W(X)/\alpha^{N-1}$ as $U_{N-1}(X)$ minus a sum of $p_j |N-2j|U_{|N-2j|-1}(X)/N$, omitting zero indices. Since $\sum p_j=1$, every Laurent coefficient of $W((z+z^{-1})/2)$ at the powers from $-(N-1)$ to $N-1$ of the correct parity is strictly positive.

The polynomial $W(X)/(X-X_1)$ also has strictly positive Laurent coefficients in the range from $-(N-2)$ to $N-2$, now at every integer power. Indeed expand from the highest power using
$$
 \frac1{X-X_1}=2z^{-1}\sum_{l\ge0}
 \frac{\sin((l+1)\theta_1)}{\sin\theta_1}\,z^{-l}.
$$
All needed terms through the constant coefficient have $l\le N-2$ and are positive. Negative powers follow by symmetry. Keeping just the parity $q$ terms gives $XW(X)/(X^2-X_1^2)$, proving (1).

This is a hand proof pending independent review. The criterion requires full alternation and the positivity in (1). It does not assert isolation of arbitrary finite supports.
