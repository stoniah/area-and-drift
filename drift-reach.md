# Must an optimal jump go back almost a whole turn?

The [real-line version](drift-tails.md) of the network problem has an exact optimizer supported in $[-2\pi,2\pi]$. Its construction uses both directions. Could every jump stay between three quarters of a revolution backward and one revolution forward?

**Proposed exclusion.** For any real random jump $X$ put
$$
 Z(t)=1-\mathbb E e^{-itX},\qquad |Z(t)|\le1\quad\text{for all real }t.
$$
Write $\Gamma$ for the [sharp network height](drift-proof.md) and $\delta=\Gamma-\operatorname{Im} Z(1)$. Then
$$
 \delta\le10^{-12}\quad\Longrightarrow\quad
 \Pr(X<-3\pi/2\ \text{or}\ X>2\pi)>10^{-8}. \tag{1}
$$
In particular the smallest symmetric jump radius for an exact optimizer lies **strictly above $3\pi/2$ and at most $2\pi$**. A minimum exists by compactness of probability measures on $[-2\pi,2\pi]$ and weak continuity of every fixed Fourier test. It is still unknown here whether the full radius $2\pi$ is necessary. The small constants in (1) are proof margins. The substantive question concerns the size of the interval. No moment assumption is needed.

## 1. Why the actual jump lengths matter

Write $w_j=u_j+i b_j$ for the optimizing values of $Z(j)$ at the integer contacts $J=\{1,2,4,6,8\}$. Thus $|w_j|=1$. Suppose first the jump is bounded and exactly optimal. The real function $\operatorname{Re}(\overline{w_j}Z(t))$ has a maximum at $j$, so
$$
 \mathbb E X\, S_j(X)=0,\qquad
 S_j(t)=u_j\sin jt+b_j\cos jt .
$$
Also $\operatorname{Im} Z(t)\le\Gamma$ at every real frequency by wrapping $tX$ onto the circle. Differentiate at one to obtain $\mathbb E X\cos X=0$, hence $\mathbb E X\sin X=0$ by the first contact. The terms $X$ here are actual lengths. Two jumps differing by $2\pi$ give the same integer Fourier tests but different derivatives.

We will construct a linear combination $\Phi$ of these tests and a trigonometric polynomial $M$ with controlled expectation. On the allowed interval $x\Phi(x)$ must be too large on average to have zero expectation. The estimates below allow both small deficit and a small probability of arbitrarily long jumps.

## 2. Five contacts with quantitative control

Take the summable supporting dual of [the nonattainment proof](drift-nonattainment.md), with multipliers $a_j$ and slack $R$ as in [the support proof](drift-structure.md). The [four-contact theorem](drift-contacts.md) gives $a_j\ge.001$ at $1,2,4,6$. Here is why the eighth also works. In the notation of [the residue argument](drift-residues.md) and [the fourth-order test](drift-volterra.md),
$$
 \lambda_n=n^2a_n u_n/2=\beta_n+(-1)^n F(n),\qquad
 \beta_n>.13\ (n\ge1),\quad \|F\|_{\infty,\mathbb R}<.5 .
$$
The lower bound for $\beta_n$ is used only at positive orders. The type is below $.09\pi$, so Bernstein's inequality gives $|F'|<.142$. Order seven has strict disk slack. Thus $F(7)=\beta_7$ and $\lambda_8>.13+.13-.142=.118$. Since $0\le u_8\le1$, we obtain $a_8>.001$.

Consequently
$$
 \mathbb E R(X)\le\delta,\qquad
 1-\operatorname{Re}(\overline{w_j}Z(j))\le1000\delta,\qquad
 |Z(j)-w_j|\le\sqrt{2000\delta}\quad(j\in J).
 \tag{2}
$$
All follow by retaining nonnegative terms of the dual loss. On the lower semicircle we also use
$$
 R(-t)\ge .09\sin t+.00154(1-\cos t)\ge t/2500,\quad 0\le t\le\pi.
$$
The first bound uses $1-\sqrt2\Gamma>.09$ and $a_1>.002,u_1>.77$ from the support proof. For the second split at $\pi/2$.

## 3. The separation certificate

Use these exact integer coefficients.
$$
 10^5\Phi(t)=27410\cos t+37847\sin t
       +76921 S_2(t)-100000 S_4(t)+59085 S_6(t)-32448 S_8(t).
$$
For $M$ set
$$
 10^5 M(t)=-439277+\sum_{j\in J}\big[C_j\cos jt+D_j\sin jt\big],
$$
$$
 C=(47256,291351,37518,24255,19130),\qquad
 D=(684802,90004,-156846,94079,-54423).
$$
We use two bounds.
$$
 \mathbb E_{\rm opt} M>.025,\qquad
 x\Phi(x)\ge M(x)-.011
 \quad\text{if }-3\pi/2\le x\le2\pi,\quad x\bmod 2\pi\in[0,\pi].
 \tag{3}
$$
Here the expectation is for the optimal wrapped law. For $0\le t\le\pi$ the first possible representative is $x=t$, and for $\pi/2\le t\le\pi$ a second is $x=t-2\pi$. At $t=0$ also check $x=2\pi$ by $\Phi(0)>0$ and $M(0)<0$.

The [integer and rational checker](drift_reach.py) uses the upstream bounds for the sine components, centered at $(.63355,.078,.146,.185,.1068)$ with radii $.00001$ at one and $.0005$ at the other orders. The real centers round the positive square roots down to five decimals. It checks component errors by squaring and a Euclidean error below $.00052$ for each direction. This gives the first comparison in (3) since the moments of cosine and sine are $1-u_j,b_j$. Centering $\Phi$ costs less than $.008$ after multiplication by the representative whose absolute value is at most five on the two nontrivial intervals.

Check the centered difference on the grid $j\pi/2048$, including the shared endpoint $\pi/2$. Each grid value exceeds $-.001$. The [Machin and Taylor bounds](drift-audit2.md) give absolute error below $10^{-12}$ here. The coefficient sums for $M$ and centered $\Phi$ in absolute value or Euclidean modulus are below 24 and 4 respectively. Thus the centered difference has second derivative bounded by $24\cdot8^2+5\cdot4\cdot8^2+2\cdot8\cdot4$. Linear interpolation costs below $.001$. This proves (3). For a representative on the lower semicircle write $x=-t$ or $2\pi-t$ with $0\le t\le\pi$. The derivative of $x\Phi(x)-M(x)$ on the allowed interval has absolute value at most $4+7\cdot32+192=420$. Comparing to $0$ or $2\pi$ gives on the whole allowed interval
$$
 x\Phi(x)\ge M(x)-.011-420\cdot2500\,R(x).
$$

## 4. Robustness to rare large jumps

Suppose $\delta\le10^{-12}$ and write $A=\{-3\pi/2\le X\le2\pi\}$, $p=\Pr(A^c)\le10^{-8}$. Put $B=\mathbb E[{\bf1}_A X\Phi(X)]$. By (2)–(3),
$$
 B\ge .025-24\cdot.000045-.011-24p-420\cdot2500\,\delta>.012 .
$$
For the opposite estimate use frequency differences $\pm h$ with $h=1/20000$ around each of the five contacts. The real projection of the increment is at most $10^{-9}$ by (2). The same bound holds for the imaginary projection at one by the definition of $\Gamma$. On $A$ the linearization error is at most $h^2(2\pi)^2/2<20h^2$ per jump. Outside $A$ the increment itself costs at most two. Applying both signs,
$$
 |\mathbb E[{\bf1}_A X S_j(X)]|,\quad
 |\mathbb E[{\bf1}_A X\cos X]|
 \le(10^{-9}+20h^2+2p)/h<.0015 .
$$
The corresponding sine estimate at one is below $.0033$ since $u_1>.77$ and $b_1<.64$. The coefficients in $\Phi$ now give $|B|<.006$, a contradiction.

## 5. Checks and open direction

Run **python3 -S -B -W error drift_reach.py** after the same checks for **drift_bluestein.py**, **disk_active.py**, **drift_arc.py** and **drift_volterra.py**. The last includes the residue checker. [Reach.lean](Reach.lean) checks six scalar deductions including the eighth multiplier, the two-sided finite-difference implication and the separated numerical bounds. The characterization of the contact set used as input, interpolation argument and probability statements are hand proofs with arithmetic assistance.

A sharp version would determine which signed conditional first moments are possible under *all* the contact constraints and real-frequency tests. The proof does not give uniqueness of a lift. This is a question about a probability law on the line. The proof makes no claim that a general directed transition matrix has a jump direction on such a line. No priority claim is made.
