# A unique extremal law and a sharp stability exponent

**What this resolves.** There is exactly one probability on the circle maximizing the positive sine moment under all the disk constraints. A finite network whose score is within $\delta$ of the sharp constant has a phase-difference distribution at distance at most $C\sqrt\delta$ from this same law. The square root is optimal. The proof does not assume the law has connected support and does not determine its density in closed form.

This is a computer-assisted hand proof. The numerical input uses just 128 nodes and direct sums. The main analytic step is that, at high frequency, two neighboring dual multipliers cannot both be small on their natural scale. This enables stable recovery on an arc shorter than a semicircle.

## 1. Statement and inputs

Use the circle of length $2\pi$, normalized measure $dm=dt/(2\pi)$ and $\widehat\nu(j)=\int e^{-ijt}d\nu(t)$. A probability is feasible if $|1-\widehat\nu(j)|\le1$ for every positive integer $j$. Write $y(\nu)=\int\sin t\,d\nu(t)$, $\Gamma=\max y$ and $\delta=\Gamma-y(\nu)$. Use the shortest arc distance for Wasserstein distance $W_1$.

**Theorem.** For any maximizing $\mu$ and any feasible $\nu$,
$$
 W_1(\mu,\nu)\le C\sqrt{\Gamma-y(\nu)}
$$
for a finite constant independent of $\nu$. In particular the maximizing probability is unique. The exponent cannot be increased, even restricting $\nu$ to laws on equally spaced finite grids.

We use the [circle reduction](drift-proof.md), [summable dual](drift-nonattainment.md) and [one-sided support and Fourier regularity](drift-structure.md). Here is the full list of needed consequences. Fix a maximizer $\mu$, with $z_j=1-\widehat\mu(j)=u_j+i b_j$ and $c_j=1-u_j$. Extend $c$ evenly to all integers, $c_0=1$, and abbreviate $c=c_1$. The density is $2g$ on $(0,\pi)$ and zero elsewhere, with
$$
 g(t)=\sum_{j\in\mathbb Z}c_j e^{ijt},\qquad c_j\ge0,\quad G=g(0)=\sum_j c_j<\infty .
$$
For a fixed optimal dual $a_j\ge0$ we have $\sum_{j\ge1}a_j=\Gamma$, $a_j=O(j^{-2})$, $a_j>0$ only if $u_j^2+b_j^2=1$, and
$$
 A(t)=\sum_{j\ge1}a_j u_j(1-\cos jt),\quad B(t)=\sum_{j\ge1}a_j b_j\sin jt,\quad
 R(t)=A(t)+B(t)-\sin t\ge0.
$$
Here $B'(0)=c$, $B''\in L^2$, and the zero set of $R$ lies in $[0,\pi-\eta]$ for some $\eta>0$. In particular $g(\pi)=0$. Complementary slackness gives
$$
 \int R\,d\nu+\frac12\sum_{j\ge1}a_j|\widehat\nu(j)-\widehat\mu(j)|^2\le\delta .
 \tag{1}
$$

The interval used below is $0.63343<\Gamma<0.63374$. A relaxed witness with score exceeding $0.63567$ forces $a_1\ge0.63567-\Gamma>0.0019$ by integrating $R$ against that witness. Thus $b_1=\Gamma$, $u_1=\sqrt{1-\Gamma^2}$ and $0.2261<c<0.2265$. The shorter arc follows also with these coarse numbers from $R(t)\ge a_1u_1(1-\cos t)-(1+\sqrt2\Gamma)\sin t$ on the upper half and the lower half exclusion. [The direct checker](drift_mini.py) proves the stated intervals without the large certificate. See Section 6.

## 2. A positive remainder controls convolutions

Define an even sequence $\lambda_0=0$, $\lambda_j=j^2a_{|j|}u_{|j|}/2$ for $j\ne0$. This bounded nonnegative sequence consists of the Fourier coefficients of $A''$. Define
$$
 L_n=\sum_{j\in\mathbb Z}c_j\lambda_{n-j},\qquad
 M=\Gamma-\sum_{j\ge1}j^2a_j c_j,\qquad K=u_1G/\pi .
$$
We will prove
$$
 0<K\le M,\qquad 2K-M-o(1)\le L_n\le M+o(1)\quad(n\to\infty).
 \tag{2}
$$

On $[-\pi,\pi]$ extend $D(t)=\sin|t|-B(|t|)$ periodically and put $E=A-D$. Then $E(t)=R(|t|)\ge0$ and $gE=0$ everywhere by continuity and support. Use the symmetric second difference
$$
 \Delta_h U(t)=\frac{U(t+h)-2U(t)+U(t-h)}{h^2}.
$$
The functions $g\Delta_h E$ are nonnegative for each $h\ne0$. This step avoids any assumption about the boundary of the zero set.

For fixed $n$, $\widehat{g\Delta_h A}(n)\to L_n$ by dominated convergence. The Fourier multipliers relative to $A''$ are $\operatorname{sinc}^2(jh/2)\le1$ in absolute value, and $c$ is summable. The ordinary second derivative of $D$ away from the seams is
$$
 r(t)=-\sin|t|-B''(|t|)\in L^2.
$$
The jump of the first derivative at zero is $2u_1$. The other seam at $\pi$ is killed by $g(\pi)=0$. Therefore
$$
 \widehat{g\Delta_h D}(n)\longrightarrow K+\widehat{gr}(n).
$$
Indeed the second difference is convolution of the distributional second derivative with a triangular approximate identity. The jump contributes $2u_1g(0)/(2\pi)$ with normalized measure. This limit only needs continuity of $g$.

It follows that $|L_n-K-\widehat{gr}(n)|$ is bounded above by its zero-frequency value $L_0-K-\widehat{gr}(0)$, which is nonnegative. Now
$$
 L_0=\sum j^2 a_j u_j c_j,\qquad
 \widehat{gr}(0)=-\Gamma+\sum j^2 a_j b_j^2 .
$$
Both sums here and below without limits run over positive integers. The second formula follows by $L^2$ pairing with $2g$ on the positive semicircle. At each active coordinate $u_jc_j-b_j^2=-c_j$. Hence $L_0-\widehat{gr}(0)=M$, proving (2) by the Riemann–Lebesgue lemma. In particular no pointwise multiplication of an arbitrary distribution by a continuous function has been used.

## 3. Two consecutive small coefficients are impossible

Set $q=\pi M/u_1$. Then $G\le q$. Since $\sum j a_j b_j=B'(0)=c$, Cauchy–Schwarz and $b_j^2\le 2c_j$ give
$$
 M\le\Gamma-\frac{c^2}{2\Gamma},\qquad q<2.411.
$$
The second bound uses $u_1>0.7735$. From the sine formula in [the structure note](drift-structure.md),
$$
 b_2^2\le 2c_2\le\tfrac32(2-\pi\Gamma),\qquad b_2<0.123 .
$$
As $g(\pi)=0$, $\sum_{j\ge1,\ j\ {\rm odd}}c_j=G/4$. Directly integrating $2g\sin(2t)$ gives
$$
 b_2=\frac8\pi\left(\frac c3-\sum_{j\ge3,\ j\ {\rm odd}}\frac{c_j}{j^2-4}\right)
 \ \ge\ \frac8\pi\left(\frac c3-\frac{c_3}5-\frac{G/4-c-c_3}{21}\right).
$$
In particular
$$
 c_3\ge\tfrac52c-\tfrac5{64}G-\tfrac{105\pi}{128}b_2. \tag{3}
$$

Suppose along a sequence $n\to\infty$ we have $\lambda_n+\lambda_{n+1}\to0$. Take a diagonal subsequence so that $\lambda_{n+i}/M\to p_i$ for all $i\in\mathbb Z$. By (2), boundedness and summability,
$$
 p_0=p_1=0,\qquad p_i\ge0,\qquad
 2G/q-1\le T_i:=\sum_j c_j p_{i+j}\le1.
$$
In particular $p_i\le1$. Let $S_i=p_i+p_{i+1}$. The upper estimates for $T_i+T_{i+1}$ give
$$
 (1+c)S_i+c(p_{i-1}+p_{i+2})\le2 .
$$
Estimate $T_0+T_1=\sum_j c_j S_j$. The central term is zero and $S_{-1}+S_1=p_{-1}+p_2$. For the terms $j=-3,3$ retain the subtractions involving $p_{-1},p_2$, respectively. Elsewhere with $|j|\ge2$ use $S_j\le2/(1+c)$. Thus
$$
 2(2G/q-1)\le
 c\left(1-\frac{c_3}{1+c}\right)(p_{-1}+p_2)
 +\frac{2(G-1-2c)}{1+c}.
$$
The coefficient of the parenthesis is nonnegative since $c_3\le1$. Using $p_{-1}+p_2\le2$ and then (3) yields
$$
 0\ge \left(\frac{2(1+c)}q-1\right)G-c^2+cc_3
 \ge \left(\frac{2(1+c)}q-1-\frac{5c}{64}\right)G
       +c\left(\frac32c-\frac{105\pi}{128}b_2\right)>0 .
$$
For clarity, the first coefficient on the last line exceeds $-0.0007$, $G\le2.411$, and the second parenthesis exceeds $0.022$. These rational checks leave a margin exceeding $0.003$. This contradiction proves
$$
 \liminf_{n\to\infty}(\lambda_n+\lambda_{n+1})>0. \tag{4}
$$
In particular for some $\epsilon>0$ the symmetric set $\Lambda=\{j\ne0:j^2a_{|j|}\ge\epsilon\}$ meets each consecutive pair of sufficiently large positive or negative integers.

## 4. Stable recovery on a short arc

If $I$ is a closed interval of length $l<\pi$ on the circle, there exists $C_I<\infty$ such that
$$
 \|v\|_{L^2(dm)}^2\le C_I\sum_{j\in\Lambda}|\widehat v(j)|^2
 \qquad (\operatorname{supp}v\subseteq I). \tag{5}
$$
This is a special case of the classical [Beurling and Duffin–Schaeffer sampling theorem, Theorem 2 in the survey](https://www.oemg.ac.at/db/IMN/243#page=29). The lower uniform density is at least $1/2$, strictly larger than $l/(2\pi)$. Here is a proof to account explicitly for the finite exceptional frequencies.

Center $I$ at zero by translation. First, vanishing on $\Lambda$ implies $v=0$. Otherwise $F(z)=\int_I e^{-izt}v(t)\,dm(t)$ is a nonzero entire function bounded by $\|v\|_1e^{l|\operatorname{Im}z|/2}$. After dividing out any zero at the origin the number of zeros of modulus at most $r$ is at least $r-O(1)$ by the consecutive-pair property. Jensen's formula gives lower bound $R-O(\log R)$ for the integrated zero count from 1 to $R$, while the circular mean of the log-modulus gives upper bound $(l/\pi)R+O(1)$. This contradicts $l<\pi$.

If the uniform bound failed there would be unit vectors supported in $I$ with sampled norms tending to zero. A weakly convergent subsequence has limit zero by uniqueness, so each fixed coefficient tends to zero. Write $d_j=\widehat v(j)$. Except for finitely many indices, each product $d_j\overline{d_{j+1}}$ contains at least one sampled coefficient. Thus by Cauchy–Schwarz the sum of absolute products tends to zero. But the real part of the sum equals $\int\cos(t)|v(t)|^2dm(t)\ge\cos(l/2)>0$ by Parseval. This proves (5).

## 5. From active moments to transport distance

Choose a closed arc $I$ of length strictly less than $\pi$ whose interior contains the entire compact zero set of $R$. By (1), $\nu(I^c)\le C\delta$. Move this mass to an interior point of $I$, obtaining $\nu'$ with $W_1(\nu,\nu')\le C\pi\delta$ and Fourier changes at most $2C\delta$ at every order.

Unwrap the arc. The cumulative signed mass $v(t)=(\nu'-\mu)((-\infty,t])$ vanishes outside $I$ because the total mass is zero. Integration by parts gives $2\pi i j\widehat v(j)=\widehat{\nu'}(j)-\widehat\mu(j)$ for $j\ne0$. Consequently (1), (4) and (5) imply
$$
 \|v\|_2^2\le C'\sum_{j\in\Lambda}
 \frac{|\widehat{\nu'}(j)-\widehat\mu(j)|^2}{j^2}
 \le C''(\delta+\delta^2).
$$
Couple the two unwrapped laws by evaluating their generalized quantiles at a common uniform variable. For every cut $t$ the two events of falling to its left are nested, so the probability of straddling this cut is $|v(t)|$. Integrating over the cuts gives expected distance $\int_I |v(t)|\,dt$. The circle distance is no larger. Cauchy–Schwarz, boundedness of $\delta$ and the triangle inequality give the theorem. No density of $\nu$ was assumed. The estimate applies directly to the law built from any normalized matrix and near-maximizing vector in [the forward reduction](drift-proof.md), with reflection for a negative score. It does not assert entrywise convergence of matrices of varying sizes.

The power is sharp. Linear grid interpolation of $\mu$ gives feasible laws on $n$ points with deficit at most $\pi^2/(2n^2)$. The limiting density is bounded below on a fixed positive interval. The distance from that interval to any $n$ points, integrated on the interval, is at least a constant times $1/n$. Indeed neighborhoods of radius the interval length divided by $4n$ cover at most half its length. This lower bounds transport cost and excludes every exponent larger than one half.

## 6. Numerical inputs and scope

Run **python3 -S drift_mini.py**. The two synthetic witnesses are [the 128-node primal and dual integers](drift-mini.txt) and [the relaxed integers](drift-relax.txt). The proof is the finite disk duality, grid error $5/n^2$ and smoothing argument in [the reduction](drift-proof.md). The first file has columns $p_j,\Re v_j,\Im v_j$ in units $10^{-12}$ for $1\le j<128$, with missing mass at zero. Direct evaluation uses roots from [the independent arithmetic check](drift-audit2.md) with modulus error at most $4/10^{20}$. The normalized primal has mass at most one away from zero. The dual sum of absolute components is at most one. Thus $4/10^{20}$ suffices for a moment and twice that for a dual node including its sine. Integer square roots round up in the bounds. The relaxed witness is smoothed with the degree 63 autocorrelation filter. Optional regeneration of the first witness uses **python3 drift_mini.py --generate candidate.txt** with NumPy 2.2.5. The scalar estimates use $3.14159<\pi<3.14160$.

[UniqueLaw.lean](UniqueLaw.lean) checks six scalar steps in Section 3, including the final contradiction from the displayed bounds. It assumes the numerical inputs and the inequalities from the analytic argument. Neither the Fourier argument nor the integer checker is formalized there.

The proof gives existence of a stability constant, without a usable numerical value. The exact support, the density formula, the uniqueness of dual multipliers and the sharp dimensional leading coefficient remain separate questions. Priority remains unresolved.
