# The local efficiency gives a global law for every diagonal cap

The sharp coefficient governing arbitrarily slow rotations of a directed network also controls every faster rotation. This holds for **every** cap $1/2\le M\le1$ on the diagonal, including those where we have no explicit formula for the coefficient. The same coefficient and inequality apply when restricting the graph of allowed transitions as in [the graph theorem](drift-graph.md), with $M=1-1/T$ for vector chromatic number $T$.

## 1. Statement

As in [the two-jump theorem](drift-resonance.md), take a real matrix with nonpositive off-diagonals, positive semidefinite symmetric part, diagonal at most $M$, and complex numerical radius at most one. For each numerical value $x+iy$, let $C=C(M)$ be the real-line optimum
$$
 C=\sup \int(2u-u^2)\,d\sigma(u),\qquad \sigma\ge0,\quad\|\sigma\|\le M,\quad
 \left|\int(1-e^{-itu})\,d\sigma(u)\right|\le1\quad(t\in\mathbb R).
$$
Then
$$
 \boxed{2x\ \ge\ \frac{y^2}{C}+\frac1{1000}\left(\frac{y}{C}\right)^4.} \tag{1}
$$
In particular $\sup y^2/(2x)=C$ over $x>0$, with no attainment. The same supremum holds for operator contractions and for spectra of normal matrices in the indicated classes. The quartic coefficient is just a convenient positive bound. At the explicit resonant caps of the two-jump theorem this gives the exact global efficiency, for example $1/\sqrt3$ at $M=3\sqrt3/8$.

This proof uses no formula for the optimizing measure, no dual optimizer and no Bessel kernel. Its main step controls angles of **a maximizing law** by the cost of deleting them. That allows a comparison between integer and real frequency tests with enough slack to cover the interpolation error.

## 2. Elementary reductions

For inequalities increasing in $x$ on the left of (1), the [circle reduction](drift-resonance.md) permits working with
$$
 z(j)=\int(1-e^{-ij\theta})\,d\tau(\theta),\qquad
 x+iy=z(1),\quad\tau\ge0,\quad\|\tau\|\le M,\quad |z(j)|\le1\quad(j\in\mathbb Z).
$$
Use $-\pi\le\theta\le\pi$. Decreasing a possible diagonal surplus preserves all disk constraints. The converse follows by positive interpolation on a uniform grid and circulant approximation. For a type graph one uses the [symmetric adjacency product](drift-graph.md). Sampling a real-line competitor at angles $\theta=h u$ gives a feasible circle law. For an optimal line law the first two moments both equal $C$ by dilation, so $y^2/(2x)\to C$ as $h\downarrow0$. One may also take bounded competitors approaching the supremum and optimize their dilation.

We only need $1/2\le C\le 2/3$ and $|y|\le2/\pi$. The lower bound comes from $\delta_1/2$. Complete either measure to a probability by adding the missing mass at zero. Its cosine moments are nonnegative at the tested frequencies. On the line $2u-u^2$ is bounded above by its period-two extension from $[0,2]$, with absolutely converging series
$$
 \frac23-\frac4{\pi^2}\sum_{\ell=1}^\infty \frac{\cos(\ell\pi u)}{\ell^2}.
$$
Integrate to obtain the upper bound. On the circle the corresponding expansion of $|\sin\theta|$ has constant term $2/\pi$ and all other coefficients nonpositive. This gives the height bound.

## 3. Delete a bad set at low cost

Remove any mass $b$ from a feasible circle measure. Its remaining integer tests have modulus at most $1+b/2$. To see this, fix a frequency and write $v$ for the remaining transform. For remaining mass $m>0$ the relation $|v-m|\le m$ gives $\operatorname{Re}v\ge |v|^2/(2m)$. If $|v|>1$, its unit direction has real part at least $1/2$ as $m\le1$. Project the deleted contribution onto this direction. It is at least $b(1/2-1)$ because each exponential has modulus one. Projecting the original transform gives $|v|-b/2\le1$. The case $m=0$ is immediate.

Write $H=\sqrt{5/3}$, $\epsilon=1/1000$ and for $0<h\le H$ put
$$
 F_h(\theta)=\frac{2h\sin\theta-2(1-\cos\theta)}{h^2},\qquad
 S(h,\tau)=\int F_h\,d\tau=2y/h-2x/h^2 .
$$
At a fixed $h$ the maximum exists by compactness, is nonnegative, and is at most one since $2\sqrt{1+h^2}-2\le h^2$. No maximizing law puts positive mass on $F_h<-1/2$. Otherwise deleting that mass and dividing the rest by $1+b/2$ strictly improves the score.

Here are useful consequences on writing $u=\theta/h$ for such a law.
$$
 -1/4\le u\le9/4,\qquad
 u>2\quad\Longrightarrow\quad h<1. \tag{2}
$$
For $\theta\le-\pi/2$ the cosine term alone gives $F_h\le-2/h^2<-1/2$. For $-\pi/2\le\theta\le-h/4$ use monotonicity and evaluate at $-h/4$. The elementary bounds $\sin v\ge v-v^3/6$ and $1-\cos v\ge v^2/2-v^4/24$ give
$$
 -F_h(-h/4)\ge \tfrac12-h^2/192+\tfrac1{16}-h^2/3072>1/2 .
$$
For $u\ge2$ the derivative with respect to $u$ is $2(\cos\theta-\sin\theta/h)\le-2$, since $\tan(\theta/2)\ge h$ up to the endpoint $\pi$. At $u=2$,
$$
 -F_h(2h)\ge4h^2(1/3-2h^2/15)>0,
$$
using the fifth-order upper bound for sine and fourth-order upper bound for cosine. This exceeds $1/2$ on $1\le h^2\le5/3$ by concavity. These estimates give (2).

## 4. Paying for the interpolation

On the entire support in (2),
$$
 (2u-u^2)-F_h(hu)\ \ge\ h^2(u^2/9-1/80). \tag{3}
$$
For $u=-v$ with $0\le v\le1/4$, Taylor bounds give the left side at least $-h^2(v^3/3+v^4/12)$. Adding $v^2/9$ to the parenthesis leaves it below $1/80$. For $u\ge0$ the left side is at least
$$
 h^2 u^2(u/3-u^2/12-h^2u^3/60).
$$
On $[0,1]$ the parenthesis is at least $2u/9$, and $u^2(1-2u)/9\le 1/243$. On $[1,2]$ use $h^2\le5/3$ and concavity to bound the parenthesis below by $1/9$. On $[2,9/4]$ with $h^2\le1$ the same assertion follows from the endpoint values. This proves (3).

Set $T=\int u^2\,d\tau$. Pushing forward to the real $u$ axis gives a measure with disk tests at all multiples of $h$. The transform has second derivative bounded by $T$. Linear interpolation between tests thus bounds its modulus by $1+h^2T/8$ on the whole line. Divide by this factor and apply the definition of $C$. Integrating (3) gives
$$
 S(h,\tau)\le C-h^2\left[(1/9-C/8)T-1/80\right]. \tag{4}
$$
Since $T\ge0$ and $C\le2/3$, (4) implies $\limsup_{h\downarrow0}\max_\tau S(h,\tau)\le C$.

## 5. Optimize the scale too

Suppose $S(h,\tau)+\epsilon h^2>C$ somewhere. By compactness away from zero and the last limit, the global maximum occurs at a positive $h$ and a maximizing law as above. The derivative in $h$ with this law fixed is nonnegative, including at the right endpoint by the left derivative. Consequently
$$
 T\ \ge\ 2x/h^2\ \ge\ S(h,\tau)-2\epsilon h^2
  > C-3\epsilon h^2\ \ge\ 99/200 .
$$
Now $(1/9-C/8)T-1/80\ge (99/200)/36-1/80=1/800>\epsilon$. This contradicts (4). Finally use $h=|y|/C\le4/\pi<H$ and reflection. The case $y=0$ holds by accretivity. This proves (1).

The [unrestricted proof](drift-parabola.md) gives a better quartic constant at $M=1$. The cost of the general argument is a smaller nonsharp fourth-order term. The gain is that the local and global efficiencies agree even in the intervals of unknown optimizer structure. This hand proof still depends on the earlier realization argument for sharpness for finite spectra. Priority remains unresolved.

## 6. Reproduction

[GlobalParabola.lean](GlobalParabola.lean) checks the deletion disk estimate in real coordinates, the trigonometric loss (3) on (2), a support endpoint estimate and the final quantitative contradiction under (4) and the scale derivative inequality. The compactness and maximization, real frequency interpolation, application of the measure constraints and sharpness argument are by hand. Run **python3 -W error -B drift_two.py** with NumPy 2.2.5 and mpmath 1.3.0. The [script](drift_two.py) samples the support and Taylor estimates, the disk deletion lemma and the [classification of two-point optimizers](drift-two.md).
