# Which sizes admit balanced optimal networks?

For a connected balanced directed Laplacian with support mapping to an odd cycle $C_q$, the [sharp graph bound](drift-graph.md) can be attained exactly in these dimensions.

| Normalization | All possible sizes |
|---|---|
| Operator norm | $2q,4q,6q,\ldots$ |
| Numerical radius | $2q,3q,4q,\ldots$ |

For a bipartite template the sizes under either normalization are precisely the positive multiples of four. Connectivity here means connectivity ignoring directions. Without connectivity one could append idle vertices. We allow arbitrary nonnegative real edge weights.

Thus balance removes the difference between the two **minimum** sizes seen in [the unrestricted examples](drift-minimal.md), but preserves a difference in the subsequent admissible sizes. In particular with three colors the first separation is at nine vertices. This is a proposed result with a hand proof and partial formal checks.

## 1. Necessity

Normalize the denominator to one. Use the equality conditions from [the minimum-size proof](drift-minimal.md). Since the real symmetric part of a connected balanced Laplacian has kernel precisely the constants, the vector reaching the best imaginary part has constant modulus. In the bipartite case all outgoing increments are $\pi/2$. Balance and the constant diagonal imply four phase classes of equal size by counting flow between consecutive classes. Uniform blowups of the directed square suffice.

For odd $q$ put $c=\cos(\pi/q)$, $M=1/(1+c)$, $\alpha=(\pi-\pi/q)/2$ and $\eta=(-1)^{(q-1)/2}$. Equality forces $B=M(I-S-K)$ where $S$ is symmetric stochastic and $K$ is skew. Every edge joins neighboring labels modulo $q$. Each vertex has $S$ weight $1/2$ on each neighboring label. Thus there are $m$ vertices of each label. Up to an overall phase we can write the optimizing vector at label $j$ as
$$
 x_i=(qm)^{-1/2}\sigma_i\eta^j e^{-ij\alpha},\qquad \sigma_i\in\{1,-1\}.
$$
The factor $\eta^j$ makes the formula periodic. Going from label $j$ to $j+1$, the edge orientation sign is $\eta\sigma_i\sigma_l$, meaning $K_{il}=\eta\sigma_i\sigma_l S_{il}$. This follows because every directed increment is $\alpha$ or $\pi-\alpha$, both with positive sine.

Give consecutive labels a joint distribution on their vertex pairs with mass $2S_{il}/m$. Both marginals are uniform. Since $K\mathbf1=0$, for each vertex the expected sign on the next label conditionally on that vertex equals the expected sign on the previous one. Averaging proves that label sign means are two-periodic, hence equal to some $r$. Multiplying first by the vertex sign and averaging also shows that the mean product of signs is constant across label pairs. The two increments have equal total mass. Their difference in mass on a pair is proportional to the mean orientation sign, so this constant product expectation is zero. The two-sign law must therefore be
$$
 \pi_{\sigma\tau}=\frac{1+r(\sigma+\tau)}4,\qquad
 p_\sigma=\frac{1+r\sigma}{2}.
$$
In particular $|r|\le1/2$, so $m\ge2$.

For operator norm, equality forces a positive outgoing step of **each** size from every vertex with weight $1/2$ in $S+K$, and the same for incoming steps. The mass at any phase is thus the mean of the masses one step back by each increment. By the maximum principle these masses are constant on the $2q$ phases, since the increments generate the entire grid. This requires even $m$. Equal blowups of the $2q$-point circulant work by using uniform entries between copies of an edge's endpoints. On the orthogonal complement of the copy-constant subspace the Laplacian acts by $M I$.

## 2. Numerical radius allows every feasible sign count

For any $m\ge2$ choose the two counts $m p_\sigma$ to be integers with $|r|\le1/2$, possible by rounding $m/2$ to the nearest integer. In fact **every** such pair of counts works. Between consecutive labels assign
$$
 S_{il}=\frac{\pi_{\sigma_i\sigma_l}}{2m p_{\sigma_i}p_{\sigma_l}},\qquad
 K_{il}=\eta\sigma_i\sigma_l S_{il},
$$
extending by symmetry and skew symmetry respectively. Other entries vanish. The marginals give the two half sums. The identical conditional signs on the two sides imply $K\mathbf1=0$. Thus $S+K$ is nonnegative doubly stochastic. The underlying support is connected because the two opposite-sign pair weights are positive and at least one same-sign pair weight is positive. The vector in Section 1 gives imaginary part $M\sin\alpha=\sqrt{M/2}$. It remains to check $w(B)\le1$.

## 3. Checking every complex vector

The part orthogonal to functions of label and sign contributes $M I$. On the remaining subspace use Fourier modes on labels and the orthonormal sign basis $1,(\sigma-r)/\sqrt{1-r^2}$ in the space weighted by $p_\sigma$. The transition on signs has matrix $\operatorname{diag}(1,-h)$ since the sign covariance across an edge is $-r^2$, with $h=r^2/(1-r^2)\in[0,1/3]$. Conjugating this matrix by multiplication by the sign gives
$$
 J=\begin{pmatrix}0&s\\s&1-h\end{pmatrix},\qquad s=r/\sqrt{1-r^2}.
$$
At a frequency $\phi=2\pi j/q$, $S$ therefore acts by $x\operatorname{diag}(1,-h)$ with $x=\cos\phi$ and $K$ acts by $i\eta\sin\phi\,J$, up to Fourier convention.

For a complex unit vector in the block let $u,v$ be the moduli of its entries and $z=u^2-hv^2$. The numerical value of $B/M$ has real part $1-xz$ and squared imaginary part $t$ bounded by
$$
 t\le 1-x^2,\qquad
 t\le (1-x^2)(1+h)(1-z).
$$
The first follows from $\|J\|=1$. The second uses
$$
 2|s|uv+(1-h)v^2\le(1+h)v,\qquad (1+h)v^2=1-z
$$
by Cauchy–Schwarz.

When $z\in[0,1]$, bound the squared modulus by $(1-xz)^2+\tfrac43(1-x^2)(1-z)$, convex in $z$. At one the bound is at most $(1+c)^2$ since $x\ge-c$. At zero use $1+\tfrac43(1-x^2)\le(1+c)^2$. For $q=3$ this follows from $x^2\ge1/4$. For larger odd $q$ use $c\ge\cos(\pi/5)>3/4$. When $-1/3\le z<0$ the first bound gives
$$
 (1-xz)^2+t\le 2-2xz-(1-z^2)x^2\le 2+\frac{z^2}{1-z^2}\le17/8<(1+c)^2.
$$
This proves the claim on each block and hence on the orthogonal sum.

[BalancedCycles.lean](BalancedCycles.lean) checks the sign law from its moments, the scalar two-entry estimate and the final disk inclusion. The equality reduction and Fourier decomposition are hand proofs. [balanced_cycles.py](balanced_cycles.py) checks 20 examples directly with NumPy. Its finite angular sampling is diagnostic alone. The odd-multiplicity examples exceed one in operator norm as expected.
