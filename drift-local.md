# How many neighbors must a nearly extremal network have?

**A consequence that the global circle law alone misses.** A sparse directed network cannot reproduce the best possible ratio of skew norm to operator norm just by adding vertices. It needs both in-degree and out-degree growing at least as the inverse square root of the deficit on a substantial set of vertices. The number of directed edges must grow at least as the inverse deficit. Both orders are sharp.

This is a hand proof using the computer-assisted [uniqueness theorem](drift-unique.md). The bound here is for the spectral norm denominator. The numerical-radius case is open in this note.

## 1. Statement

Let $B$ be real with nonpositive off-diagonal entries, positive semidefinite symmetric part and $\|B\|_2\le1$. Let $x_i=s_i e^{-i\theta_i}$ be any complex unit vector, $s_i\ge0$. Use $p_i=s_i^2$ and $\delta=\Gamma-\operatorname{Im}(x^*Bx)$. For the skew norm take a vector attaining its positive score. Write $d_i^+$ and $d_i^-$ for the numbers of nonzero off-diagonal entries in row and column $i$, and $E$ for their sum over rows only. Constants below are positive and independent of the graph and vector.
$$
 \sum_i p_i\left(\frac1{(d_i^++1)^2}+\frac1{(d_i^-+1)^2}\right)\le C\delta,
 \qquad
 \delta\ge\frac{c}{E+1}.
 \tag{1}
$$
In particular fixing an upper bound $D$ on even one of the two maximum degrees costs at least $c/(D+1)^2$. Conversely, for $D\ge1$ a circulant on $D+1$ vertices has both degrees at most $D$ and deficit at most $\pi^2/(2(D+1)^2)$. With edge budget $E\ge4$, use $\lfloor\sqrt E\rfloor$ vertices to obtain deficit at most $2\pi^2/E$. These upper bounds use [grid interpolation](drift-proof.md) and can use exact unit norm by rescaling. If the interpolation score bound is nonpositive, any normalized nonzero symmetric circulant with the required signs suffices. In particular a sequence achieving the best dimension order $O(n^{-2})$ must have $\Omega(n^2)$ edges.

There is also a local rigidity conclusion. Set $P=I-B$. Its entries are nonnegative, and it need not be stochastic. For each $s_i>0$ form finite positive measures
$$
 \eta_i^+=\sum_j P_{ij}\frac{s_j}{s_i}\,\delta_{\theta_j-\theta_i},
 \qquad
 \eta_i^-=\sum_j P_{ji}\frac{s_j}{s_i}\,\delta_{\theta_i-\theta_j}.
$$
Both use the displacement in the direction of the directed edge, including a possible self-loop from $P$. The choices for $s_i=0$ are immaterial. Normalize each to a probability $\rho_i^\pm$, using a point mass at zero for zero mass. Let $\mu$ be the unique maximizing law, $m$ uniform probability on the circle, $\sigma=\sum p_i\delta_{\theta_i}$, and $W_1$ use arc distance. Then
$$
 \sum_i p_i\big[W_1(\rho_i^+,\mu)^2+W_1(\rho_i^-,\mu)^2\big]\le C\delta,\qquad
 W_1(\sigma,m)\le C\sqrt{\delta}.
 \tag{2}
$$
Thus the step law is almost independent of which starting or ending vertex one sees, when vertices are sampled using the squared amplitudes. Arbitrary behavior on vertices carrying negligible total weight is possible, for example by taking direct sums. These are geometric statements in coordinates selected by the extremizing vector.

## 2. A sampling lemma with variable mass

Use the symmetric frequency set $\Lambda$ from [Sections 3 and 4 of the uniqueness proof](drift-unique.md). It omits zero, meets all sufficiently distant consecutive pairs, and satisfies $a_{|k|}\ge\epsilon/k^2$ there. Fix a closed arc $I$ of length below $\pi$ containing the whole zero set of the dual $R$ in its interior, including zero. For any finite signed measure $\xi$ on $I$,
$$
 \|\xi\|_{\rm BL}\le C_I\left(\sum_{k\in\Lambda}
            \frac{|\widehat\xi(k)|^2}{k^2}\right)^{1/2},
 \quad
 \|\xi\|_{\rm BL}:=\sup_{\|f\|_\infty\le1,\ \operatorname{Lip}(f)\le1}
 \left|\int f\,d\xi\right|.
 \tag{3}
$$

To see this, unwrap the arc, put $b=\xi(I)$ and take the ordinary cumulative function $v$ of $\xi-b\delta_0$. It is in $L^2$ supported on $I$, and in unnormalized distributions $\xi=v'+b\delta_0$. Its sampled values divided by $k$ are
$$
 2\pi i\widehat v(k)+b/k .
$$
The map $(v,b)\mapsto(2\pi i\widehat v(k)+b/k)_{k\in\Lambda}$ is bounded below on the full product $L^2(I,dm)\oplus\mathbb C$. Indeed the first summand is bounded below by the earlier sampling inequality. The full map is injective by the same Jensen argument. The Fourier transform of the compact distribution $v'+b\delta_0$, centered on the midpoint of the arc, has growth at most $C(1+|z|)e^{|I||\operatorname{Im}z|/2}$. The extra factor adds only $O(\log R)$ to the integrated zero bound. If it vanishes on $\Lambda$ it vanishes identically. Evaluation at zero gives $b=0$ and the earlier sampling inequality then gives $v=0$. If boundedness below failed on unit pairs, pass to a subsequence on which $b$ converges. The images of the $v$ terms are Cauchy, so the $v$ terms converge in norm. The resulting unit pair in the kernel contradicts injectivity. Finally integration by parts on Lipschitz tests bounds the left side in (3) by $|b|+\int |v|dt$.

## 3. From scalar slack to local Fourier data

Write $x^{(k)}_i=s_i e^{-ik\theta_i}$, $z_k=1-\widehat\mu(k)$, $q_k=(x^{(k)})^*Bx^{(k)}$. The probability in the [forward reduction](drift-proof.md) is exactly
$$
 \nu=\sum_i p_i\eta_i^+ + (s^\top B s)m
     =\sum_i p_i\eta_i^- + (s^\top B s)m .
$$
It is feasible, and $q_k=1-\widehat\nu(k)$ for $k\ne0$. At an active frequency $|z_k|=1$, the contraction hypothesis gives
$$
 \|(B-z_k I)x^{(k)}\|^2
 \le 2(1-\operatorname{Re}(\overline{z_k}q_k)).
$$
The same inequality holds for $B^\top$ on $x^{(-k)}$ with the same $z_k$ since $B$ is real and the corresponding scalar is again $q_k$. For $s_i>0$, divide row $i$ of each residual by the corresponding input coordinate. This gives exactly $\widehat\mu(k)-\widehat\eta_i^\pm(k)$. Dropping any zero-amplitude rows only decreases the residual sum. The dual identity
$$
 \int R\,d\nu+\sum_{k\ge1}a_k(1-\operatorname{Re}(\overline{z_k}q_k))=\delta
$$
therefore implies, for either sign,
$$
 \sum_i p_i h_i^2\le C\delta,\quad
 h_i^2:=\sum_{k\in\Lambda}\frac{|\widehat\eta_i^\pm(k)-\widehat\mu(k)|^2}{k^2}.
$$
Also $\sum_i p_i l_i\le C\delta$ for $l_i=\eta_i^\pm(I^c)$ since $R$ is bounded below by a positive constant outside $I$.

Apply (3) to $\eta_i^\pm|_I-\mu$. Dropping the exterior mass changes the sampled norm by at most $l_i(\sum_{k\ne0}1/k^2)^{1/2}$. Thus for $D_i=\|\eta_i^\pm-\mu\|_{\rm BL}$,
$$
 D_i\le C(h_i+l_i),\qquad \sum p_iD_i\le C\sqrt\delta.
$$
In particular the mass error is at most $D_i$. Normalization changes an integral of any test bounded by one by at most the mass error, even under the zero-mass convention. On the circle a 1-Lipschitz test can be centered to have supremum norm at most $\pi/2$. By [Kantorovich–Rubinstein duality](https://www.math.ucla.edu/~wgangbo/Cedric-Villani.pdf#page=221) $W_1(\rho_i^\pm,\mu)\le\pi D_i$. It is also bounded by $\pi$. Consequently its square is bounded by $C(h_i^2+l_i)$, using the trivial bound for $l_i>1$. This proves the first assertion of (2) without any uniform bound on the row masses.

## 4. Equidistribution of the vertex phases

For any centered 1-Lipschitz test $f$, approximate
$$
 \int f\,d(\sigma*\mu)=\sum_i p_i\int f(\theta_i+t)\,d\mu(t)
$$
by replacing $\mu$ by $\eta_i^+$. The preceding mean bound on $D_i$ costs at most $C\sqrt\delta$. The resulting expression is exactly $\sum_j p_j\eta_j^-(\mathbb T) f(\theta_j)$. The incoming mass estimate bounds its difference from $\int f\,d\sigma$ by the same order. Thus $W_1(\sigma,\sigma*\mu)\le C\sqrt\delta$.

The density of $\mu$ is bounded below on a nonempty interval. A fixed high convolution power $\mu^{*r}$ therefore dominates $\alpha m$ for some $\alpha>0$. Indeed the $r$-fold convolution of the restricted constant density is continuous for $r\ge2$ and strictly positive on the interior of the sum interval, whose length can exceed $2\pi$. Periodize and use compactness. Convolution by any probability is nonexpanding in $W_1$ by coupling with the same step. Convolution by $\mu^{*r}$ contracts distance to $m$ with factor at most $1-\alpha$, by splitting off the common uniform mass. Telescoping now gives
$$
 \alpha W_1(\sigma,m)\le r W_1(\sigma,\sigma*\mu).
$$
This proves the second assertion of (2).

## 5. Counting edges

Each conditional probability has support size at most $d_i^\pm+1$. The interval argument for sharpness in [the uniqueness proof](drift-unique.md) gives $W_1(\rho_i^\pm,\mu)\ge c_0/(d_i^\pm+1)$. This proves the first inequality in (1). By Markov's inequality at least half the vertex probability lies on vertices with **both** degrees plus one at least $c_1/\sqrt\delta$, for suitably small $c_1$. Call this set $S$. To send the uniform law to $\sigma$ one must send at least $1/2$ of the mass to $S$'s phases. The arcs of radius $\pi/(4|S|)$ around these phases have total uniform mass at most $1/4$. Thus $W_1(\sigma,m)\ge\pi/(16|S|)$, so $|S|\ge c_2/\sqrt\delta$. Counting outgoing edges at these vertices proves $E\ge c_3/\delta$ for small positive $\delta$. Larger deficits are absorbed into the constant in (1). Exact zero deficit is already excluded by [finite nonattainment](drift-nonattainment.md).

## Scope

The use of an operator contraction in Section 3 is essential to this proof. A numerical radius bound at a boundary point controls a Hermitian combination of forward and backward actions. It need not give an approximate eigenvector of the original matrix. The budget counts nonzero directed entries and imposes no minimum edge weight. Existing ingredients include classical sampling, duality for transport, compactness and contraction by a common probability component. The proposed new implication is the local law and sharp degree and edge orders under this precise normalization. Priority remains unresolved.

## 6. Stronger operator conclusion and a boundary case

In fact the **unnormalized** errors satisfy $\sum_i p_i D_i^2\le C\delta$ for either sign. To see the extra step, put $H=\operatorname{sym}B$. Then $0\preceq H\preceq I$ and
$$
 \|Hs\|^2\le s^\top Hs\le\delta/\int R\,dm ,
$$
since the uniform component of $\nu$ contributes to the dual slack. The denominator is positive by strict exclusion of the open lower half. At a positive-amplitude row the two masses sum to $2-2(Hs)_i/s_i$. Thus $l_i\le 2+e_i$ with $e_i=2|(Hs)_i|/s_i$. Multiplying by $l_i$ and using $2e_i l_i\le e_i^2+l_i^2$ gives $l_i^2\le4l_i+e_i^2$. The required bound follows from Section 3.

For real Lipschitz $f$ put $(Jf)_i=s_i f(\theta_i)$, $(K_\pm f)(t)=\int f(t\pm u)d\mu(u)$. We obtain
$$
 \|P J f-JK_+ f\|_2+\|P^\top J f-JK_- f\|_2
 \le C\sqrt{\delta}\,\max(\|f\|_\infty,\operatorname{Lip}(f)).
$$
Indeed each positive-amplitude row costs at most $s_i D_i$ times the test norm. At a zero-amplitude row, $0\le(Ps)_i,(P^\top s)_i\le -2(Hs)_i$, and positivity bounds the absolute output there. In particular $\|Bs\|+\|B^\top s\|=O(\sqrt\delta)$, and for **each** frequency, active or inactive, $\|(B-z_k I)x^{(k)}\|\le C(1+|k|)\sqrt\delta$ by real and imaginary parts. For $k=0$ take $z_0=0$. This gives an approximate action on functions of the observed phase. The claim does not control arbitrary orthogonal directions.

Here is an exact warning for the numerical radius. Take $B$ with diagonal $3/4$, top right entry $-1/2$ and bottom left zero. Its symmetric part is positive, and $w(B)=1$ by $|x_1 x_2|\le1/2$ on the unit sphere. At $x=(1,-1)/\sqrt2$ and $z=1$, the numerical value is one while $\|(B-I)x\|=1/4$. Thus the row residual estimate fails under that normalization. This does not refute the sparsity conclusion for numerical radius.

[LocalLaw.lean](LocalLaw.lean) checks the complex residual inequality, treatment of zero entries, the row identity, finite weighted sums, the exterior mass inequality, a zero-row estimate and the scalar telescoping step. The sampling and measure estimates remain hand arguments.

Run **python3 -W error drift_local_check.py** with NumPy 2.2.5. The [floating stress test](drift_local_check.py) checks both row conventions on 120 nonuniform matrices including zero and tiny amplitudes, the two-by-two obstruction, and five circulant examples with thresholded tiny weights. The dimension-squared deficit in the examples ranges from about 1.77 to 1.86 using the rounded value of the constant. These numbers illustrate scale and supply no proof of an asymptotic coefficient.
