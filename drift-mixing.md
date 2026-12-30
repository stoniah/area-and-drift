# Exact finite mixing preserves the whole limiting numerical range

**What is surprising.** The most asymmetric networks in the circle construction are circulants, whose nonreal eigenvalues explain the asymmetry. The same sharp bound can be approached by networks whose transition matrix has **only eigenvalues zero and one**, and becomes exactly uniform after finitely many steps. In fact the whole limiting numerical range survives this restriction. This separates what the norm and numerical range can detect from what an eigenvalue plot can see.

This is a hand proof. The main ingredient for finite mixing is the shift construction of [Mehta and Schulman, Theorem 16 and Appendix B](https://arxiv.org/pdf/1909.12497#page=12). Their aim was a separation between expansion and spectral gap. We give the block calculation to identify the positive part that can carry another transition. The additional steps are a stochastic lifting and a polynomial with nonnegative coefficients that preserves the operator norm bound asymptotically. Priority for this combination is unresolved.

## 1. Precise statement

Use the circle region $\mathcal Z$ and sharp constant $\Gamma$ in [the reduction](drift-proof.md). Let $P$ range over finite doubly stochastic matrices of arbitrary sizes with $P^r=J$ for some positive integer $r$, where $J$ is the averaging matrix of the appropriate size. Then
$$
 \overline{\bigcup_P W\left(\frac{I-P}{\|I-P\|_2}\right)}=\mathcal Z,
 \qquad
 \sup_P\frac{\|(P-P^\top)/2\|_2}{\|I-P\|_2}
 =\sup_P\frac{\|(P-P^\top)/2\|_2}{w(I-P)}=\Gamma .
$$
Here $W$ and $w$ denote complex numerical range and radius. Exclude size one. One can require all entries strictly positive. The denominators need not be exactly one before normalization. The normalized spectrum has just zero and the real number $1/\|I-P\|_2$. The numerical-radius version of the region equality holds as well.

We prove a stronger lifting statement. Given any fixed doubly stochastic $Q$ of size $m\ge2$ with $\|I-Q\|_2\le1$, we construct $P$ as above with $\|I-P\|_2\to1$ and isometries $V$ from the original space into the new one satisfying
$$
 \|PV-VQ\|_2+\|P^\top V-VQ^\top\|_2\longrightarrow0 .
$$
This is approximation on a subspace, without claiming matching spectra or convergence on its orthogonal complement.

## 2. A finite clock with an entrywise shift below it

Choose an integer $b\ge2$, let $n=b^2$, $L=n-1$, $\beta=1/(b(b+1))$, and $\alpha=(b+1)/(b+2)$. Put $T$ equal to the $L$-by-$L$ shift with ones on the superdiagonal. Let $U$ have first row $-{\bf1}^\top/b$ and remaining block $I_L-\beta {\bf1}{\bf1}^\top$. Its columns are orthonormal and perpendicular to the constant vector since $L\beta=1-1/b$ and $2\beta-L\beta^2=1/b^2$. Set
$$
 S=J_n+\alpha UTU^\top,\qquad C=\alpha(0\oplus T).
$$
Then $S$ is doubly stochastic and $S^L=J_n$, while $C^L=0$. Importantly $S\ge C$ **entrywise**.

Indeed in the bottom block the correction to the shift in $UTU^\top$ is at least $-2\beta+(L-1)\beta^2=-1/b^2-\beta^2$. In either border excluding the corner it is at least $-(1-(L-1)\beta)/b=-1/b^2-\beta/b$. The corner is nonnegative. Now $\alpha(1/b^2+\beta/b)=1/b^2$ and $\beta^2\le\beta/b$. This verifies the dominance and nonnegativity. The remaining assertions follow from the orthogonal splitting. This is the Mehta–Schulman clock in orthogonal coordinates.

## 3. Smoothing with a positive polynomial

For $N\ge1$ put
$$
 H_N=\sum_{j=1}^N1/j,\qquad p(z)=\frac1{H_N}\sum_{j=1}^N\frac{z^j}{j}.
$$
Every point $p(e^{it})$ has distance at most $(1+\pi)/H_N$ from the real segment $[0,1]$. For $0<|t|\le\pi$ take $a=\min(N,\lfloor1/|t|\rfloor)$. The first $a$ terms of the numerator differ from $H_a$ by at most $a|t|\le1$. Partial geometric sums have modulus at most $\pi/|t|$, so by partial summation the remaining tail is at most $\pi/((a+1)|t|)\le\pi$ when nonempty. Use $H_0=0$ and handle $t=0$ directly.

For any contraction $D$ with $\|I-D\|_2\le1$, convexity gives $\|I-uD\|_2\le1$ for $0\le u\le1$. Hence
$$
 \|I-p(\alpha T)\otimes D\|_2\le 1+(1+\pi)/H_N.
$$
Indeed the matrix polynomial $I-p(z)D$ has the bound on the unit circle, hence throughout the disk by the maximum principle on scalar pairings. Compress the bilateral shift to $L$ consecutive coordinates, choosing the shift direction to give $T$. Every nonnegative power compresses to the same power of $T$, and Fourier series turn the bilateral polynomial into multiplication by $I-p(\alpha e^{it})D$. This proves the estimate directly.

## 4. The stochastic lifting

Take
$$
 P=p(C)\otimes Q+\big(p(S)-p(C)\big)\otimes J_m .
$$
All entries are nonnegative by the dominance of Section 2 and positivity of the coefficients. Row and column sums are one because $p(1)=1$. On vectors constant in the second coordinate $P$ acts as $p(S)$. On the orthogonal complement it acts as $p(C)\otimes Q|_{{\bf1}^\perp}$. Both are reducing subspaces. Thus $P^L=J_{nm}$ because $p(0)=0$ and $p(1)=1$. By Section 3 on these subspaces, using $D=1$ and the restriction of $Q$ respectively,
$$
 1\le w(I-P)\le\|I-P\|_2\le 1+(1+\pi)/H_N .
$$
The lower bound follows from the eigenvalue one of $I-P$.

Let $u={\bf1}/\sqrt n$ in the clock space and take $Vx=u\otimes x$. On constant letters the intertwining is exact. On the other letters it suffices to approximate $u$ by $p(C)u$ and $p(C)^\top u$. For $1\le j\le N<L$,
$$
 \|C^ju-u\|_2\le j(1-\alpha)+\sqrt{(j+1)/n}
$$
by counting the omitted coordinates and bounding $1-\alpha^j$. The transpose gives the same estimate. By averaging, both errors are at most $N/(b+2)+\sqrt{N+1}/b$. Take $b=(N+1)^2$ and let $N$ grow. Mixing $P$ with a vanishing positive fraction of $J_{nm}$ makes every entry strictly positive, leaves exact finite mixing intact and changes all estimates by a vanishing amount.

## 5. Conclusion and qualifications

The upper inclusion follows from [the forward reduction](drift-proof.md). For the reverse, first approximate any point of $\mathcal Z$ by a numerical value of $I-Q$ from the circulants there. A doubly stochastic $Q$ is a contraction by Jensen's inequality, so Section 4 applies. Lift a unit vector by $V$ and then normalize. Both denominators tend to one, proving the two region equalities and hence sharpness. Finite attainment remains excluded.

This is a statement about increasingly large matrices and potentially long finite mixing times. It gives no uniform upper bound on the mixing time. The normalized eigenvalue need not be one, and imposing $\|I-P\|_2\le1$ before rescaling would break the assertion. Indeed on the zero-mean subspace $I-P$ is then a contraction with every eigenvalue one. Its squared Frobenius norm is at most the dimension and its trace equals the dimension. Expanding the squared Frobenius distance to the identity gives zero, so $P=J$.

## 6. Reproduction

[Mixing.lean](Mixing.lean) checks the two expressions for the lift, nonnegativity, row and column sums and the full positive-power formula for arbitrary finite sizes, including the finite mixing implication under the stated factor identities. The clock estimates, polynomial norm bound and asymptotic argument are by hand.

Run **python3 -S drift_mixing.py** from this directory. The [standard-library check](drift_mixing.py) tests the dominance, orthogonality and mixing identity for four clocks using exact fractions. It builds three illustrative lifts of sizes 12, 27 and 36, verifies exact uniformity at steps 3, 8 and 8 and failure one step earlier, and checks the compressed transition matrix. The target in these examples is half identity and half cyclic shift. These small examples only test the algebra. They are far from the asymptotic regime.

## 7. A necessary cost in mixing time

There is a converse constraint. If $P^r=J$ and $\delta=\Gamma-\|\operatorname{skew}P\|_2/\|I-P\|_2$, then $\delta\ge c/r^2$ for some absolute $c>0$. A [refined choice of polynomial](drift-filter.md) gives an upper bound of order inverse log squared in the mixing time. There is still a gap.

Indeed put $D=\|I-P\|_2\in[1,2]$. In the forward law for $(I-P)/D$ the atom at zero is at least $1-1/D$ because every diagonal entry is at most $1/D$. The [atom estimate](drift-nonattainment.md) yields $D-1\le128\sqrt\delta$. On the zero-mean space let $N$ be the restriction of $P$, so $N^r=0$. Decompose that space orthogonally into the successive differences $\ker N^j\ominus\ker N^{j-1}$, $1\le j\le r$. For any vector $v$ in one layer, $Nv$ is orthogonal to $v$, hence $\|Nv\|^2\le(D^2-1)\|v\|^2$. By Cauchy–Schwarz across layers, $\|N\|^2\le r(D^2-1)\le384 r\sqrt\delta$. If $\delta\le\Gamma/2$, then $\|N\|\ge\|\operatorname{skew}P\|\ge\Gamma/2$. This gives the claim, with larger deficits immediate. The nilpotent flag avoids any dependence on the number of states.
