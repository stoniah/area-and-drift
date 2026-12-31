# Positive residues and a sharper regularity test for the network law

The [interlacing argument](drift-interlace.md) allowed finitely many bad signs and an unknown order of smoothness. The signs can be settled for **every** frequency by bounding the Fourier coefficients in two ways. This part is unconditional. The results that use the interpolation identity still require full contact.

* The first three unused positive disk constraints are exactly **3, 5 and 7**. Here unused means the constraint holds with strict inequality.
* Under full contact there are **no exceptional gaps or complex zeros**. The first divergent even slack moment is already the second. At the specified folded multiples of the endpoint the density fails to be $C^2$ on any neighborhood. If it has finitely many smooth pieces with smooth one-sided extensions, its leading jumps must be corners, so jumps of the first derivative.

## 1. Statement and inputs

Use the notation of [the parity argument](drift-parity.md), including the exact optimizer, any optimal summable dual, $C=u_1/\pi$, $r=-\sin|t|-B''(|t|)$, the even bounded real entire function $F$ of type $\rho\le.09\pi$ and
$$
 \lambda_n=\beta_n+(-1)^n F(n),\qquad \beta_n=C+\widehat r(n),\qquad
 \lambda_j=j^2 a_j u_j/2\quad(j>0).
$$
All these sequences are extended evenly, with $\lambda_0=0$. The proposed estimate is
$$
 \boxed{.01<\beta_n<.628\quad(n\ge1),\qquad
 \sup_n\lambda_n\le1.3.} \tag{1}
$$
In particular at *every* unused positive order $n$ we have $F(n)=(-1)^{n+1}\beta_n$.

Here is the input from the preceding proofs. The $c_j$ are nonnegative, $u_j=1-c_j$, $G=g(0)<2.411$, $g(\pi)=0$, $.2262<c_1<.2264$, $c_3>.191$, $c_5>.120$ and $\Gamma<.634$. We have $.246<C<.247$. The zero coefficient has opposite sign. Indeed $\beta_0=-F(0)=-J$ where $J=(1+B'(\pi))/\pi$ from the seam derivative of $\sin|t|-B(|t|)$. By [the convolution inequality](drift-unique.md), $\sum j^2 a_j c_j\le\Gamma-CG$. Therefore
$$
 |B'(\pi)|\le \sum j a_j |b_j|\le \sqrt{2\Gamma(\Gamma-CG)}<1 .
$$

## 2. Low frequencies, and a small remainder in square mean

For positive $j$ and nonnegative $n$ set
$$
 d_{jn}=\frac1\pi\int_0^\pi \sin(jt)\cos(nt)\,dt
 =\begin{cases}2j/[\pi(j^2-n^2)],& j+n\text{ odd},\\0,&j+n\text{ even}.\end{cases}
$$
The sine and cosine series give
$$
 b_j=d_{j0}+2\sum_{n\ge1}c_n d_{jn},\qquad
 \beta_n=C-d_{1n}+\sum_{j\ge1} 2\lambda_j\, b_j\,d_{jn}/u_j. \tag{2}
$$
All $u_j$ are positive since $c_j\ge0$ and $\sum_{j\ge1} c_j<.706$. The second series uses the $L^2$ formula for $B''$ and is absolutely convergent at each $n$. By sine Parseval, $\sum_j d_{jn}^2=1/4$ at positive $n$. The columns $2d_{jn}$ for positive $n$ are orthonormal.

In addition to the odd lower bounds, the [integer certificate](drift-witness.txt.gz) gives, at $j=2,4,6,8$, respectively,
$$
 |b_j-m_j|<.0005,\quad
 m=(.078,.146,.185,.1068),\quad u_j>.98 .
$$
For each entry $v_j$ in the finite upper bound the complex error from the normalized direction is at most $\sqrt{2\Delta/|v_j|}+5j^2/131072^2$ as in section 2 of the parity argument, with $\Delta<3\cdot10^{-10}$. The checker compares squared rational bounds. In the positive-sign transform used to check the dual, the real part of $v_j e^{ijt}$ is $\Re v_j\cos(jt)-\Im v_j\sin(jt)$. Subtracting it from $\Re v_j$ gives the pairing with $(1-\cos(jt),\sin(jt))$ in our convention. Since $c_j\ge b_j^2/2$, the following are componentwise lower bounds for the first eight $c_j$ in order.
$$
 l=(.2262,.00295,.191,.0105,.120,.017,0,.0055).
$$
Put $b^0_j=d_{j0}+2\sum_{n=1}^8 l_n d_{jn}$. The sum of the $c_n$ over positive odd indices is $G/4$, and over positive even indices it is $G/4-1/2$. Subtracting $l$ leaves less than $.070$ in each parity. Thus $u_j>.93$ for $j=7$ and $j\ge9$, and by the column identity the $\ell^2$ norm of $b-b^0$ on **each** parity is at most $.070$. In particular
$$
 (1-l_j)^2+(|b^0_j|+.070)^2<1\qquad(j=3,5).
$$
These orders are unused and $\lambda_3=\lambda_5=0$.

## 3. Closing a uniform bound

Put $s=\max(1,\|\lambda\|_\infty/1.3)$, finite by [dual regularity](drift-structure.md). We will show $\beta_n\le.628s$ for all $n$, with $\beta_n>.01$ for $n>0$ if $s=1$.

Here is the finite bound in full. Majorize the contribution in (2) divided by $s$ using the sign of $d_{jn}$. Write $A=1.3$. For the nonnegative central part use the bounds
$$
 w_j=\begin{cases}
 2(.246)(.634)/.773,&j=1,\\
 0,&j=3,5,\\
 2A(m_j+.0005)/.98,&j=2,4,6,8,\\
 2A b^0_j/.93,&j=7\text{ or }j\ge9 .
 \end{cases}
$$
Indeed $\lambda_1\le\Gamma u_1/2<.246$. The $b^0_j$ in the last line are positive, by direct evaluation at 7 and by the signs of the summands above 8. Write $I=\{1,2,3,4,5,6,8\}$. By Cauchy–Schwarz the residual costs at most
$$
 e_n=\frac{2A(.070)}{.93}\sqrt{\tfrac14-\sum_{j\in I}d_{jn}^2}.
$$
Only one parity contributes. For positive $n$ put
$$
 U_n=.247+|d_{1n}|+\sum_{j>n}w_j|d_{jn}|+e_n,\qquad
 L_n=.246+|d_{1n}|-\sum_{j<n}w_j|d_{jn}|-e_n.
$$
Since $d_{1n}\le0$, these give $\beta_n/s\le U_n$, and $\beta_n\ge L_n$ when $s=1$.

For $1\le n\le512$, the [rational checker](drift_residues.py) gives $L_n>.024$, $U_n<.606$ with directed rounding in billionths. It takes $j\le1200$ explicitly. For $j>256$ we have $b^0_j\le1/j$ by the explicit denominators and the sums of $l$ on each parity. For $j>1200$ we also have $|d_{jn}|\le1/j$ at these $n$. Thus the upper tail costs at most $2A/(.93\cdot1200)$. For $n>512$, $\sum_{j\le256}w_j<30$, and Cauchy–Schwarz on the remaining part gives the common bound
$$
 \sum_j w_j|d_{jn}|+e_n
 \le 30\frac{2\cdot256}{\pi(512^2-256^2)}
       +\frac A{.93}\left(\frac1{16}+.070\right).
$$
This suffices for $L_n>.01$ and $U_n<.628$.

Now the nonnegative $\lambda_n$ give the alternating one-sided sample bounds for $F$, including zero since $\beta_0<0$. The real Bernstein inequality in [section 5 of the parity proof](drift-parity.md) applied to $F$ itself gives
$$
 \|F\|_{\infty,\mathbb R}\cos\rho\le .628s .
$$
Indeed near a positive absolute maximum use the nearest odd integer and near a negative one the nearest even integer, each within distance one, passing to maximizing sequences if needed. Since $\cos\rho>.959$ we obtain
$$
 \|\lambda\|_\infty\le .628(1+1/.959)s<1.3s .
$$
Hence $s=1$. This proves (1).

## 4. The first three unused orders

Order 1 is active. For orders 2, 4 and 6 we give the short separation check explicitly. On the real line $|F'|\le \rho\|F\|_\infty<.186$. The checker bounds $\beta_2,\beta_4,\beta_6>.17$ and $\beta_3,\beta_5>.08$. Each of these even indices is adjacent to order 3 or 5 where $F>.08$. Thus $F(n)>.08-.186$ at the even indices, so each of the three even multipliers is strictly positive.

For order 7 use the following linear combination of the sine moments $b_k$, $k=2,4,\ldots,16$:
$$
 a=10^{-6}(-887116,-485873,-799984,522762,126640,60622,39378,42309).
$$
Here $a$ is only a row of numbers, separate from the optimal dual. Set $q_j=\sum_k a_k\,4k/[\pi(k^2-j^2)]$ for positive odd $j$. The checker gives $q_1<-.9782$ and $q_j<.0006+\mathbf1_{j=7}$ for $j\ge3$, by direct evaluation through 399 then absolute values at 401. Thus
$$
 c_7\ge a\cdot b+.9782\,l_1-.0006(2.411/4-l_1)>.006 .
$$
The last inequality uses the same witness direction bounds, with the tighter individual intervals in the script. Those bounds also give $c_j<l_j+.0006$ for $j=2,4,6$. Insert these upper bounds and $c_8\ge l_8$ in (2) for $b_7$, dropping the subsequent negative terms, to get $b_7<.106$. The residual norm already gives $b_7>0$. Thus $u_7^2+b_7^2<1$ as claimed.

## 5. No exceptional gaps under full contact

Use $h_n=\beta_n P(n)$ and assume full contact as defined in the [interlacing proof](drift-interlace.md). Then $h_0<0$, every other residue is nonnegative, and $\sum h_n=0$. Pairing terms in that proof now gives the exact identity
$$
 H(z)=\frac{2}{z}\sum_{n\in S}\frac{n^2 h_n}{z^2-n^2}.
$$
As a function of $w=z^2$ the sum on the right converges locally uniformly off the positive poles. It cannot vanish for nonreal $w$ by the sign of its imaginary part, or below the first pole where all terms are negative. Between consecutive poles it decreases strictly from positive to negative infinity with strictly negative derivative. Thus all zeros are real and simple before multiplication by the sine, one per positive gap and its reflection. Restoring the sine gives precisely the parity allocation in the linked note in **every** gap. Before order 3 there are only the required simple integer zeros of $P$. The pole of $H$ at zero cancels the sine zero there. In particular the entire function $F$ has only simple real zeros, one in each gap of odd length and its reflection, with none elsewhere.

Finally the index $j$ in section 5 of that proof must equal one. If $j\ge2$ then $\sum n^2 h_n=0$ by the moment cancellation there, impossible since the $n=3$ term is positive and the only negative residue is at zero. Consequently all the location conclusions hold at order two. In the piecewise smooth case the first jump order is $2j-1=1$. These implications leave full contact itself unresolved.

## 6. Reproduction

Run **python3 -S -W error -B drift_bluestein.py**, **python3 -S -W error -B drift_arc.py** and **python3 -S -W error -B drift_residues.py** in order. The first two provide the prior score bounds and moment inputs. The third uses only rational and integer comparisons with the same witness. This is a computer-assisted hand proof. The coefficient allocation was guided by finite linear programming. The final inequalities do not rely on an optimizer's reported status. Historical priority remains undetermined.

[ResidueSigns.lean](ResidueSigns.lean) checks six selected statements. They cover the envelope closing argument, finite Cauchy–Schwarz remainder, even-order activation, seventh-order slack, the paired-pole identity on the real axis and positivity of a finite moment. The rational comparison program, Fourier expansion, limiting argument and analytic implications are outside Lean.
