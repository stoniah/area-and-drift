# Isolated optima with any prescribed finite number of jumps

At each of the [finite grid solutions](drift-ladders.md), for sufficiently large $J$ at fixed $q,p$, the optimum has exactly $q+1$ atoms. The present argument proposes that **every sufficiently close but different cap needs at least $q+2$**. Also the efficiency has a corner at each of these caps. The claim is local to each cap. The neighborhood can shrink as the labels grow. The proven lower bound for the change in size is one.

This is a hand proof using the line dual in [the rank theorem](drift-rank.md). No classification of all finite supports or all corners is claimed.

## 1. Two interpolation matrices

Keep the notation $p,q,J,T,h,u_j,t_k$ of the [grid proof](drift-ladders.md), and put $y_j=h u_j$, $0\le j\le m=\lfloor q/2\rfloor$. Use the frequency classes $0\le k\le m$ up to conjugation. Set
$$
 C_{jk}=\cos(t_k y_j),\qquad S_{jk}=\sin(t_k y_j).
$$
For $C$ use all rows and columns. For $S$ delete the zero row $y_m=0$ and the endpoint column $k=m$ when $q$ is even. Each remaining matrix is square and invertible for sufficiently small $h$. Indeed the limit of $C$ is the finite cosine matrix $(-1)^k\cos(2\pi kj/q)$. Divide the first sine column by $h$. Its first entry tends to $\pi$, and the other columns have first entry tending to zero. The remaining minor tends up to column signs to the discrete sine matrix at indices $1,\ldots,\lfloor(q-1)/2\rfloor$. These matrices are invertible by discrete Fourier orthogonality.

We also need that the last entry of $C^{-1}\mathbf1$ is nonzero for even $q$. The first column is $\mathbf1-\pi^2 h^2(u_j^2)_j/2+o(h^2)$, so after subtracting the first basis vector and dividing by $h^2$ the solution converges to the limiting inverse applied to $\pi^2(u_j^2)_j/2$. Every nonconstant Fourier coefficient of the even extension of $u_j^2=1-b(2j/q)$ is nonzero by the quadratic series in [equation (6)](drift-satellites.md), since the multiples of each residue contribute with one sign.

The matrices stay invertible for nearby peaks at a fixed sufficiently small $h$, preserving the stated nonzero entry. At the endpoint for even $q$ the peak remains fixed by reflection under perturbations of the weights with fixed labels. The relevant peaks are strict and nondegenerate by the derivative factorization, so no other peak classes can become active under sufficiently small perturbations.

## 2. First lock the ratios

Suppose there were optima with at most $q+1$ atoms at distinct caps tending to the given cap. By compact support, continuity of the value function and uniqueness at the limit the laws converge to the grid law. Eventually each of the $q+1$ distinct locations has exactly one approaching atom.

Rescale lengths to make the shortest location agree with its limit. Write the resulting vector as $x+\delta_n$ with $x$ the grid locations. If $\delta_n\ne0$ along a subsequence take $v=\lim\delta_n/\|\delta_n\|$ along a further subsequence. As in the [even resonance argument](drift-even.md), test at frequencies $t+\pi T l_n$ with $l_n$ integers chosen so $\pi T l_n\|\delta_n\|\to a$. The limiting disk condition now holds at every phase vector $tx+av$, for every real $t,a$.

Differentiate the directed test at every $t=t_k,a=0$ in $a$. With $p_{j,\pm}$ the limiting masses at $1\pm y_j$ this gives
$$
 S^\top (p_{j,-}v_{j,-}-p_{j,+}v_{j,+})_j=0
$$
on positive pairs. Thus both outer entries of $v$ vanish since the shortest was fixed. Each other positive pair either has both entries zero or neither. There can also be one singleton at the center.

Average each directed test over $a$ on increasingly long intervals. The oscillatory parts with nonzero $v$ entries disappear. Since equality held at zero, the removed contributions must total at least zero at every test. In class $k$ a removed entry in group $j$ contributes its positive mass times $(-1)^k\cos(t_k y_j)$. Summed over $k=1,\ldots,q-1$ this factor tends as $h\to0$ to
$$
 \sum_{k=1}^{q-1}\cos(2\pi kj/q)=-1\qquad (j>0).
$$
Thus the factor sum is strictly negative already at our fixed sufficiently small $h$ for every possible removed group. This contradicts the nonnegative sums, since $v$ is nonzero but removes neither outer entry. Eventually all ratios are fixed.

## 3. Then lock the scale

Write the actual lengths as $s(1\pm y_j)$ with $s$ near one. Use the variable $y$ for a general length $s(1+y)$. The objective density becomes
$$
 f(y)=\mathrm{constant}+b y-s^2 y^2,\qquad b=2s(1-s).
$$
In this section $t_k$ denotes the possibly perturbed peak in frequency units for the unscaled grid. All active tests belong to these classes. Inactive classes get zero multipliers. Each term in the [line dual](drift-rank.md) has nonconstant part
$$
 \lambda\,(-1)^k\cos(\phi_k+\pi T l+\tau y),\qquad \tau=t_k+\pi T l
$$
for a signed frequency, using conjugation if necessary. Write $z_*(t)$ for the defect of the current measure with the scale $s$ divided out of its lengths, so $z_*(t_k)=(-1)^{k+1}e^{-it_k+i\phi_k}$ at each active peak. Take the small branch of $\phi_k$ there and set it to zero in inactive classes. At $y=\pm y_j$ the extra phase $\pi T l(1+y)$ is a multiple of $2\pi$. Thus values involve only $\phi_k\pm t_k y_j$, while differentiation still brings down the full $\tau$. At the even endpoint $\phi_m=0$ since the disk value and rotation are real. Define signed class moments
$$
 W_k=(-1)^k\cos\phi_k\sum\lambda,\qquad
 H_k=(-1)^k\cos\phi_k\sum\lambda\tau,\qquad
 B_k=(-1)^k\cos\phi_k\sum\lambda\tau^2 .
$$
The dual has finite second moment. At every support point it matches the objective and its derivative, with second derivative at least that of the objective. Taking even and odd parts gives
$$
 S(W\tan\phi)=-b\,y,\qquad SH=2s^2 y,\qquad
 C(H\tan\phi)=-b\mathbf1,\qquad CB\le2s^2\mathbf1. \tag{1}
$$
Products inside matrix arguments are entrywise. For the sine equations omit the zero row and zero column as above.

For even $q$, the last component in $H\tan\phi$ vanishes. The nonzero entry of $C^{-1}\mathbf1$ from section 1 forces $b=0$.

For odd $q$, suppose $b\ne0$. Invertibility of $S$ gives $W\tan\phi=-b H/(2s^2)$. Consequently $C(H^2/W)=2s^2\mathbf1$, interpreting quotients in inactive classes as zero. In the first row $(-1)^k C_{0k}>0$ in every class for small $h$, since $h t_k\to k\pi$. By Cauchy, $C_{0k} B_k\ge C_{0k}H_k^2/W_k$. Hence the last inequality in (1) is equality in the first row. Each active class uses only **one** signed frequency, by the equality case of Cauchy. The second derivative of the nonnegative dual gap is zero at both outer nodes, since both were nonnegative and their average is zero. Now the dual is a finite sum. At these minima the third derivatives must vanish. Their average would be
$$
 \sum C_{0k} W_k\tau_k^3\tan\phi_k
 =-\frac{b}{2s^2}\sum C_{0k}W_k\tau_k^4 ,
$$
which is nonzero, a contradiction. In all cases $b=0$ and $s=1$. The first equation of (1) shows $\phi_k=0$ in every class with a positive multiplier, as well as the endpoint if present.

## 4. Every class is necessary

We first show that for sufficiently small $h$ **every dual certificate** at the original grid uses every class. At this grid the phases $\phi_k$ vanish. Let $a_k$ be the sum of the unsigned multipliers in class $k$. At the outer node the curvature condition reads
$$
 \sum_{k,l}\lambda_{kl}\tau_{kl}^2 (-1)^k\cos(t_k h)\le2,\qquad
 (-1)^k\cos(t_k h)=1+O_q(h^2).
$$
Every frequency except $t_0$ itself has magnitude at least $c_q/h$. Thus the total mass on the other frequencies is $O_q(h^2)$ and $a_0\le 2/t_0^2+O_q(h^2)$.

Compare the dual values at $u_1$ and one. For each $k>0$ the difference of the corresponding signed cosine values tends to $\cos(2\pi k/q)-1<0$. Thus
$$
 h^2(1-u_1^2)\le a_0(\cos(t_0 h u_1)-\cos(t_0 h)),
$$
forcing $a_0\ge2/t_0^2-O_q(h^2)$. The curvature budget left after the actual $t_0$ term is therefore $O_q(h^2)$. This improves the other frequencies' total mass to $O_q(h^4)$ and their total unsigned first moment to $O_q(h^3)$. Since their sines at the outer node are $O_q(h)$, derivative matching there gives
$$
 a_0=\lambda_*+O_q(h^3),\qquad \lambda_*=2h/(t_0\sin(t_0 h)).
$$
The remaining value equations, subtracting the value at one and dividing by $h^4$, now fix $a_k/h^4$ for $k>0$ in the limit. The matrix is, up to sign, the invertible cosine-difference matrix of [the grid theorem](drift-ladders.md). The limiting values are exactly the sums of the strictly positive coefficients in that theorem over each class. In particular no class can be absent, uniformly among dual certificates, for all sufficiently large $J$.

The assertion persists for the hypothetical nearby optima. At fixed $h$ the curvature inequality at the outer pair still bounds the unsigned second moments uniformly, since all its coefficients after averaging have strictly positive signs. Thus from any sequence of certificates one may extract convergent weights on the countable alias indices, without escape of mass, using the second moment bound. The constants converge along a subsequence as well, since the total dual value is bounded and the mass coefficient is nonnegative. At every fixed real length the bounded trigonometric tests pass to the limit by the uniform tail bound. This yields a certificate at the original cap. If a class had been absent on a subsequence it would still be absent, a contradiction.

## 5. Finally lock the weights

All classes therefore occur and have zero phase offset. Write $w_j$ for the current total relative probability in group $j$ and $d_j$ for short minus long probability on a positive pair. The imaginary part of the rotated value vanishes, and the derivative of the directed test in frequency vanishes at the peak. These give
$$
 \sin t_k=\sum_j d_j\sin(t_k y_j)=\sum_j y_j w_j\sin(t_k y_j).
$$
By invertibility of $S$, $d_j=y_j w_j$. Thus the conditional signs have exactly the prescribed bias of the grid construction. The peak values are all equal. At fixed sufficiently small $h$ the local uniqueness of the equal-peak system in [section 2 of the grid proof](drift-ladders.md) forces every probability to agree with the grid law. This forces the cap to agree as well. The contradiction proves isolation.

## 6. A corner at each grid solution

In the positive certificate of [the grid theorem](drift-ladders.md), replace the low test by the convex combination of itself and its alias $t_0+\pi T$ with weight $e$ on the alias. At the nodes all values are unchanged and only the effective derivative frequency changes to $t_0+e\pi T$. Solve the same interpolation system for the weights as functions of $e$. The equations are invertible at zero. Thus positivity persists for small $e>0$. The exact strict contacts, positive second derivatives and quadratic growth of the gap preserve the certificate, as in the even three-point case.

The resulting supporting slope changes. Indeed the derivative values of the original low test at the outer nodes are nonzero and the alias changes them. If the total low coefficient did not change, the remaining grouped weights would be fixed by the value-difference equations. Within each paired high class, the two aliases have identical values and derivative vectors differing by a multiple of that sine column. These high columns alone cannot span the low column by invertibility of $S$. The endpoint column, if present, vanishes. Thus the low coefficient must change. The grouped high coefficients change by at most $O_q(h^2)$ times that change, since their value-difference matrix has bounded inverse and the low test has value differences $O_q(h^2)$. At the outer point the low test value tends to two, while all other test values are bounded. Hence the constant term in the majorant changes. Two different supporting slopes at the same cap prove a corner by concavity.

These arguments use finite systems at a fixed cap followed by a sufficiently-small-$h$ assertion at fixed $q,p$. They do not give effective radii for the isolated optima. Independent review is pending.
