# The complete trace threshold when the signed minors agree in sign

> **Later result.** The [complete power classification](power-signs.md) addresses the remaining trace question in four dimensions. Statements of open cases below describe this earlier stage.


Measure a parallelogram in four dimensions by the $\ell_p$ norm of its six coordinate areas. Take two planes that can be oriented so that no coordinate area is strictly positive on one and strictly negative on the other. The magnitudes can change arbitrarily. In particular there is no assumption of a common diagonal orbit, comparable aspect ratios or small displacement.

**Proposed theorem.** For $1<p<\infty$ the scalar trace inequality
$$
 \operatorname{tr}(P_p(T)P_p(U))<2
$$
holds for every such pair of distinct planes exactly when
$$
 \boxed{p_0\le p\le4},\qquad 2^{1-p_0/2}=2p_0-1,\qquad p_0=1.167278434\ldots .
$$
Here $P_p$ is the normalized first-variation projection from [the trace theorem](power-trace.md). Zeros are allowed. The condition on signs is independent of the order used to list the minors, and invariant under flipping any ambient coordinate for both planes. In particular the result holds on the totally nonnegative Grassmannian, where representatives have all ordinary ordered minors nonnegative.

The [diagonal examples](power-orbit.md) give the failures outside the interval. The [global proof](power-trace.md) covers $7/5\le p\le4$ with no sign restriction. The work below closes the remaining interval for pairs in a common closed orthant. The proof combines hand estimates and a finite integer calculation. For completely unrestricted pairs, a global failure in the lower gap would require **both** a strict agreement and a strict disagreement among the nonzero corresponding signs, regardless of orientation. Such pairs remain unresolved. The result on an orthant alone does not establish the atomic condition for all distributions supported there. The image of an averaged projection need not be known to stay in that orthant.

## 1. The scalar comparison

We prove the sufficient inequality (5) in the [midpoint reduction](power-center.md). Here is a summary to make clear what is left. For $p$-unit representatives, pair coordinates as $(12,34),(13,-24),(14,23)$. The coordinate ratios of the half difference to the midpoint lie in $[-1,1]$. Write
$$
 a=p-1,\quad b=(1+a)/2,\quad k=2^{1-b},\quad
 \sigma=\min(a/b,(1-2a)/(1-a)).
$$
Throughout $a_0=p_0-1\le a\le2/5$, so $\sigma\ge2/7$. The signed cross pairing of one representative with the other after swapping partners can be taken negative in the adverse case. The midpoint proof handles all sign patterns of the three midpoint products except two positive and one negative. Normalize the negative one to $-1$ and the positive sum to $1-y$, where $0<y<1$.

Let $1\ge r\ge s\ge0$ be the absolute ratios in that negative pair, and let $\epsilon$ be the sign of their product before absolute values, either choice if zero. Define
$$
 A(x)=\frac{(1+x)^a+(1-x)^a}{2},\qquad
 D(x)=\frac{(1+x)^a-(1-x)^a}{2x},\qquad D(0)=a.
$$
Write $A_1=A(r)$, $A_2=A(s)$, $D_1=D(r)$, $D_2=D(s)$. Put
$$
 q=rs,\quad h=\sqrt{A_1A_2},\quad d=\sqrt{D_1D_2},\qquad
 S=\tfrac12\left(r\sqrt{A_2D_1}-s\sqrt{A_1D_2}\right)^2 .
$$
The key is to retain $S$, the cost of unequal relative changes. The other four coordinates contribute a scalar $0\le z\le k(1-y)^b$. Set
$$
 B_\epsilon=\frac{a|y+\epsilon q|(1-y)^{b-1}+qd}{y}.
$$
Dividing the earlier inequality by $y$ and completing the square gives the following target.
$$
 2^{1-a-(1-b)\sigma}z^\sigma(1-y)^{a-b\sigma}
 < h^2-\epsilon qd^2+2(z+h) B_\epsilon+S/y . \tag{1}
$$
Indeed the cross term before dividing by $y$ satisfies
$(A_1s^2D_2+A_2r^2D_1)/2=hqd+S$. This accounts for both copies of $hqd$ on combining it with the other terms. The left side of (1) is at most $k^2(z/k)^{2/7}$, since $z/k\le1$ and $a-b\sigma\ge0$.

For any $K\ge k$ and $B>0$, the left side minus $2zB$ is bounded above by
$$
 \Phi_K(B)=\max_{0\le x\le1}\{K^2x^{2/7}-2KBx\}
 =\begin{cases}
 K^2-2KB,&7B\le K,\\
 (5/7)K^2(K/(7B))^{2/5},&7B>K.
 \end{cases} \tag{2}
$$
Use $x=z/K$ and then differentiate. This removes $z$. Also $B_+\ge B_-+2aq$, since $\min(y,q)\ge yq$.

## 2. A hand proof around the only limiting equality

Assume $r\le3/8$. Write
$$
 R=(r^2+s^2)/2=q+\delta,\quad \delta=(r-s)^2/2,\quad
 m=1-b,\quad c=(1-a)(2-a)/6 .
$$
The following estimates follow directly from the binomial series and the upper slope estimate in [the midpoint proof](power-center.md).
$$
 A(x)\ge1-a x^2/2,\quad
 a(1+cx^2)\le D(x)\le a(1-x^2)^{-m}\le1.08a,\qquad 0\le x\le3/8.
$$
For the first estimate, bound the absolute even coefficients of positive degree by the first one $a(1-a)/2$ and use $(1-a)/(1-x^2)<1$. Thus
$$
 h^2\ge1-aR,\quad h\ge.97,\quad 1-h\le .51aR,\quad
 d\ge a(1+cq),\quad S\ge.97a\delta.
$$
For $d$ use $(1+cr^2)(1+cs^2)\ge(1+cq)^2$. For $S$ use $A_2D_1\ge A_1D_2$ by monotonicity. The extra $2aq$ in $B_+$ covers the change of sign in (1), since $2ah\ge d^2$. We need only the minus case here.

We have
$$
 B_-\ge a+acq+a(m-c)(y-q)_+ . \tag{3}
$$
For $y\le q$ use $B_-\ge d$. For $y\ge q$, use $(1-y)^{-m}\ge1+my$. The excess over (3) is at least $ac(y-q)^2/y$. In particular
$$
 S/y + 2h a(m-c)(y-q)_+\ \ge\ (4/3)a\delta .
$$
For $y\le.7$ this follows from $S$ alone. Otherwise use $m-c=(1-a^2)/6\ge.14$, $\delta\le.071$ and $q\le.141$.

Take $K_0=1+2a_0=2^{(1-a_0)/2}$. Then $k\le K_0$ and $1/6<a_0<.168$. The function $ac$ increases up to $.4$ by differentiation, and $c(a_0)>1/4$. In (2) use $B_*=a_0(1+q/4)$, with $7B_*<K_0$. The envelope is $K_0-2K_0 a_0 q/4$. In the term $2hB_-$ we may retain the larger lower estimate $2h(a+a_0 q/4)$ as well as the excess in (3). Thus right minus left in (1) is at least
$$
 2(a-a_0)-a(1+1.02a)R
 +[a_0+(h+K_0)/2]a_0 q+(4/3)a\delta .
$$
The square bracket exceeds $1.30$. Moreover $a(1+1.02a)\le1.18a_0+2(a-a_0)$ by subtraction and $a\le.4$. This proves strict positivity for $R>0$ since $R\le1$. When $R=0$, $y>0$ gives $B_->a$ directly and the comparison is again strict.

## 3. A finite check away from the limiting equality

For $r\ge3/8$ use $K=1.335$, an upper bound since $1.335^{12}>32$. Move the entire square cost into a lower bound for the slope using $z+h\le1+K$.
$$
 2(z+h) B_\epsilon + S/y
 \ge 2(z+h)\left(B_\epsilon+\frac{S}{2(1+K)y}\right).
$$
A lower bound on the modified minus slope is obtained by minimizing over $q\le Y\le1$. If $y<q$ replace it by $Y=q$, using $B_-\ge d$ and $S/y\ge S/q$. Otherwise use $Y=y$. On the four successive quarter intervals in $[0,1]$, take $\lambda=1,7/6,7/5,17/10$, respectively. Then $(1-Y)^{-m}\ge1+m\lambda Y$ for $Y<1$. Indeed the first three nonconstant terms give the multiplier $1+(1+m)Y/2+(1+m)(2+m)Y^2/6$ with $m\ge.3$. At $Y=q=1$ the lower bound follows directly. We get
$$
 a+\frac{q(d-a)+ S/[2(1+K)]}{Y}
       +a(1-a)\lambda(Y-q)/2. \tag{4}
$$
For each fixed $Y\ge q$, the first two terms together increase in $a,d,S$ when varied independently, since $1-q/Y\ge0$. This matters when using bounds that depend on the exponent.

The [integer verifier](orthant_boxes.py) bisects boxes in $(r,s,a)$, starting with
$$
 [3/8,1]\times[0,1]\times[171/1024,410/1024] .
$$
It intersects with $s\le r$ and takes the enclosing rectangle. The exponent endpoints cover the range by an integer power comparison in the program. Denote lower and upper bounds by subscripts $-,+$. For a box with $a\ge a_-$ put
$$
 M_-=q_-(d_--a_-)+S_-/[2(1+K)].
$$
In each quarter interval minimize
$$
 M_-/Y + c_-(Y-q_+)_+,\qquad c_-=a_-(1-a_-)\lambda/2 .
$$
This bounds (4) minus $a_-$ from below. The constraint $Y\ge q$ may now be dropped. The only candidates are endpoints, the kink, and $\sqrt{M_-/c_-}$ on the increasing-linear side of the kink. There the value is $2\sqrt{M_-c_-}-c_-q_+$. Take the minimum over the four intervals and add $a_-$ to obtain $B$. We finish each box with the following two tests.
$$
 (A_1A_2)_-+q_-(D_1D_2)_-+2h_- B>\Phi_K(B),
$$
$$
 (A_1A_2)_--q_+(D_1D_2)_++2h_-(B+2a_-q_-)>\Phi_K(B+2a_-q_-).
$$
For the plus sign the extra $2a_-q_-$ was taken before any replacement of $y$.

### Bounding the entries and checking the computation

$A(x)$ decreases in $x$ and $D(x)$ increases in $x$ by their respective binomial series. Also $D$ increases with the exponent, immediately from its definition. For $A$ one can separately bound the two powers. An additional lower bound uses the fact that $(1-A(x))/a$ decreases in $a$, since each coefficient of $x^{2l}$ after the division is a positive constant times $\prod_{j=1}^{2l-1}(j-a)$. Endpoint values follow by continuity. In $S$ use the larger of zero and the lower bounds for the difference before squaring, including $(r-s)\sqrt{A_2D_1}$.

The integer scale is $2^{32}$. Each enclosure $[L,H]$ for $x^{j/1024}$ is independently checked by $L^{1024}\le x^j\le H^{1024}$ after scaling. All roots in lower bounds round down, upper roots round up. The second branch of (2) is tested by raising positive quantities to the fifth power. A [second implementation](orthant_recheck.py) receives the terminal boxes and recomputes their bounds in rational arithmetic. It also checks the subdivision tree and volume. A floating estimate only initializes a search for a bracket, whose endpoints are verified by integer comparisons.

Run **python3 -W error -B orthant_recheck.py** with the standard library. The integer proof checks 1,590 distinct dyadic power enclosures and 1,831 terminal boxes. Eight lie entirely outside $s\le r$. The rational test checks both signs on the remaining 1,823 boxes. The two programs share the mathematical inequalities and the choice of subdivision. Agreement will not expose an error common to those inequalities.

## 4. Scope

[Orthant.lean](Orthant.lean) checks nine algebraic steps including the envelope implication in the small region, the square estimate and the change of the denominator in the large region. The finite box computation is a Python verification. The reductions, real power estimates and geometric interpretation remain hand proofs pending independent review. The calculation is for coordinate-minor areas of two-planes in four dimensions, in the setting of [De Rosa and Tione, Remark 6.4](https://arxiv.org/pdf/2011.09922#page=26) and [De Rosa, Firester and Tsiamis, v2](https://arxiv.org/abs/2609.20459). Neither the general lower gap for SAC nor the full hierarchy in [Geometry of the Atomic Condition](https://arxiv.org/abs/2607.22782) follows from this restricted theorem. Historical priority remains undetermined.
