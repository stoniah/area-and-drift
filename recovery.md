# Can an almost rank-two response hide a mixture of planes?

For a plane in four dimensions, let $P_T$ be the response to a linear deformation of its area, normalized by area. This is a rank-two projection, usually oblique. Average these responses over any distribution of planes. If the third singular value is small, how sure can we be that the planes agree?

The [classification](power-signs.md) for the $p$-norm of coordinate areas gives **sharp recovery orders** by a short argument. At the lower endpoint, errors of order one part in ten thousand can in principle hide a spread of order one part in ten. This describes exponents only. The proof gives no calibrated leading constant.

## 1. Two inverse estimates

Let $p_0$ solve $2^{1-p_0/2}=2p_0-1$, assume $p_0\le p\le4$ and set $q=4$ if $p=p_0$, $q=\max(2,p)$ otherwise. For any two subspaces let $\rho$ denote Frobenius distance between their Euclidean orthogonal projectors. For a probability distribution of two-planes $S$, write $M=\mathbb E P_S$. This uses the probability after any reweighting by area.

* Given an observation $D$ with $\|D-M\|_{\rm op}\le\epsilon$, let $T$ be a plane of two leading **left** singular vectors of $D$. Then
$$
 (\mathbb E\rho(T,S)^2)^{1/2}\le C_p(\sigma_3(D)+\epsilon)^{1/q}. \tag{1}
$$
* Given just the kernels $K_S=\ker P_S$ and $K_T=\ker P_T$,
$$
 \rho(T,S)\le C_p\,\rho(K_T,K_S)^{1/(q-1)}. \tag{2}
$$

By the [global inequality](power-signs.md) and its local and upper-power estimates, $G=2-\operatorname{tr}(P_T P_S)\ge c_p\rho(T,S)^q$. Over $p_0\le p\le7/5$ one can instead use $c\rho^2(p-p_0+\rho^2)$ with a common constant. This follows near the diagonal from [the local estimate](power-local.md) and finiteness of the exceptional set, and off it by joint continuity and compactness. This is the only substantial upstream input. The implications below apply to other families satisfying the corresponding trace lower bound.

Write $\Pi_T$ for the orthogonal projector. The matrices $P_T$ are uniformly bounded by continuity and compactness. Since $(I-P_T)\Pi_T=0$,
$$
 c_p\mathbb E\rho^q\le\mathbb E G
 =\operatorname{tr}((I-P_T)(I-\Pi_T)M)
 \le C(\sigma_3(D)+\epsilon).
$$
The last inequality uses $\|(I-\Pi_T)D\|_{\rm op}=\sigma_3(D)$. This gives (1) by monotonicity of power means. In the lower interval the root mean square spread $d$ obeys the more informative uniform estimate $d^2(p-p_0+d^2)\le C(\sigma_3(D)+\epsilon)$.

For (2), idempotence and cyclic trace give
$$
 G=\operatorname{tr}\big([P_S(I-P_T)][(I-P_T)P_S]\big).
$$
The first factor has norm at most $C\rho(K_T,K_S)$ since $I-P_T$ maps into $K_T$ and $P_S$ vanishes on $K_S$. The second has norm at most $C\rho(T,S)$ by the corresponding image argument. Divide by the distance for distinct planes. The same proof gives $\rho(T,S)(p-p_0+\rho(T,S)^2)\le C\rho(K_T,K_S)$ in the lower interval.

## 2. A folding family at the lower endpoint

Here is a direct check on sharpness and on the negative part of the classification. Let $O$ be a two by two rotation by $\pi/4$. Form
$$
 X(r)=\begin{pmatrix}e^{r/2}I\\ e^{-r/2}O\end{pmatrix},\qquad
 k=2^{1-p/2},\qquad a=p-1,\qquad D_r=\cosh(pr)+k .
$$
The sum of powers of the six areas is $2D_r$. Compute the variation in the original coordinates and **then** rotate the last two coordinates by $O^\top$. In these coordinates
$$
 P(r)=\begin{pmatrix} u &e^r(1-u)\\ e^{-r}u &1-u\end{pmatrix}\otimes I_2,\qquad
 u=\frac{e^{pr}+k}{2D_r}.
$$
Indeed the gradient of the two within-block terms of the power sum is radial in each block. The four mixed terms have the same absolute minor $1/\sqrt2$, so their gradient is a common multiple of the gradient of the sum of their squares, also radial in each block. Scaling just the top block shows its contribution to the trace is $2u$. The image and projection property then determine the other entries.

The mean of $P(r),P(-r)$ equals $\frac12\left(\begin{smallmatrix}1&g\\g&1\end{smallmatrix}\right)\otimes I_2$, where
$$
 g=\frac{\cosh(ar)+k\cosh r}{D_r},\qquad
 1-g=\frac{2\sinh^2(r/2)}{D_r}
 \left(\frac{\sinh((2p-1)r/2)}{\sinh(r/2)}-k\right).
$$
The third singular value and the operator distance to $P(0)$ are both $|1-g|/2$. For $r>0$ the ratio in parentheses before subtracting $k$ increases strictly from $2p-1$ to infinity. Its logarithmic derivative has that sign by strict increase of $x\coth x$ on $x>0$, from $\sinh x\cosh x>x$.

For $1<p<p_0$ there is exactly one positive root of $g=1$. At this root $u=e^r/(1+e^r)$, so both off-center projections have the same kernel as $P(0)$. Their mean is **exactly** $P(0)$. Even an atomless probability can have that mean. Mix symmetric uniform distributions on two short intervals of positive radii on opposite sides of the root, reflecting each to negative radii with equal mass. Choose the mixing weight to average $g$ to one.

For $p\ge p_0$, as $r\to0$, $1-g$ has order $r^4$ at $p_0$ and order $r^2$ above it. Uniformly for $p_0\le p\le7/5$ the order is $r^2(p-p_0+r^2)$ by Taylor expansion and strict positivity of the quadratic coefficient of the hyperbolic ratio. In sum and difference coordinates the image is the graph with slope $h=\tanh(r/2)$. The projection block has the form
$$
 \frac1{1+hb}\begin{pmatrix}1&b\\h&hb\end{pmatrix},
 \qquad hb=\frac{1-g}{1+g}.
$$
The last equality follows from the top left entry $(1+g)/2$. The kernel distance to the center thus has order $|b|$. The planes at $r$ and $-r$ are separated by order $|r|$, so by the triangle inequality **any** estimate of their center has root mean square error at least a constant times $|r|$. This proves optimality of both exponents for $p_0\le p\le2$ and of the uniform transition.

For $2<p\le4$ take instead $e_1,e_2+r e_3$. The varying projection block has the same displayed form with $h=r$, $b=\operatorname{sgn}(r)|r|^{p-1}$ by differentiation of the two nonzero minors. The opposite tilts average to a diagonal block, giving $\sigma_3=|r|^p/(1+|r|^p)$ for $|r|\le1$. This proves sharpness for the remaining powers.

## 3. A direct kernel collision above four

In the [signed pair convention](power-window.md) put $y=1-x$ for $0<x<1/2$ and take
$$
 t(r)=(\sqrt x e^r,\sqrt x e^{-r},\sqrt y,\sqrt y,1,-1).
$$
The products sum to zero. Write $M=\sum|t_i|^p$ and let $J$ swap partners. The simple covector giving the first-variation kernel is proportional to
$$
 s=j_a(t)-\frac{x^a+y^a-1}{M}Jt,\qquad
 j_a(z)=\operatorname{sgn}(z)|z|^a.
$$
This is the [first-variation formula](power-window.md) with the normalization undone. The first pair in $s$ has equal entries exactly when
$$
 2(1+y^{p/2})\sinh(ar)+x^{p/2}\sinh((2p-1)r)
 = (1-y^a)x^{1-p/2}\sinh r .
$$
Indeed substitute $M=2(1+y^{p/2}+x^{p/2}\cosh(pr))$ into the difference and use the hyperbolic product formula. For $p>4$ the right coefficient is asymptotic to $a x^{2-p/2}$ and diverges as $x\downarrow0$. After division by $\sinh r$ the left side has bounded initial value and increases strictly to infinity. Thus for small enough $x$ some $r>0$ makes $s(r)=s(-r)$ for different planes. The [earlier upper-side construction](power-window.md) already derives the failure from examples of [De Rosa, Firester and Tsiamis](https://arxiv.org/abs/2609.20459). Here the two equal kernels are explicit up to one scalar root.

## 4. Checking the result

The numerical checks also import [the frame routines](angular.py). These are hand deductions from the proposed computer-assisted classification. The examples of failure and sharpness can be checked independently of its box computations. [Recovery.lean](Recovery.lean) checks selected scalar implications and identities. Run **python3 -B -W error recovery.py** with NumPy 2.2.5, mpmath 1.3.0 and SciPy 1.15.3 for [direct checks](recovery.py) using frame derivatives, including near-degenerate signed pairs. Floating-point checks provide evidence only. No priority claim is made for these estimates.
