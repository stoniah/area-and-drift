# How to verify the drift bound

[Statement](README.md) · [Proof](drift-proof.md) · [Exact grid bounds](drift-verified.txt) · [Relaxed witness](drift-relaxed.txt)

Run **python3 -S verify.py** from this repository. The certificate checks use the Python standard library. Regeneration is optional and is described in the [README](README.md).

## Exactly what the certificate proves

For $n=131072$, $h=2\pi/n$, consider $p_j\ge0$, $\sum p_j=1$, and $Z_k=\sum_j p_j(1-e^{-ikjh})$. Maximize $-\operatorname{Im}\sum_j p_j e^{-ijh}$ subject to all $|Z_k|\le1$. The [data file](drift-witness.txt.gz) begins with $n$, followed by one line for each $j=1,\ldots,n-1$. The three columns are the probability numerator and real and imaginary parts of a complex dual vector $v_j$, scaled by $10^{20}$. The checker restores $p_0$ by subtraction and sets $v_0=0$.

* For a lower bound divide the sine objective by $M=\max(1,\max_k |Z_k|)$ using an upper enclosure of $M$. The corresponding feasible probability is $p/M+(1-1/M)\delta_0$.
* For an upper bound compute an upper enclosure $u$ for the maximum of zero and
$$
 \sin(jh)-\operatorname{Re}\sum_k \overline{v_k}(1-e^{-ikjh})
$$
over all nodes. Then the optimum is at most $u+\sum_k|v_k|$ by multiplying by the probabilities and taking real parts. This works for **any** dual vector. Also verify $\sum\operatorname{Re}v_k\ge0$, used by the direct Lean implication for graphs. The [rounding argument](drift-proof.md) adds at most $5/n^2$ to the upper bound. The finite interval is $[0.6335452519558,0.6335452519590]$. The upper endpoint for all dimensions is 0.6335452522501.

## Integer arithmetic, including the FFT

[drift_verify.py](drift_verify.py) works in units $1/Q$ with $Q=10^{56}$. Integer square roots round down. The extra one in each upper norm estimate safely rounds upward.

1. For the primitive negative-sign root of unity start with cosine zero at $\pi/2$ and take positive half angles. On $[0,1]$ the cosine update $x\mapsto\sqrt{(1+x)/2}$ is Lipschitz with constant at most $1/2$. Flooring after each step gives error at most $2/Q$. The extra floor inside the integer square root has no effect on the floor of the root. The sine magnitude recovered from $\sqrt{1-c^2}$ has error at most $2/\sqrt Q+1/Q$ by the square-root inequality. The computed primitive root has modulus at most one. Repeated multiplication using rounded real and imaginary parts costs at most $2/Q$ per step. Thus the whole table has absolute error at most $\eta=n(4/\sqrt Q+2/Q)$.
2. The FFT uses bit reversal followed by successive lengths $2,4,\ldots,n$. At length $b$ the two length-$b/2$ transforms are combined as $a\pm e^{-2\pi ik/b}d$ by separating even and odd input indices. Every exact partial transform has modulus at most one, since the total absolute input sum is at most one, checked by the stronger sum of absolute components. Given an input error bound $e\le1$, the new error is at most $2e+2\eta+2/Q$ by using the exact unit multiplier on the input error and the table error on the approximate input of size at most two. The script starts at zero error and follows this recurrence at every stage.
3. For the dual, the FFT is applied to the conjugate data so that its real component enters the residual with a plus sign. Both the sine table error and transform error are added to the maximum residual. Final interval endpoints are rounded outwards by integer division. [drift_second.py](drift_second.py) uses the same primitive operations at size 128 on [the smaller file](drift-relax.txt). Its convolution and alias argument are in [the proof](drift-proof.md).

## Searching for certificates

[The small solver](identity_explore.py) uses successively refined tangent cuts. [The large solver](drift_fft.py) alternates a projection onto a product of disks with a probability-simplex projection in Fourier coordinates using relaxed Douglas–Rachford iteration. [drift_generate.py](drift_generate.py) and [drift_relax.py](drift_relax.py) write proposals for the exact checker. This is a discovery method. The conclusions require neither solver convergence nor trust in floating-point output. A second arithmetic implementation is described [here](drift-audit2.md).

## Lean scope

[Drift.lean](Drift.lean). The main theorem **finite_certificate** takes the finitely many trigonometric dual inequalities, signs and disk assumptions, and proves the uniform imaginary-part bound on the actual complex quadratic form of an arbitrary finite admissible matrix evaluated at vectors in polar coordinates. It includes the finite shared-threshold construction, the sine interpolation error via real differentiation, graph phase tests, weak duality and modular reduction. Further lemmas check the mixture argument forcing activity of disk one, and two related algebraic tangent bounds. The formal certificate charges $(2\pi/n)^2/8$. The separate scalar_error lemma takes $\pi^2\le10$ as input.

**Outside Lean** are the integer FFT proof and execution, application of the calculated data to the Lean hypotheses, the circulant lower construction, compactness and moment representation of the region, fractional powers. The bound is a computer-assisted hand proof. The file is not a kernel verification of the nine digits.

## Prior work and normalization

[Chruściński, Denisov, Tarnowski and Życzkowski, equations (42)–(44)](https://arxiv.org/pdf/2504.07903#page=9) normalize a classical generator by the maximum outgoing rate in their column convention. After reversing sign and transposing to a row convention this is the maximum diagonal of the Laplacian. For a directed four-cycle with unit rates this number is one and the largest imaginary magnitude is one, while both the spectral norm and the numerical radius are two. Thus the same cycle has ratio one in the first convention and one half here. Generally the maximum diagonal is bounded by the numerical radius, which is bounded by the spectral norm. Spectral inclusion under the rate normalization alone does not give the present constant.

[Agaev and Chebotarev](https://arxiv.org/abs/math/0508176) use entry bounds for standardized Laplacians. [Cameron, Hall, Small and Wiedemann](https://arxiv.org/abs/2106.00701) study polygonal restricted numerical ranges of digraphs. [Haase, Kunstmann and Vogt](https://www.math.uni-kiel.de/analysis/en/haase/research/hakuvo-arxiv.pdf/at_download/file) treat a sector estimate on $L^p$ for symmetric semigroups. The problem here allows nonsymmetric generators and fixes the complex numerical radius on a Hilbert space.

The Fourier interpolation, separation, fractional powers and elementary moment inequalities are established tools. The specific extremal characterization, enclosure, dimension gap, and restrictions on maximizing measures are proposed results. Priority remains open, particularly in the literature on constrained trigonometric moments.
