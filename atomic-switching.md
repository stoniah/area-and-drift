# Can a family of projections come from one area?

Start with **any continuous choice** of a projection $P_T$ onto each $k$-plane $T$ in $\mathbb R^n$, with $0<k<n$. No area is given. The kernels can be oblique. For each such projection shrink its kernel directions by an arbitrary factor between zero and one, fixing its range. Can some fixed norm of exterior vectors make every such operation nonexpanding? Can the prescribed projections be recovered as the first variations of a single area?

A spectral test answers both questions at once, with a non-strict version of the scalar atomic condition. If the test fails, **one finite repeating sequence** of shrinkages causes exponential growth. The proof uses the fact that simple inputs remain simple and that a path of planes can return a vector to its original ray. No prior differentiability of the projections is needed.

## 1. The equivalence

Let $E=\Lambda^k\mathbb R^n$. For $0\le b\le1$ put
$$
 W(T,b)=\Lambda^k(P_T+b(I-P_T)),\qquad R_T=W(T,0).
$$
A word is a finite product of these maps. The empty word is allowed. The following are equivalent.

1. Every word has spectral radius at most one. Testing just $b>0$ suffices.
2. All words have uniformly bounded operator norm in Euclidean exterior coordinates.
3. There exists a norm on $E$ for which every $W(T,b)$ is nonexpanding.
4. There exists a positive even degree-one homogeneous $C^1$ function $F$ on nonzero simple vectors whose normalized first variations are the prescribed $P_T$, and
$$
 \operatorname{tr}(P_S(I-P_T))\ge0\qquad\text{for all }S,T . \tag{1}
$$

The area $F$ is unique up to scaling. Every common norm in (3) restricts to that same area up to scaling, even if it is nonsmooth elsewhere. The strict version of (1) for distinct planes is SAC. The theorem includes the weak version and does not infer strict positivity from boundedness.

There is also a projection-only version. Use just the letters $R_T$ in (1)–(3) of the list. Replace the trace inequality in item 4 by the requirement that every $R_T$ be area-nonincreasing on simple inputs, with $F(0)=0$. These conditions are again equivalent. This distinguishes the endpoint projection problem from the stronger demand on partial shrinkages.

## 2. Boundedness from spectral tests

By continuity each zero-factor letter is a limit of positive-factor letters. The spectral radius is continuous in finite dimension. Moreover each $R_T$ has rank one with range $\Lambda^kT$, and fixes that line pointwise. By continuity and compactness of the Grassmannian, there is a uniform $\delta>0$ such that $R_T$ retains at least half the Euclidean length of every simple vector on a plane within distance $\delta$ of $T$.

Every ordered pair of planes can be joined by at most $m$ such steps, with $m$ independent of the pair. For example take a finite $\delta/4$-net, connect its centers through overlapping open balls of radius $\delta/3$ by connectedness, and include the two endpoints. For a word $U$ and a Euclidean unit simple $v$, either $Uv=0$ or $Uv$ is simple. Follow its plane back to that of $v$ by a word $V$ of at most $m$ projections. Then $VUv=\alpha v$ with $|\alpha|\ge2^{-m}\|Uv\|_2$. The spectral test implies $\|Uv\|_2\le2^m$. A Euclidean orthonormal exterior basis consists of simple inputs, yielding a uniform bound on all of $E$. This works for either set of letters.

Boundedness gives a common norm $\nu(v)=\sup_U\|Uv\|_2$ by including the empty word. A common norm implies the spectral test. These last two observations are standard.

## 3. Recovering a smooth area from a possibly rough common norm

Let $F$ be the restriction of any common norm to simple vectors. On a local smooth section $t(x)$ of nonzero representatives of planes, use
$$
 R_x t(y)=a(x,y)t(x).
$$
Here $R_x$ denotes the projection associated with the plane at $x$. We have $a(x,x)=1$, and the derivative in $y$ is continuous jointly because the projections are continuous and the section is smooth. For nearby $x,y$,
$$
 \log a(x,y)\le\log F(t(y))-\log F(t(x))\le-\log a(y,x).
$$
Both outer terms have the same first-order expansion $\partial_2 a(x,x)(y-x)+o(|y-x|)$ by continuity, without differentiating in the first variable. Thus $F$ is $C^1$ there. Homogeneity and evenness give the full simple-cone assertion.

For an ambient variation $I+hD$ at $T$ the projection factor on the chosen frame is the determinant of $I_T+hP_TD|_T$ with derivative $\operatorname{tr}(P_TD)$. The preceding squeeze, or first variation at equality, gives exactly this derivative of $\log F$. Hence the first variation projections are the prescribed ones. Any two such areas have identical logarithmic derivatives, so their ratio is constant on the connected Grassmannian.

For the partial shrinkages $b=e^{-t}$ write $K_D$ for the exterior derivation that applies $D$ to one factor at a time and sums. Then
$$
 W(T,e^{-t})=e^{-tK_{I-P_T}}.
$$
The derivative of the logarithm of area at time zero on $S$ is $-\operatorname{tr}(P_S(I-P_T))$. Nonexpansion gives (1). Conversely (1) makes area nonincreasing at every time along this flow, since the current plane is again a plane. Continuity gives the endpoint. For either family of letters, nonexpansion on simple vectors passes to their convex hull. In detail the symmetric compact convex hull of all simple $F$-unit vectors contains a neighborhood of zero because simple vectors span. Its gauge is a common norm on the entire space. At a simple input $t$, applying $R_T$ to this hull shows its intersection with the line of $t$ is exactly the prescribed unit segment. Thus the gauge agrees with $F$ there.

## 4. Strict accretivity and the exceptional line

For the common convex hull norm $\nu$ just constructed, if SAC holds then for each $T$,
$$
 \ell(K_{I-P_T}v)>0 \quad\text{for every }v\notin\Lambda^kT
 \quad\text{and every }\ell\in\partial\nu(v).
$$
Indeed decompose a unit $v$ as a finite convex combination of simple unit vectors. Every norming functional at $v$ norms each positive-weight term. Its value on the derivative of each simple term equals the corresponding derivative of area, by touching from below for both signs of the variation. The values for $K_{I-P_T}$ are nonnegative and at least one is positive off the specified line. On the line the derivation vanishes. Conversely such positivity for a common norm implies SAC by the same touching argument at simple vectors.

This is a special family for the [question on simultaneous accretivity raised by Kolasiński](https://mathoverflow.net/questions/504753/existence-of-a-norm-for-which-a-family-of-operators-is-accretive). For general compact families boundedness of the generated semigroup is still a criterion, but the exterior return argument and recovery of a $C^1$ area here use the full system of projection lines. The result gives no smoothness for the common norm off the simple cone.

A convention matters in comparing [Jakimiuk, Kolasiński and Leśniak, 8.20–23 and 11.5](https://arxiv.org/pdf/2607.22782#page=33). In the displayed cardinality condition in 8.20, a single unit vector with all pairings zero would automatically have its negative too, by symmetry of a norm. Our operators vanish on a whole line. Our assertion allows **one exceptional unoriented line**. In the literal cardinality convention of v1, the vector unit sphere contains two exceptional points on that line. The test with the canonical operators addresses SAC. It does not characterize arbitrary exposing covectors in EC.

In particular the [quartic result for two-planes](quartic-atomic.md) supplies a family with a common accretive norm, although the given coordinate fourth norm need not even contract all the endpoint projections. The [four-dimensional power window](power-window.md) gives a complete answer for the endpoint version in that example. The intermediate shrinkage question on the remaining powers requires a separate trace estimate.

The proof is by hand. The orbit norm construction, first variation and the semigroup criterion for accretivity are standard. Priority of the spectral reduction and recovery statement is unverified.

## 5. Relation to matrix semigroup results

The passage from a spectral condition to boundedness also follows from classical joint spectral radius theory. See [Wirth, Theorem 1.1 and the preceding discussion](https://www.fim.uni-passau.de/fileadmin/dokumente/fakultaeten/fim/lehrstuhl/wirth/Publikationen/gsr.pdf#page=4) on the Berger–Wang equality and Barabanov norms, and [Gorban and coauthors](https://arxiv.org/abs/physics/9702021) for simultaneous dissipativity. Indeed this compact family is irreducible. The map $T\mapsto(\ker P_T)^\perp$ on the real Grassmannian is homotopic to the identity by interpolating between $P_T$ and the orthogonal projection. The interpolants still project onto $T$. A self-map homotopic to the identity on this connected closed manifold is onto by mod-two degree. Hence the row covectors of the rank-one exterior projections range over every simple line in the dual and have trivial common kernel. Any nonzero invariant subspace then contains a simple line and so, by the return argument of section 2, all simple lines. The direct bound above avoids both irreducibility theory and topology beyond connectedness and compactness. The geometric issue is which area the common norm must induce.

The rational expanding word for $p=6$ in [the power window](power-window.md) is checked in Lean. The abstract equivalence and differentiability argument in this note have no full formalization.
