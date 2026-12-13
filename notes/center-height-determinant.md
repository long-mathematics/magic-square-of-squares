# Counting primitive squares by the center root

> **12 December update.** The [degree-ten exclusion](short-curves.md) gives a separate route to the stronger count below. A geometric curve of degree at most ten through a distinct rational square must have another Galois conjugate, so only intersections contribute. The argument for higher degrees is unchanged.

Let $N(B)$ count primitive magic squares of nine distinct positive integer squares whose center is $e^2$ with $e\le B$. Fix the positions of the entries and take their positive roots. For $B\ge2$ we have

$$
N(B)\ll B^{1/2}.
$$

Using Carlson's classification of rational curves on the magic-squares surface gives the stronger bound

$$
N(B)\ll_\epsilon B^{3/8+\epsilon}\qquad(\epsilon>0).
$$

The first estimate has an elementary treatment of conics. The second needs only the exclusion of rational quartics meeting the distinct-entry locus. Both estimates allow a finite or an infinite set of solutions.

## The determinant estimate

Let $V\subset\mathbf P^8$ be the surface of the nine roots and $U$ its open subset with nonzero center and distinct squared entries. The six quadrics make $V$ a geometrically integral complete intersection of degree $64$. Its singularities are nodes. The minimal resolution $\pi:S\to V$ is crepant, so adjunction gives $K_S=3H$ with $H=\pi^*\mathcal O_V(1)$. In a positive square every entry and its opposite sum to $2e^2$. The projective height of its primitive root vector is thus at most $\sqrt2 B$. [Surface and branch calculations](../audits/varilly-alvarado.md) · [Auel and Singer, surface invariants](../audits/auel-singer.md)

Salberger's Theorem 0.9(b) covers the rational points of projective height at most $T$ on $V$, with $O_\epsilon(T^{3/8+\epsilon})$ exceptions, by $O(T^{3/16}\log(2T))$ geometrically integral curves. Their degrees are bounded by an absolute constant for this fixed surface. On a rationally defined integral curve of degree $\delta$ in $\mathbf P^8$, the uniform curve estimate of Castryck, Cluckers, Dittmann and Nguyen is $O_{\delta}(T^{2/\delta})$. A geometric component of bounded degree without rational field of definition contributes only $O(1)$ rational points, since they also lie on a distinct Galois conjugate and Bézout bounds the intersection. The covering curves of degree at least eleven therefore contribute

$$
O\big(T^{3/16+2/11}\log(2T)\big)=O(T^{3/8}).
$$

These estimates apply to singular curves and surfaces. [Salberger, Theorem 0.9](https://doi.org/10.1112/plms.12508) · [Castryck, Cluckers, Dittmann and Nguyen, Theorem 2](https://arxiv.org/pdf/1904.13109)

## Curves of degree at most ten form a fixed finite set

Work over $\mathbf C$. An integral plane curve of degree at least three cannot lie on $V$. Every defining quadric would contain its plane. An integral nonplanar curve of degree at least five cannot span a $\mathbf P^3$ inside the ambient space either. Each nonzero restriction of a defining quadric to that span would be an irreducible quadric containing the curve. Two nonproportional restrictions would intersect in degree four. Consequently all restrictions would be zero or proportional, placing a three-space or a quadric surface inside the integral surface of degree $64$.

For a curve $C$ of degree $\delta\le10$ these span restrictions give $p_a(C)<1+3\delta/2$. Lines and conics have arithmetic genus zero. In degrees three and four the nonplanar Castelnuovo bounds are zero and one. In degrees five through ten the span has dimension at least four, giving Castelnuovo bounds $1,2,3,5,7,9$ in order. These are bounds on arithmetic genus, including for singular integral curves.

The strict transform $C'$ maps finitely and birationally to $C$, whence $p_a(C')\le p_a(C)$. Adjunction now gives

$$
(C')^2=2p_a(C')-2-3\delta<0.
$$

Distinct irreducible curves of negative self-intersection cannot represent the same numerical class, since distinct curves on a smooth surface have nonnegative intersection. The Néron–Severi group is finitely generated, so there are at most countably many such curves. For each degree and arithmetic genus the geometrically integral locus in the Hilbert scheme is of finite type. A positive-dimensional such locus over $\mathbf C$ would have uncountably many points. Thus the curves of degree at most ten form a finite set independent of $T$.

## The contribution of this finite set

The center hyperplane has no real points on $V$. If the center vanished, every pair of opposite real squares would sum to zero, making every coordinate vanish. On any real curve meeting $U(\mathbf R)$, the center hyperplane therefore cuts out conjugate pairs with equal multiplicities. Its degree is even. This eliminates curves of odd degree defined over $\mathbf Q$ from the count.

Consider a rationally defined integral conic meeting $U(\mathbf Q)$. It is smooth and is parametrized over $\mathbf R$ by nine real binary quadratics without a common zero. Write $h$ for the center quadratic. It has no real zero, so it has two distinct conjugate zeros. Every opposite pair $f,g$ satisfies

$$
(f+ig)(f-ig)=2h^2.
$$

Choose a rational coordinate $z$ on $\mathbf P^1_{\mathbf C}$ with a simple zero and pole at these two roots. The zeros of the quadratic $f+ig$ are supported on the two roots. Hence $(f+ig)/h=kz^j$ with $k\ne0$ and $`j\in\{-1,0,1\}`$. The normalized signed offset $D=f^2/h^2-1$ is constant when $j=0$. Otherwise it has the form $uz^2+vz^{-2}$ with $uv=1/4$, by adding $kz^j$ and $2/(kz^j)$ to recover $2f/h$.

The four normalized signed offsets of a square can be chosen as $A,B,A+B,A-B$. All four are nonzero as functions when the conic meets $U$. If both $A,B$ are constant then every projective coordinate ratio to $h$ is constant. Exactly one constant would add a nonzero constant term to a nonconstant offset, which is impossible. Thus $A,B$ are both nonconstant, and neither $A+B$ nor $A-B$ can be constant because they have no constant term and are nonzero. Write the two coefficient pairs of $A,B$ as $(u,v),(s,t)$. The product requirements on $A+B$ and $A-B$ add to

$$
\tfrac12=(u+s)(v+t)+(u-s)(v-t)=2uv+2st=1.
$$

This excludes the conic. On the remaining fixed curves of even degree $\delta\ge4$, the uniform curve estimate gives $O(T^{1/2})$ altogether. Taking, for example, $\epsilon=1/16$ in Salberger's exceptional term proves the first estimate.

For the stronger bound, Carlson's rational-curve classification excludes every geometric rational quartic meeting $U$. A quartic has arithmetic genus at most one here. For a fixed geometrically integral quartic of geometric genus one, its rational smooth points either form the empty set or lift to points of an elliptic curve. The Néron–Tate height on the Mordell–Weil lattice bounds their count by $O((1+\log T)^{r/2})$, where $r$ is the fixed rank. Indeed the hyperplane bundle on the normalization has positive degree, so its logarithmic height bounds a positive multiple of the canonical height up to an additive constant. Singular points add only finitely many. All remaining curves in the fixed set have even degree at least six and contribute $O(T^{1/3})$ in total. Combining these estimates with the determinant estimate and $T=\sqrt2 B$ gives the claimed exponent. [Carlson's rational-curve theorem](https://aixiv.online/abs/2612.00004) · [Project audit of Carlson's classification](../audits/carlson-curves.md)
