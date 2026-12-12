# A uniform genus bound on the magic-square surface

**12 December 2026 · Proposed proof, AI-generated and unrefereed.** [Research guide](../RESEARCH.md) · [Exact check](../code/check_genus_degree.py) · [Audit of Carlson’s inputs](../audits/carlson-curves.md)

Let $C$ be the normalization of an irreducible projective curve on the surface of roots of the nine entries $E+iA+jB$. Work over an algebraically closed field of characteristic zero. Assume that the generic entries are nonzero and pairwise distinct. Write $\Gamma$ for the plane image in $[E:A:B]$, $d$ for its degree, $e$ for the degree of $C\to\Gamma$, and $g$ for the genus of $C$.

**Claim.** Using Carlson’s regularity and rank calculations, one has

$$
n=ed\le 4968(2g-2).
$$

The left side is the degree of the pullback of a line in the plane of entries. In particular, the degree of the original curve in the projective space of roots is at most $2484(2g-2)$ since the map uses quadrics with no common zero. The estimate by itself leaves open the existence of isolated rational points.

For a projection to the line with degree $n$, the ratio $(2g-2)/n$ measures the gain from Riemann–Hurwitz when counting inverse images of branch values. The estimate here keeps that gain bounded away from zero as the degree of the curve increases.

## The differential map

Use [Carlson’s paper, Sections 2–4](https://aixiv.online/pdf/2612.02329v2#page=4), specifically Computation 3.2, Proposition 4.11 and Theorem 1.1. See also the earlier [work on symmetric differentials by Bruin, Thomas and Várilly-Alvarado](https://arxiv.org/abs/1912.08908). The ingredients added here are a full Jacobian calculation, the count on a general line and a comparison with the sign orbit.

In the chart $x=(E-A)/B$, $y=(E+A)/B$ let $u=dy/dx$ denote slope, and put

$$
D=(x^3-x)(y^3-y)((x+y)^3-4(x+y)).
$$

Carlson gives nine regular symmetric differentials of order 24 on the resolution. They have local expressions $N_i(x,y,u) dx^{24}/D^{12}$, where $N_i$ has degree at most 78 in $(x,y)$ and at most 24 in $u$. These differentials are invariant under the group $K$ of order four changing the two signs of $A,B$. Let $\phi$ be the rational map from $\mathbf P^2\times\mathbf P^1$ to $\mathbf P^8$ given by the $N_i$ homogenized to bidegree $(78,24)$. On the affine slope chart it sends a point and a direction to the ratios of the nine differential values.

By Carlson’s Theorem 1.1, $g\ge2$. If $d\le310$, then $e\le 2(2g-2)$ suffices for the claim. Indeed the cover of the normalization of $\Gamma$ on each component is Galois with elementary abelian 2-group, obtained by adjoining square roots of the cell ratios. Inertia orders divide two in characteristic zero. Hence $(2g-2)/e$ is a positive half-integer by Riemann–Hurwitz.

Assume now $d>310$. The tangent lift $\widehat\Gamma$ in the product of the plane with the slope line meets the affine chart generically. The curve $\Gamma$ is not one of the thirteen special lines. At a generic point of the lift the rows

$$
N,\quad N_x+uN_y,\quad N_u
$$

have rank three by Proposition 4.11 of Carlson. Thus $\phi$ is defined and nonconstant on the lift. Indeed differentiation along the lift with respect to $x$ gives $N_x+uN_y+(du/dx)N_u$, which cannot be proportional to $N$. Write $Y$ for the closure of its image.

Let $b$ be the size of the stabilizer of $\Gamma$ in $K$. Its action on the normalization of $\Gamma$ is faithful since $d>310$ and fixed loci in the plane are unions of lines and points. The restricted map from this normalization to $Y$ has degree at least $b$ by invariance. On $C$ the same map is given by sections of the 24th tensor power of the canonical bundle. This follows by pulling back the differentials along the morphism from $C$ to the resolution. Removing any common zero divisor gives

$$
eb\deg Y\le 24(2g-2).
$$

## Why the graph is a curve component

Use the larger matrix with rows $N,N_x,N_y,N_u$. Its four-column determinants have plane degree at most $78+77+77+78=310$ and slope degree at most 94. The potential coefficient of $u^{95}$ vanishes because the leading rows of $N$ and $N_u$ are proportional in degrees 24 and 23.

Take the determinants on columns 1 through 4 and 5 through 8, in Carlson’s order. The following are exact modular results for the two polynomials in $u$.

| Prime | $(x,y)$ | Degrees | Resultant |
| ---: | ---: | ---: | ---: |
| 1,000,000,007 | $(2,6)$ | 94, 94 | 351,509,611 |
| 67,108,859 | $(3,9)$ | 94, 94 | 49,803,434 |

Either row suffices. The formal degree-94 resultant is a nonzero polynomial in $x,y$ over the integers. Thus no common zero of the determinants dominates the plane. This calculation does not assert full rank at every point of a given tangent lift.

On the domain of $\phi$, the lift $\widehat\Gamma$ is a curve component of $\phi^{-1}(Y)$. Otherwise a surface containing the lift maps into $Y$. The ambient map has rank three somewhere by the determinant test, so its image has dimension three. On a general smooth point of the proposed surface the differential has rank at most one along the surface and hence at most two in the ambient space. Both four-column minors vanish identically on it. Therefore it cannot dominate the plane. Its closure must equal $\Gamma\times\mathbf P^1$, by projection and dimension. Every coefficient of both minors then vanishes on $\Gamma$, impossible since some coefficient is nonzero and has degree at most 310. The same argument applies to the $4/b$ different translates of the lift, all of which map to the same $Y$.

## Restriction to a general plane line

Let $L$ be a general line in the plane. On $W=L\times\mathbf P^1$ the map has two-dimensional image. Indeed its differential has rank three on an open subset of the threefold meeting $W$. Denote the surface image by $\Sigma$ and the generic degree on $W$ by $\delta$. We show that

$$
\delta\deg\Sigma\le 828.
$$

Start with the system of bidegree $(78,24)$ and self-intersection $3744$. At the intersection of $L$ with each of the nine cell lines, take the point of the slope fiber tangent to that cell line. In linear coordinates $t,s$ with cell line $t=0$, write the numerator in the direction coordinate $w=dt/ds$. These changes give units on the relevant local charts. Regularity on the double cover implies that the coefficient of $w^j$ has $t$-order at least $12-\lfloor j/2\rfloor$ by Carlson’s Proposition 3.1. Thus every term $t^i w^j$ satisfies $2i+j\ge24$. All sections vanish to order at least 12. In the blowup chart $t=wv$, after removing $w^{12}$ the terms have order at least $2i+j-12\ge12$ at $v=w=0$. Blow up this point too, removing another 12.

At the point of $L$ at infinity put $t=1/x$, $s=y/x$. Then $s=s_0+s_1t$ on $L$ and $u=s-t ds/dt$. Let $N_i^h(t,s,u)=t^{78}N_i(1/t,s/t,u)$. Regularity at the general point of $t=0$ implies

$$
t^{18}\mid N_i^h(t,s,s-tz)
$$

as a polynomial in $z$. Indeed the three factors from the numerator, $dx^{24}$ and $D^{-12}$ give the powers $-78,-48,108$ of $t$. The leading coefficient of $t^9D$ is a unit there. Expanding first around $u=s$ and then restricting to $L$ shows order at least 18 in $(t,u-s_0)$. Blow up once and remove 18.

The resulting divisor $P$ has

$$
P^2=3744-18\cdot12^2-18^2=828.
$$

We check the effect of any further fixed curves. No common component can dominate $L$, since a common zero of the $N_i$ also annihilates the two determinants over a general affine point. If all the degree-24 coefficients vanished at a plane point, the $N$ and $N_u$ rows would each lose a degree there, forcing both degree-94 coefficients to vanish. This accounts for the slope at infinity. Hence the fixed curves are vertical fibers, their strict transforms or exceptional curves. On each $P$ has nonnegative degree. On fibers the degrees are $24$, $24-12-12=0$ or $24-18=6$, and on exceptional curves they are $12-12=0$, $12$ or $18$. The moving part $P'$ is nef, since it has no fixed curve. Thus $P^2-(P')^2=(P+P')\cdot(P-P')\ge0$. Resolving any remaining base points only decreases the moving self-intersection. The final value is $\delta\deg\Sigma$, by pulling back two general hyperplanes.

## Counting the isolated intersections

For general $L$, each translate meets $W$ in $d$ distinct points of definition, avoiding the other components of the inverse image of $Y$ and the intersections with the other translates. These are isolated points of $(\phi|_W)^{-1}(Y)$. They persist on a resolution of the map on $W$.

Here is the intersection bound including the case where other components of the inverse image have positive dimension. Write $S$ for the resolved surface and $Y^\nu$ for the normalized image curve. Project both maps to a general $\mathbf P^3$. The projection center misses both images. Pairs in $S\times Y^\nu$ with distinct images that become equal under projection have dimension at most zero for general projection. Indeed each fixed such pair imposes three conditions on the projection matrix, and the product has dimension three. Thus projection preserves isolation of the pairs just counted.

Now translate the projected curve by a general projective transformation in $\mathbf P^3$. The number of pairs is $\delta\deg\Sigma\deg Y$, by Bézout with the degrees of the maps included. A general translate misses the locus of exceptional fibers and the branch loci. Isolated pairs at the identity count at most this number, even when the original intersection also has larger components. To see this, take a general one-parameter line of matrices through the identity and restrict to the invertible matrices. The incidence of equal images in the product with that parameter curve is cut out locally by three equations in dimension four. Every isolated pair in the identity fiber therefore belongs to a component dominating the parameter curve. The incidence is proper over the parameter curve. On normalizing the dominating curves the number of distinct specializations is bounded by the generic degree. This proves the claimed upper bound without a transversality assumption at the identity.

Combining the two counts gives

$$
\frac{4d}{b}\le 828\deg Y.
$$

It follows that

$$
ed\le\frac{828\cdot24}{4}(2g-2).
$$

## Reproduction

Download Carlson’s [pinned tensor data](https://raw.githubusercontent.com/drew2apps/magic-square-of-squares-lean/5322aec9036da2e8e88cdb1e300ac5bc059c0f1d/experiments/curves_on_the_surface/round17/round17_tensor_scan/new24_exact.json) and run the following from the repository root with Python 3.10 or newer.

```sh
python3 code/check_genus_degree.py /path/to/new24_exact.json
```

The script checks the input digest and the degree ceiling, differentiates the coefficient formula, and computes both resultants by the Euclidean algorithm. An independent SageMath calculation using polynomial differentiation and matrix determinants gave the same two values. These computations check the new determinant step. The [earlier verifier](../code/audit_carlson_curves.py) checks the signs, the cell-line conditions and the order at infinity over the integers. The cited regularity and rank calculations are separate inputs.
