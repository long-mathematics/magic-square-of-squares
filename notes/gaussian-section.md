# A height distribution for Gaussian rank three

**Research note, 26 December 2026.** This is an AI-assisted argument, without peer review. The result applies in particular when both marked elliptic triples have rank three. It does not assume an elliptic relation.

## 1. Statement

Write the entries, in progression coordinates, as $X_{ij}^2=e^2+iu+jv$ for $i,j\in\{-1,0,1\}$. The roots are positive integers with gcd one and the entries are pairwise distinct. Put $H=\log e$, $r=u/e^2$, $s=v/e^2$. Use the four offsets $(D_1,D_2,D_3,D_4)=(u,v,u+v,u-v)$, the opposite roots $x_j^2=e^2+D_j$, $y_j^2=e^2-D_j$, and

$$
 z_j=\frac{x_j+y_j+\mathrm i(x_j-y_j)}{2e},\qquad \mathrm i^2=-1.
$$

For $p^{k_p}\parallel e$ choose one prime above $p$ in $\mathbf Q(\mathrm i)$ and let $a_p$ be the four orders of the $z_j$ there. The other choice negates the row. The normalized profile $b_p=a_p/k_p$ lies on the union of the edges of $[-1,1]^4$. Its width is

$$
 d_p=\frac{k_p}{\gcd_j |a_{pj}|},
$$

the least positive integer making $d_pb_p$ integral. Equivalently, this is the reduced denominator of the one possibly nonintegral coordinate. Call a pair ordinary at $p$ when both roots are $p$-units. Assume that the matrix of rows has rank three. Let $n$ generate its integral kernel and put $R=\|n\|_\infty$.

**Theorem.** For every $\epsilon>0$ there are a bound $H_0$ and a nonzero polynomial $F\in\mathbf Q[r,s]$ such that whenever $H>H_0$ and $F(r,s)\ne0$, every real linear two-plane $U\subset\mathbf R^4$ satisfies

$$
 \sum_{b_p\in U} k_p\log p\ \le\ (2/3+\epsilon)H.
 \tag{1}
$$

In particular, **simultaneously for every $K\ge1$ with $6K^3<R$**,

$$
 \sum_{d_p>K} k_p\log p\ \ge\ (1/3-\epsilon)H.
 \tag{2}
$$

Indeed, three independent rows of width at most $K$ would give a nonzero integral kernel vector by taking signed maximal minors of their cleared rows. Each minor has magnitude at most $6K^3$, whereas the vector must be a nonzero multiple of $n$. Thus all rows of width at most $K$ lie in a common two-plane.

The plane $U$ and threshold $K$ may depend on the grid. The polynomial and height cutoff in the theorem are existential. Assuming Carlson's classification of low-genus curves, only finitely many proper primitive grids lie on the exceptional equation, by Faltings. In that version (1) and (2) hold for all sufficiently large grids. The proof with an exceptional equation is independent of the classification, Bombieri–Lang, effective Vojta and plane-curve height estimates.

### Relation to previous work

* [Long's endpoint theorem](rational-points.md) forces rank four when all widths are one. The [earlier geometric calculation](rank-three-geometry.md) gives the degree of the character divisors.
* [Dzoba, Paper B and supporting files](https://github.com/dzoba/magic-squares/tree/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares) give the fixed-denominator concentration result in ancillary B56 (S44), with an unspecified positive lower proportion depending on the cutoff. Ancillary B61 (S121) derives limits of divisor heights from a moving **elliptic** relation by a surface Riemann–Roch argument.
* Here the corresponding **multiplicative** relation defines rational maps with base points. We resolve each fixed approximating map and compute the pushforward of its fibre class. This determines a probability measure on a section of a cube and gives a common numerical lower proportion for a moving cutoff.

## 2. The boundary on the signed surface

Over $\overline{\mathbf Q}$ let $V\subset\mathbf P^8$ be the projective surface in the nine signed roots defined by the displayed square equations, eliminating $u,v$ by linear substitution in the squares. The map to $[e^2:u:v]$ is finite by coordinatewise squaring. On the central affine chart the eight radicands are distinct nonassociate affine linear polynomials in $r,s$, independent modulo squares by valuations along their zero lines. Thus this chart is integral. The six defining quadrics make the surface a complete intersection of degree 64, since the finite plane map gives dimension two. There is no additional surface component over $e=0$.

Write $Y$ for the smooth resolution obtained by blowing up the nodes, and $L$ for the pullback of the root hyperplane. To see the local geometry, at most three cell forms can vanish at one plane point, as their indices must lie on a line in the three-by-three index grid. At most two vanishing forms give smooth charts by extracting independent local roots. Three vanishing forms give a nondegenerate quadratic cone in the corresponding three roots, with the other roots étale locally determined. Blowing up its vertex gives a smooth chart with exceptional conic of self-intersection $-2$. This agrees with [Auel and Singer's description of the surface](https://arxiv.org/abs/2609.09351).

Put $\lambda_j=(x_j+y_j+\mathrm i(x_j-y_j))/2$ and let $\lambda'_j$ be obtained by conjugating its coefficients. Then $\lambda_j\lambda'_j=e^2$. Over $e=0$, away from the nodes, exactly one factor of every pair is nonzero. The strict boundary consists of 16 curves $C_\sigma$ indexed by signs $\sigma_j=\operatorname{ord}_{C_\sigma}z_j\in\{\pm1\}$. Indeed each choice gives a connected degree-eight cover of the offset line $[u:v]$, by taking square roots of the ratios of the four distinct forms $u,v,u+v,u-v$. The three ratios relative to a fixed one are independent modulo squares. Since the plane map uses quadratics, $L\cdot C_\sigma=4$.

A boundary node occurs when $D_j=0$ for one slot $j$. The three remaining signs $\tau\in\{\pm1\}^3$ are fixed there. There are four nodes per oriented pair $(j,\tau)$ from the signs of the three remaining nonzero roots up to simultaneous negation. Each exceptional conic $B$ over such a node meets precisely the two strict boundary branches extending $\tau$, once each. In fact $\lambda_j\lambda'_j=e^2$ is the cone equation and the two branches of $e=0$ meet its exceptional conic in distinct points. Along $B$, $z_j$ has order zero and $z_\ell$ has order $\tau_\ell$ for $\ell\ne j$. In these formulas the three components of $\tau$ are labelled by the slots other than $j$. No curve over $e\ne0$ contributes an order.

For real $w\in\mathbf R^4$ define a real divisor $P_w$ by

$$
 P_w=\sum_\sigma(-\sigma\cdot w)_+ C_\sigma+
 \sum_{B\text{ over }(j,\tau)}(-\tau\cdot w_{-j})_+ B,
 \qquad D(w)=L\cdot P_w=2\sum_\sigma|\sigma\cdot w|.
 \tag{3}
$$

Here $t_+=\max(t,0)$ and $w_{-j}$ omits slot $j$. The second sum runs over individual exceptional conics, with both orientations included. The coefficients vary continuously and are homogeneous for positive scalars. For an integral $m\ne0$, $P_m$ is exactly the polar divisor of $f_m=\prod_j z_j^{m_j}$. In particular $f_m$ is nonconstant, since $D(m)>0$.

## 3. A divisor limit

Call a sequence generic if it eventually avoids each fixed proper closed subset of $Y$ over $\overline{\mathbf Q}$. Consider a generic sequence of grids with $H\to\infty$ on which $n/R\to w$. Thus $\|w\|_\infty=1$. For every fixed Cartier divisor $A$ on $Y$ we claim that

$$
 \lim\frac{h_A}{H}=\frac{A\cdot P_w}{D(w)}.
 \tag{4}
$$

We use absolute logarithmic Weil heights. At the grid points the root coordinates have maximum between $e$ and $\sqrt2 e$ and are primitive, so $h_L=H+O(1)$.

First, $e$ is odd. If it were even, all opposite roots would be even by their square sums modulo four. With $e$ odd they are all odd. At a prime $p\mid e$, at most one $D_j$ can vanish modulo $p$, since any two coefficient vectors have determinant $\pm1$ or $\pm2$ and primitivity forbids $p\mid e,u,v$. In each ordinary slot both roots are units and $-1$ is a square modulo $p$, so $p$ splits. If $a=\min(v_p(x_j),v_p(y_j))$, then $a\le k_p$ and $\min(v(\lambda_j),v(\lambda'_j))=a$ at either chosen prime. The latter equality uses an invertible linear change at odd $p$. The product identity gives

$$
 |a_{pj}|=k_p-a.
 \tag{5}
$$

Thus at least three coordinates are extreme. At primes away from $e$ both $z_j$ and $z_j^{-1}$ are integral, including at two by parity. At either complex embedding they have absolute value one. Consequently the two places above each $p\mid e$ give

$$
 h(f_m)=\tfrac12\sum_{p\mid e}|m\cdot a_p|\log p.
$$

For fixed $m$ and $T>0$ the exact relation $a_p\cdot n=0$ implies

$$
 \limsup\frac{h(f_m)}{H}\le\tfrac12\|m-Tw\|_1.
 \tag{6}
$$

For each nonzero integral $m$ resolve the rational map $f_m$ by a birational morphism $\pi_m\colon Y_m\to Y$ from a smooth projective surface that is unchanged over the central affine chart. The resolved map to $\mathbf P^1$ has fibre class $J_m$ with $J_m^2=0$. Its fibre over infinity pushes forward to $P_m$, by the orders at the generic points of the curves of $Y$. In particular $\pi_m^*A\cdot J_m=A\cdot P_m$. It would not be justified to set $P_m^2=0$ on $Y$.

Fix rational $q>A\cdot P_w/D(w)$. By simultaneous approximation take integers $T\to\infty$ and vectors $m\in\mathbf Z^4$ with $\|m-Tw\|_1\to0$. Exact multiples suffice for rational $w$. On the resolution for each approximant put

$$
 B_m=\pi_m^*(qL-A)+J_m.
$$

Then $B_m^2=(qL-A)^2+2(qL-A)\cdot P_m$ is eventually positive by (3), and $B_m\cdot\pi_m^*L>0$. After clearing denominators, a sufficiently large multiple has a nonzero section by surface Riemann–Roch. Indeed the Euler characteristic grows quadratically, and the Serre-dual term vanishes because the dual divisor intersects the nef class $\pi_m^*L$ negatively.

For this **fixed** approximant the lifted generic sequence eventually misses the support of the resulting effective divisor. Its height is bounded below there. Functoriality, the estimate for $h_L$, and (6) give

$$
 \limsup h_A/H\le q+\tfrac12\|m-Tw\|_1.
$$

Let the approximation error decrease to zero and then $q$ decrease to the threshold. The same upper bound for $-A$ yields (4). The argument requires no uniform control of the height constants or of the exceptional curves as the approximation changes.

## 4. Recovering the measure from the divisors

Identify opposite points on the cube's one-skeleton. Give each profile $b_p$ mass $k_p\log p/H$ and write $\mu_e$ for the resulting probability measure. Along a further subsequence take a weak limit $\mu$. The exact relations imply that it is supported on the one-skeleton in $w^\perp$.

For each projective edge labelled by $(j,\tau)$ with $\tau$ taken up to simultaneous sign, define $\psi_{j,\tau}=1-|b_j|$ on that edge and zero off it. For a projective vertex $\sigma$, let $\phi_\sigma$ equal one there, decrease linearly to zero at each adjacent edge midpoint, and vanish on the rest of the graph. These functions are continuous and form a partition of unity. Write $B_{j,\tau}$ for the sum of the eight conics above the two orientations and $C_{[\sigma]}=C_\sigma+C_{-\sigma}$. Then

$$
 h_{B_{j,\tau}}=H\int\psi_{j,\tau}\,d\mu_e+O(1),\qquad
 h_{C_{[\sigma]}}=H\int\phi_\sigma\,d\mu_e+O(1).
 \tag{7}
$$

Here is the local calculation. At a split prime above $p\mid e$, if all pairs are ordinary the reduction is on the single strict branch of the indicated signs and has boundary order $k_p$. Otherwise the blowup of the node uses the ideal $(e,x_j,y_j)$, giving exceptional order $a$ in (5). The pullback of $e=0$ is reduced, so its remaining strict order is $k_p-a=|a_{pj}|$. If positive, the sign of $a_{pj}$ selects the branch, as is seen by dividing $\lambda_j,\lambda'_j,e$ by a local generator of the blown-up ideal. If zero, neither branch contributes. The three other signs are read on the nonvanishing pairs. Conjugation reverses all signs, so the two places give exactly the indicated projective weights with absolute height normalization. These calculations hold on the integral boundary charts at odd split primes, since the remaining square roots are units, two is invertible and the four offset forms remain pairwise independent. Away from $p\mid e$ there is no boundary contribution in these metrics. At two and infinity the points stay in compact sets away from the boundary, by oddness and the root-size bound. Changing the fixed metrics costs $O(1)$.

Put $S=\tau\cdot w_{-j}$. Intersecting (3) with one exceptional conic gives

$$
 (-S-w_j)_++(-S+w_j)_+-2(-S)_+
   =(|w_j|-|S|)_+ .
$$

Hence (4) and (7) give

$$
 \int\psi_{j,\tau}\,d\mu=\frac{8(|w_j|-|S|)_+}{D(w)}.
 \tag{8}
$$

If $w_j\ne0$ and $|S|<|w_j|$, there is exactly one interior intersection on this projective edge, with $b_j=-S/w_j$ in orientation $\tau$. Its mass is $8|w_j|/D(w)$. If $w_j=S=0$, the entire edge is in $w^\perp$, but (8) gives zero mass to its interior. All other edges have no interior intersection.

At a vertex with $\sigma\cdot w=0$, the coefficient of $C_\sigma$ in $P_w$ vanishes. Its four adjacent conics per slot contribute $4\sum_j(\sigma_jw_j)_+=2\|w\|_1$. The opposite vertex gives the same value. There are no strict crossings on the incident edges, and any incident edge contained in the hyperplane has zero interior mass. Therefore

$$
 \mu(\{[\sigma]\})=\int\phi_\sigma\,d\mu
     =\frac{4\|w\|_1}{D(w)}.
 \tag{9}
$$

These formulas include limits with zero coordinates and exact endpoint equalities. In particular the support consists of vertices, modulo sign, of the central section $[-1,1]^4\cap w^\perp$. Indeed strict edge crossings and retained cube vertices are extreme points, and a point in a face of dimension at least two cannot become extreme upon imposing only one linear equation.

## 5. A bound uniform over moving planes

For uniform independent signs $\sigma_j$, (3) gives $D(w)=32\,\mathbf E|\sigma\cdot w|$. Averaging first in one sign shows that the expectation is at least $|w_j|$, so every strict crossing has mass at most $1/4$. Convexity and symmetry under permutations and sign changes show that the expectation is at least its value with all four absolute coordinates replaced by their mean. Since $\mathbf E|\sum_j\sigma_j|=3/2$, it is at least $3\|w\|_1/8$. Thus every retained cube vertex has mass at most $1/3$.

Any two-plane contains at most two antipodal pairs of the section vertices. It suffices to consider a plane in $w^\perp$, enlarging the intersection inside that hyperplane if needed. Each retained vertex remains extreme in the central polygon cut out by the plane. Each pair has at least three coordinates of magnitude one and therefore gives at least three incidences with the four faces $b_j=1$, counting both representatives of the pair. Each such face can contain at most two polygon vertices, giving at most eight incidences. Three pairs would require at least nine.

If the planes vary with the grid, pass to a convergent subsequence in the Grassmannian with limit $U$. For every $\delta>0$ the unit directions in those planes eventually belong to the closed $\delta$-neighborhood of the projective directions of $U$. The weak-limit upper bound for closed sets and then $\delta\downarrow0$ give a limiting upper mass at most $\mu(U)\le2/3$. This proves (1) along generic sequences and also explains why one must control the interiors of edges contained in the limiting hyperplane.

## 6. From generic sequences to a fixed equation

If (1) failed outside every fixed plane equation and height cutoff, enumerate the nonzero polynomials in $\mathbf Q[r,s]$. For the $m$th grid choose a violation with $H>m$ avoiding the product of the first $m$ polynomials. This gives a generic sequence on $Y$, because every proper closed subset has image of dimension at most one in the parameter plane, contained on the affine chart in the vanishing set of a rational polynomial after taking conjugates. Compactness gives the convergent subsequences just used, a contradiction. This proves the stated form of (1), hence (2).

The equation can be taken in the invariant coordinates $r^2+s^2,r^2s^2$ by multiplying $F$ over signed permutations. The resulting product is nonzero. This uses the invariant coordinates of [the exceptional-equation paper](https://hexagonmath.org/2612.01455v1) only for the exceptional set of the estimate. It supplies no equation of bounded degree vanishing on all proper grids.

Finally, the inverse image of any fixed plane curve consists of finitely many curves and possibly points on the resolution. [Carlson's classification](https://aixiv.online/abs/2612.02329) puts every curve of geometric genus zero or one outside the distinct nonzero locus. On each remaining curve, pass to a number field of definition and apply Faltings to the smooth projective normalization, adding the finitely many singular points separately. Each projective grid gives at most one primitive positive root array. This is the finiteness step if the exceptional equation is to be removed.

## 7. The Gram matrix of eight elliptic marks

Keep the generic sequence of §3 with limiting Gaussian relation $w$. Take the three marks in the $u$ direction followed by the three in the $v$ direction, in slot order $-1,0,1$ within each triple. Their abscissas on $E_1:y^2=x^3-x$ are $(e^2+jv)/u$ and $(e^2+ju)/v$. Append the two central marks of abscissas $e^2/(u+v)$ and $e^2/(u-v)$. Use either ordinate at each slot and put $M$ equal to the canonical height Gram matrix, with $\widehat h=\tfrac12 h(x)+O(1)$. Define

$$
 \rho_j(w)=\frac{8}{D(w)}
 \sum_{\tau\bmod\{\pm1\}} (|w_j|-|\tau\cdot w_{-j}|)_+,
 \qquad a_j(w)=1-\rho_j(w).
$$

The sum uses the four projective edges for slot $j$. Then

$$
 \frac{M}{H}\ \longrightarrow\
 \operatorname{diag}(1,a_1,1,\ 1,a_2,1,\ a_3,a_4).
 \tag{10}
$$

See also [the joint bound without a Gaussian relation](eight-marks.md). This is a counterpart to [Dzoba's elliptic Gram calculation, B62](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B62-sol2-denom-s-MIXED-GRAM-RIGIDITY.md), with a Gaussian relation as input. From (7)–(8), $\rho_j=\int(1-|b_j|)\,d\mu$ and $\sum_j\rho_j\le1$. Equivalently, averaging first in sign $j$ gives

$$
 a_j(w)=\frac{\mathbf E|\sigma_{-j}\cdot w_{-j}|}{\mathbf E|\sigma\cdot w|}.
$$

So at least seven limiting eigenvalues are at least $1/2$. The eighth can vanish only for a coordinate direction $w$. The convergence gives a uniform error bound $\epsilon$ per entry with $w$ replaced by $n/R$, outside a fixed exceptional equation and bounded height, by continuity and §6. In particular the eight marks have rank at least seven there, and rank eight if $n/R$ stays a fixed distance from every coordinate direction, after adjusting the exceptions. This says nothing about which small grids exist.

**Diagonals.** Each abscissa gives a morphism $Y\to\mathbf P^1$. For instance the base point in the parameter plane for a $u$-mark is $u=e^2+jv=0$. The three roots along that progression vanish there. In the node chart the midpoint and step are quadratics in those roots. Their common zero forces all three roots to vanish, so dividing by the square of the exceptional parameter resolves the pencil without further base points. Its fibre class is $2L-2\sum B$, summing conics over this base point. For an outer slot those conics are disjoint from $P_w$. For any central slot they are precisely the conics for its offset. Applying (4) and (8), then dividing by two, gives the diagonal of (10).

**Pairings.** Normalize $Y$ in the extension adjoining the four square roots of $D_j/e^2$ and resolve it, writing $\pi:Z\to Y$ for the composite. The square classes are independent by the simple generic zeros of the four offsets on the central chart away from the branch lines. All eight maps to $E_1$ exist on the normalization. Indeed their ordinates are products of three roots divided by the step times its square root, and $E_1\to\mathbf P^1$ given by the abscissa is finite. A rational lift through this finite map extends by normality. In particular all eight maps are constant on curves contracted by $\pi$.

For fixed divisor classes $A$ on $Z$ having degree zero on contracted curves, the analogue of (4) is

$$
 \lim h_A/H=\frac{A\cdot\pi^*P_w}{(\deg\pi)D(w)} .
$$

Indeed the lifts are generic by dimension of images. The polar divisor of the pulled-back $f_m$ on $Z$ differs from $\pi^*P_m$ only on contracted curves, since at codimension one over a curve the orders multiply by the ramification index. Thus its intersections with $A$ and $\pi^*L$ are unchanged by that difference. Resolve the map to $\mathbf P^1$ on this cover for each approximant and repeat §3 with these intersections. The heights of $f_m$ and $L$ at lifted points are unchanged up to bounded error.

For two mark maps $f,g$ take the divisor class

$$
 A=\tfrac12\big((f+g)^*[O]-f^*[O]-g^*[O]\big).
$$

Its height gives the pairing up to $O(1)$. On a curve its degree is the corresponding polarized degree. For marks with different steps a deck involution negates one map and fixes the other. On the normalization it permutes the boundary components with their multiplicities, while the polarized degree changes sign by the parallelogram identity. The degree on contracted curves is zero. Thus $A\cdot\pi^*P_w=0$.

For two marks on the same $u$ axis, on any component above the boundary with $u\ne0$ generically the middle map is constant and the two outer abscissas are opposite. The outer maps therefore differ by $[\mathrm i]$ or $[-\mathrm i]$, giving zero pairing since $1\pm\mathrm i$ has degree two. Above a boundary conic with $u=0$ the outer maps are both constant at $O$. Translation by a constant preserves degree, so all cross terms vanish here too. Interchanging axes proves the claim for $v$. This proves (10).
