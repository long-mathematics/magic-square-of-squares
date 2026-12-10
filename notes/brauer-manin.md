# Which Brauer classes could obstruct a magic square?

**Research note · 8 December 2026.** This is a proposed proof with reproducible finite-field calculations. It was developed with AI and has not been independently refereed. No priority claim is made. We work over $\mathbf Q$ throughout. The choice of ground field matters in the Frobenius argument.

Let $Y$ be the smooth projective minimal resolution of the surface of square roots of the nine entries. Let $U$ be the open set where all entries are nonzero and pairwise distinct. Write $`\Gamma=\mathop{\mathrm{Gal}}\nolimits(\overline{\mathbf Q}/\mathbf Q)`$, and write $`\mathop{\mathrm{Br}}\nolimits`$ for the cohomological Brauer group. Bars indicate geometric base change.

**Claim.** The following groups are finite.
```math
\mathop{\mathrm{Br}}\nolimits(\bar Y)^\Gamma,\qquad
\mathop{\mathrm{Br}}\nolimits(Y)/\mathop{\mathrm{Br}}\nolimits_0(Y),\qquad
\mathop{\mathrm{Br}}\nolimits(\bar U)^\Gamma,\qquad
\mathop{\mathrm{Br}}\nolimits(U)/\mathop{\mathrm{Br}}\nolimits_1(U).
```
Here $`\mathop{\mathrm{Br}}\nolimits_0`$ denotes the image of constants and $`\mathop{\mathrm{Br}}\nolimits_1`$ the kernel of geometric base change. In particular, **all classes extending over the resolution, together with any finite list of additional classes on the open surface, admit a common orthogonal adelic point in $U$**. The real roots can be chosen positive.

This rules out a strategy for proving nonexistence. It does not decide whether there is an adelic point orthogonal to all of $`\mathop{\mathrm{Br}}\nolimits(U)`$, let alone a rational point. The [dyadic reconstruction argument](dyadic-reconstruction.md) gives an explicit infinite family of algebraic classes that suffices to recover a rational square from a common orthogonal adelic point. The existence of that common point remains open.

## 1. Ingredients and what is being added

[Auel and Singer, pp. 3–5](https://arxiv.org/pdf/2609.09351v1#page=3) propose studying the étale Brauer–Manin set on the open surface. The [MagicNumbers note on finite lists](https://labs.ofertiber.com/magic-square/research?doc=research%2Ffinite-brauer-boundary-20260912%2FREADME.md) applies Harari's formal lemma to show that every finite list on $U$ admits an orthogonal adelic point. Finiteness modulo constants on $Y$ is what lets one include **every** proper class simultaneously.

We adapt the sign quotients and reflection models of [Bąk, §§3–6](https://aixiv.online/pdf/2612.01669#page=20), an unrefereed AI-assisted preprint. We use neither his Picard numbers nor the [disputed intersection matrix](../audits/auel-singer.md). The key difference from a geometric Picard-number bound is that over $\mathbf Q$ one needs to exclude the eigenvalue $+p$ on a particular untwisted cohomology space. An eigenvalue $-p$ is harmless for this purpose. The computations below are directly on double planes, without assuming a Tate conjecture or a classification of their divisor classes.

For a smooth projective model $Z$ put $`M(Z)=\mathop{\mathrm{Br}}\nolimits(\bar Z)^\Gamma`$. The standard inputs are as follows.

* Geometric Brauer groups of smooth proper varieties agree with unramified Brauer groups of their function fields. Restriction and corestriction preserve unramified classes, the latter by compatibility with residues. See [Colliot-Thélène and Skorobogatov, Proposition 1.4.6 and §5.2](https://www.imo.universite-paris-saclay.fr/~jean-louis.colliot-thelene/BGgroup_book.pdf#page=129). In particular we may use smooth projective models of rational quotients throughout.
* The geometric Brauer group of a smooth projective complex surface has finite $n$-torsion for every $n$, and is divisible up to a finite quotient. Indeed Kummer theory and comparison give the divisible part from $H^2(\mathbf Z_\ell(1))\otimes\mathbf Q_\ell/\mathbf Z_\ell$ modulo divisor classes, with remaining quotient in the torsion of $H^3(\mathbf Z_\ell(1))$. Integral singular cohomology has finite torsion, so one integer kills all these finite quotients together. All maps in the étale description are equivariant.
* For a K3 surface over $\mathbf Q$, $M(Z)$ is finite by [Skorobogatov and Zarhin, Theorem 1.2](https://arxiv.org/pdf/math/0605351#page=2). For a geometrically rational surface it is zero.

## 2. Reducing to double planes

Suppose $G$ is an elementary abelian 2-group of order $n$ acting faithfully over $\mathbf Q$ on a function field. Write $N_H=\sum_{h\in H}h$ in its group ring. Counting the index-two subgroups containing a given element gives
```math
\sum_{[G:H]=2}N_H=\frac n2\,1+\left(\frac n2-1\right)N_G.
```
On the geometric Brauer group $N_H$ is restriction after corestriction to the $H$-quotient. Thus it has finite image on $M(Z)$ if $M(Z/H)$ is finite. The identity and finiteness of bounded torsion show that finiteness for the full and index-two quotients implies finiteness for $Z$. Also, if $Z$ dominates $W$ by a generically finite rational map, finiteness for $Z$ implies finiteness for $W$, since corestriction after restriction multiplies by the degree.

On $Y$ the sign group has order $2^8$ and full quotient the plane with coordinates $(m:S:D)$. Its index-two quotients are the double planes
```math
B_T:\quad w^2=\prod_{(i,j)\in T}(m+iS+jD),
```
for nonempty even subsets $T$ of the nine cells $`\{-1,0,1\}^2`$. This follows by taking a product of the selected root coordinates, or equivalently square roots of ratios in an affine chart. The eight ratios to a fixed cell are independent modulo squares by their valuations along the eight lines. Branch lines meet only in double and triple points, giving rational double points of types $A_1$ and $D_4$. For two and four lines the resolutions are geometrically rational, by the quadric model and the weak del Pezzo model respectively. For six lines the crepant resolution is K3 by the double-cover canonical formula and $H^1(\mathcal O)=0$. It remains to handle eight lines.

## 3. Reflection quotients

There are three eight-line types according as the missing grid cell is $(1,0)$, $(1,1)$ or $(0,0)$ up to symmetry. Call these 8a, 8b and 8c. On $m=1$ take $(s,z)=(S,D)$ except in 8b, where $(s,z)=(S+D,S-D)$. After absorbing a square factor the equation is
```math
w^2=H(s)(1-z^2)(A-z^2)(C-z^2),\qquad A=(a+s)^2,\quad C=(a-s)^2.
```
Here $(a,H)$ is $(1,1-s)$, $(2,1-s)$ or $(1,1-s^2)$ respectively. Denote the deck involution by $\iota$ and the reflection $z\mapsto-z$ fixing $w$ by $\sigma$. Setting $v=z^2$, $x=-Hv$, $y=-Hw$ gives the quotient by $\sigma$ as
```math
E_+:\quad y^2=(x+H)(x+HA)(x+HC).
```
For 8c there is also the reflection $\sigma_S:S\mapsto-S$ and we write $\sigma_D=\sigma$. The quotient by $\langle\sigma_S\iota,\sigma_D\iota\rangle$ is
```math
E_0:\quad y^2=(x-dR)(x^2-2d(1+u)x+d^2R),\qquad d=u(1-u),\quad R=(1-u)^2.
```
Indeed set $u=S^2$, $v=D^2$, $w_0=SDw$, $x=dR/v$, $y=dRw_0/v^2$. These models agree with [Bąk, Lemma 6.2, p. 21](https://aixiv.online/pdf/2612.01669#page=21).

All the $E_+$ and $E_0$ models have K3 resolutions. Here are checks of the relevant elliptic-surface criterion from [Schütt and Shioda, §§6 and 12](https://arxiv.org/pdf/0907.0298). They have a section and Weierstrass coefficients of weights $2i$ of degrees at most $4i$ over $\mathbf P^1$. They are minimal with fundamental line bundle $\mathcal O(2)$. For clarity, a necessary condition for nonminimality in characteristic zero is that every pair of cubic roots differ by valuation at least two, since lowering the model divides their differences by a square of a uniformizer. For $E_+$ outside zeros of $H$ the only triple coincidence is at $a=1,s=0$, where $A-C=4s$ has order one. At each simple zero of $H$ at least one difference has order one. At infinity multiply roots by $s^{-4}$, giving some difference of order one or zero. For $E_0$ the roots are $dR,d(1\pm\sqrt u)^2$. At zero the last two differ by order $3/2$, at one some difference has order one, and after multiplying by $u^{-4}$ at infinity some difference is a unit. Elsewhere the last two are distinct. The canonical bundle formula now gives trivial canonical bundle and irregularity zero.

For 8c apply the norm identity to the order-eight group generated by $\sigma_S,\sigma_D,\iota$. A character trivial on $\iota$ has quotient dominated by the plane. A character trivial on either reflection has quotient dominated by an $E_+$. The remaining character has kernel $\langle\sigma_S\iota,\sigma_D\iota\rangle$ and quotient $E_0$. This settles 8c.

For 8a and 8b, $1+\iota$ acts as zero on the geometric Brauer group, since the plane quotient has zero geometric Brauer group. The image of $1+\sigma$ on $M(B_T)$ is finite by $E_+$. It therefore suffices to prove finiteness of the image of
```math
L=(1-\sigma)(1-\iota),
```
because $L+2(1+\sigma)=4$ on this group.

## 4. The remaining two Frobenius calculations

Let $B$ be the smooth resolution of one of these two double planes. Put $W=LH^2_{\mathrm{ét}}(\bar B,\mathbf Q_\ell)$, without Tate twist. We compute its dimension and traces directly, so no comparison of integral Picard lattices across birational models is needed.

**The anti-deck part.** At each prime used below the arrangement has unchanged incidence. Indeed every nonzero determinant of three grid points in homogeneous coordinates has absolute value at most four. Blow up the triple points, then the pairwise crossings of the new branch divisor, and take the double cover with its disjoint smooth branch curves. This gives equivariant good reduction at our primes, as in [Bąk, Lemma 4.1](https://aixiv.online/pdf/2612.01669#page=13). The exceptional fibers above the original crossings are trees of rational curves. The deck involution fixes each component as a set and acts trivially on their cohomology. Thus the anti-deck compactly supported cohomology is computed on the complement of the lines by the sign local system of the étale double cover. It is concentrated in degree two, since $H^1$ and $H^3$ vanish by irregularity zero and duality, and the deck action on $H^0,H^4$ is trivial.

**Dimension.** If $r$ is the number of triple points, the complement of eight lines has Euler characteristic $3-16+28-r=15-r$. The rank-one sign local system has the same Euler characteristic. Here $r=6,5$ for 8a, 8b. To compute the trace of $\sigma$ on the anti-deck part, use the finite-order topological Lefschetz formula with compact supports on the unbranched cover and its base, then subtract. The fixed line $z=0$ on the base loses the points at infinity and $s=1,\pm a$, leaving Euler characteristic $-1,-2$ respectively. The isolated fixed point is on $m=0$, a branch line. Above the fixed line both sheets are fixed, so the difference of the two Lefschetz numbers equals the Euler characteristic of that punctured line. By comparison the dimensions of the negative reflection spaces $W$ are $(9+1)/2=5$ and $(10+2)/2=6$.

**Trace.** Write $q=p^j$ and $\chi$ for the quadratic character of $\mathbf F_q$, extended by zero. The trace of $F_p^j$ on $W$, for geometric Frobenius, is
```math
u_j=\sum_{s,v\in\mathbf F_q}
\chi\big(v(1-s)(1-v)((a+s)^2-v)((a-s)^2-v)\big).
```
Indeed the anti-deck trace is the character sum over the base by the trace formula. There is no contribution from infinity. For the trace composed with $\sigma$ the fixed base coordinates satisfy $s^q=s$, $z^q=-z$, and $w$ is unchanged by the reflection. For a given $v=z^2$ there are $1+\chi(v)$ choices in the ordinary trace and $1-\chi(v)$ in the reflected trace. Half the difference gives the formula. This argument also follows by counting the quadratic twist of the reflection, taking $z$ to be a fixed square root of a nonsquare times a field element.

Let $P_p(X)=\det(X-F_p\mid W)$, with $d=\dim W$. The eigenspaces of the commuting involutions are orthogonal for the perfect intersection pairing. Therefore $W$ has a perfect pairing of weight two. Write $P_p(X)=\sum_{j=0}^d(-1)^je_j X^{d-j}$. Newton's identities give $e_1,e_2,e_3$ from the three traces. Reciprocal pairing gives $e_{d-j}=\epsilon p^{d-2j}e_j$, $\epsilon=\pm1$. In dimension five, $e_3/(p e_2)$ determines the sign here. In dimension six, $e_3\ne0$ forces positive sign.

| Type | $p$ | $u_1,u_2,u_3$ | $P_p(p)$ |
|---|---:|---|---:|
| 8a | 13 | $7,77,1183$ | $2^7\cdot13^3$ |
| 8a | 17 | $3,-539,-16413$ | $2^{10}\cdot17^3$ |
| 8b | 11 | $2,-266,-2254$ | $2^9\cdot11^4$ |
| 8b | 17 | $-14,-506,-2894$ | $2^{11}\cdot17^4$ |

Run `python3 code/check_brauer.py` from the repository root. The [standard-library script](../code/check_brauer.py) constructs finite fields in degrees two and three using monic polynomials without roots, evaluates the character sums using Frobenius orbits, and reconstructs each characteristic polynomial. The 8b row at 11 agrees with Bąk's Table 7 for the corresponding elliptic quotient. The script checks the arithmetic, not the geometric interpretation.

## 5. Why these determinants suffice, including at 2

Choose a positive integer $N$ killing the finite quotient of $`\mathop{\mathrm{Br}}\nolimits(\bar B)`$ by its divisible subgroup. Fix an $\ell$-primary $b\in M(B)$ and choose a row for this type with $p\ne\ell$. Kummer theory lifts $Nb$ to $H^2_{\mathrm{ét}}(\bar B,\mathbf Z_\ell(1))\otimes\mathbf Q_\ell/\mathbf Z_\ell$. The lift need not be invariant. On untwisted rational cohomology $P_p(F_p)L=0$ by Cayley–Hamilton. It therefore acts as zero on the torsion-free lattice and after tensoring with $\mathbf Q_\ell/\mathbf Z_\ell$. On the twisted group the same operator is $P_p(pF_p)L$, since the twist divides geometric Frobenius eigenvalues by $p$. Its image in the Brauer group gives
```math
P_p(p)\,N Lb=0
```
because $b$ is Galois invariant. This uses the integral operator $L$, without dividing by four on 2-primary torsion. For odd $\ell$ the displayed determinant is a unit at $\ell$. For $\ell=2$ use the row at 13 or 11 respectively. Consequently $2^9 N$ kills the whole image $L M(B)$. Bounded torsion is finite. Sections 2–3 now prove finiteness of $M(Y)$.

By [Auel–Singer, Theorem 2](https://arxiv.org/pdf/2609.09351v1#page=4), $Y$ is geometrically simply connected and has irregularity zero, with torsion-free integral cohomology. Hence $`\mathop{\mathrm{Pic}}\nolimits(\bar Y)`$ is a finitely generated free abelian group with finite Galois image. Its first Galois cohomology is finite by inflation–restriction and finite group cohomology. Hochschild–Serre gives injections of the algebraic quotient modulo constants into that first cohomology and of the remaining quotient into $M(Y)$. This proves the proper arithmetic claim.

## 6. Passing to the open surface

Remove finitely many points so the geometric boundary is a disjoint union of smooth curves $D_i^\circ$, deleting all singularities and intersections. Purity leaves the Brauer group of the smooth surface unchanged after these codimension-two deletions and gives an exact sequence at the first two terms
```math
0\longrightarrow\mathop{\mathrm{Br}}\nolimits(\bar Y)\longrightarrow\mathop{\mathrm{Br}}\nolimits(\bar U)
\longrightarrow\bigoplus_i H^1_{\mathrm{ét}}(D_i^\circ,\mathbf Q/\mathbf Z).
```
Each summand has finite invariants under a finite extension fixing its component and its punctures. To see this, compactify the smooth curve. The localization sequence expresses its first cohomology as an extension of the projective curve part by a subspace of the puncture contribution of twist $(-1)$. At good reductions the Frobenius eigenvalues on these parts have absolute values $\sqrt q$ and $q$, respectively. None is 1. The projective curve's integral characteristic polynomial is independent of $\ell$ and the puncture contributions are integral as well. Applying Cayley–Hamilton at two good places of different residue characteristics bounds the exponent of the invariants for all $\ell$, as above. Here $H^2$ of a smooth geometric curve with $\mathbf Z_\ell$ coefficients is torsion-free, so no finite error term is needed. Finiteness of bounded torsion follows from finite-coefficient cohomology. Taking invariants in the displayed sequence therefore gives the open geometric claim. The arithmetic quotient by $`\mathop{\mathrm{Br}}\nolimits_1(U)`$ injects into these invariants.

An algebraic class on $U$ can have nontrivial residues. Its residue at each irreducible boundary component becomes trivial over the geometric function field, so it comes from a character of the component's field of constants by inflation–restriction. Such characters need not form a finite set. Finiteness of the geometric invariants therefore cannot be used to replace all open classes by a finite list.

## 7. What fails as an obstruction

Take representatives for the finitely many proper classes modulo constants and adjoin any finite list on $U$. They generate a finite subgroup $`B\subset\mathop{\mathrm{Br}}\nolimits(U)`$ by torsion. The all-ones board gives a smooth rational point of $Y$ outside $U$. Near it one can choose points of $U(\mathbf Q_v)$ preserving the evaluations of $`B\cap\mathop{\mathrm{Br}}\nolimits(Y)`$ at any fixed finite set of places, by smoothness, local density and local constancy. Include the real place and all places of bad reduction or nonextension of these finitely many proper classes. Elsewhere choose integral points of $U$ after enlarging the finite set if necessary, by Lang–Weil and smooth lifting. The proper evaluations vanish there by extension over the valuation rings. Reciprocity at the rational point gives orthogonality to $`B\cap\mathop{\mathrm{Br}}\nolimits(Y)`$.

[Harari's formal lemma, Theorem 12.6.3 in Colliot-Thélène–Skorobogatov](https://www.imo.universite-paris-saclay.fr/~jean-louis.colliot-thelene/BGgroup_book.pdf#page=264) supplies an adelic point orthogonal to $B$ while keeping the selected local points, including a positive real representative. Constants pair trivially. This proves the simultaneous assertion.

Geometric simple connectivity also means that a finite étale torsor extending over $Y$ comes from the ground field and admits a twist with a section. Its proper Brauer tests add nothing beyond the proper pairing. A genuinely geometric étale cover of $U$ must ramify somewhere on the boundary of a proper model. Neither the finite-list argument nor the Frobenius calculation defeats such covers or arbitrary infinite families of ramified algebraic classes. The results above are specific to the unrestricted adelic problem. A fixed integrality condition or a smaller subvariety changes the question.
