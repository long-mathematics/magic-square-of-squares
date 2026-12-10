# A quadratic irreducibility criterion for magic squares of squares

**9 December 2026.** A magic square of nine distinct positive rational squares exists if and only if a particular family of **quadratic** polynomials has a reducible rational specialization satisfying an explicit gcd condition. On the pairs passing that condition, irreducibility is both necessary and sufficient for exclusion. We prove it on individual parameter lines and verify a finite range. A proof for every parameter remains open.

## Two free rational parameters

After dividing by the center, the nine entries of any order-three magic square are $1+ia+jb$ for $`i,j\in\{-1,0,1\}`$ in the usual magic-square arrangement. Exchanging steps and changing signs permutes the entries. We take $0<b<a$, $a+b<1$ and $a\ne2b$, which ensure positivity and distinctness. To make all five entries $1,1\pm a,1\pm b$ rational squares, write
```math
a=\delta(s),\qquad b=\delta(t),\qquad
\delta(s)=\frac{4s(1-s^2)}{(1+s^2)^2}.
```
The roots of $1\pm a$ are $(1-s^2\pm2s)/(1+s^2)$. Every eligible positive $a$ has exactly one rational parameter $0<s<\sqrt2-1$. Indeed, for positive roots $x^2=1+a$, $y^2=1-a$ the inverse is $s=(x-y)/(2+x+y)$. The function is strictly increasing there, as follows by differentiation or by writing $s=\tan\theta$ and $a=\sin4\theta$. Use the same interval for $t$.

Here “axial” and “corner” refer to the coefficient grid of pairs $(i,j)$. For example, in the magic-square arrangement the rows are $(1+a,1-a-b,1+b)$, $(1-a+b,1,1+a-b)$ and $(1-b,1+a+b,1-a)$.

Define the corner product and the polynomial
```math
p(a,b)=(1-(a+b)^2)(1-(a-b)^2)
       =(1-a^2-b^2)^2-4a^2b^2,\qquad
F_{s,t}(Z)=Z^2-p(\delta(s),\delta(t)).
```
This is a fixed polynomial formula in two rational parameters. It can also be written with integer polynomial coefficients. For $s=m/n$, put $D_s=(m^2+n^2)^2$ and $N_s=4mn(n^2-m^2)$, and likewise for $t$. Put $H=D_sD_t$, $I=N_sD_t$ and $J=N_tD_s$. The monic integer version is
```math
Z^2-\big(H^2-(I+J)^2\big)\big(H^2-(I-J)^2\big).
```
Its radicand is $H^4p(a,b)$, so either version gives the same irreducibility test over $\mathbf Q$.

## When does the product detect all four squares?

Let $e$ be the least common denominator of the four known rational roots of $1\pm a$ and $1\pm b$. Then $E=e^2$, $A=Ea$ and $B=Eb$ are integers and $E,E\pm A,E\pm B$ are integer squares whose five roots have gcd one. Denote the four positive integer corners by $C_i=E\pm A\pm B$. Define
```math
P=\prod_i C_i=E^4p(a,b),\qquad G=\prod_{i\lt j}\gcd(C_i,C_j).
```

**Proposition.** All four corners are squares if and only if **both $P$ and $G$ are squares**.

**Proof.** If $e$ were even, each pair of opposite axial squares would sum to zero modulo four, forcing both roots in the pair even. This contradicts primitivity. Since $e$ is odd, all five known roots are odd, $8\mid A,B$, and each $C_i$ is odd. If an odd prime divided any three corners, their differences would give $p\mid A,B$ and then $p\mid E$. This would force $p$ to divide all five known roots. Consequently each prime divides at most two corners.

If it divides just one, the valuation of $P$ is that corner's valuation. If it divides two with positive valuations $r,s$, its valuations in $P,G$ are $r+s$ and $\min(r,s)$. When both are even, both $r$ and $s$ are even. This proves the sufficiency prime by prime. Necessity follows directly because the gcd of two squares is a square. Positivity finishes the proof.

One can compute the filter using three gcds of known quantities:
```math
G=\gcd(E,A^2-B^2)\;\gcd(A,E^2-B^2)\;\gcd(B,E^2-A^2).
```
The two opposite-pair gcds are $\gcd(E,A+B)$ and $\gcd(E,A-B)$. The other four are $\gcd(A,E\pm B)$ and $\gcd(B,E\pm A)$. Factors of two drop out since all corners are odd. All six gcds are pairwise coprime by the three-corner argument, giving the displayed identity. Thus the parameter test uses only integer arithmetic, before deciding whether $F_{s,t}$ is irreducible.

The uniform target is now precise. **For every admissible rational $s,t$ with $G$ a square, prove $F_{s,t}$ irreducible over $\mathbf Q$.** Equivalently, without first filtering, at least one of $Z^2-P$ and $Z^2-G$ must be irreducible for every pair. The second test uses arithmetic gcds of the specialization. A single rational-root formulation with these same arithmetic coefficients is $(Z^2-P-G)^2-4PG=0$. Its possible roots are $\pm\sqrt P\pm\sqrt G$. Since $G^2\mid P$ and $P>1$, any root is nonzero; a rational root $z$ makes $(z^2+P-G)/(2z)$ and $(z^2+G-P)/(2z)$ rational square roots up to signs.

## A single polynomial without the gcd filter

There is also a rational-root criterion whose coefficients use rational functions of $s,t$ alone. Order the four normalized corners as
```math
c_0=1-a-b,\quad c_1=1-a+b,\quad c_2=1+a-b,\quad c_3=1+a+b .
```
Put $d_i=c_0c_i$ for $i=1,2,3$, $S=\sum d_i$, $B_2=\sum_{i<j}d_i d_j$ and $B_3=d_1d_2d_3$. A completion exists for the specified inputs exactly when the octic
```math
\left((X^2-S)^2-4B_2\right)^2-64B_3 X^2
```
has a rational root.

Its eight roots are the signed sums of the three $\sqrt{d_i}$, as direct multiplication verifies. They are distinct because the three magnitudes are positive and distinct and $\sqrt{c_1}+\sqrt{c_2}>\sqrt{c_3}$ follows from $c_1+c_2=2>c_3$. An automorphism of their splitting field fixing a signed sum must fix each square root. A rational root is therefore equivalent to all three $d_i$ being squares. This says precisely that the four corners have the same rational squareclass. In primitive integer coordinates their common positive squarefree part divides all four integers, whose gcd is one by the proposition. Hence all four are squares. This octic requires only the input inequalities. Excluding its rational roots suffices.

## What a proof of uniform irreducibility would have to do

The polynomial $F$ is already irreducible over the rational function field $\mathbf Q(s,t)$. Start on the $(a,b)$ plane. The two conic parameters adjoin the four radicals $\sqrt{1\pm a},\sqrt{1\pm b}$. At the generic point of the corner line $1-a-b=0$, these four radicands are units and their quadratic extensions are unramified. The order of vanishing of $p(a,b)$ there stays one. A rational square has even order. This proves generic irreducibility, while the desired assertion concerns every admissible rational pair separately.

The locus on the $(a,b)$ plane where the quadratic splits has an explicit rational parametrization before the axial square conditions are imposed. If $z^2=p(a,b)$, choose $z\ge0$ and put
```math
T=\frac{1-a^2-b^2+z}{2ab}>1,\qquad V=a+Tb.
```
The two roots for $T$ are reciprocals and $(a+Tb)(a+b/T)=1$. Solving gives
```math
a=\frac{T^2-V^2}{V(T^2-1)},\qquad b=\frac{T(V^2-1)}{V(T^2-1)},\qquad 1\lt V\lt T.
```
Conversely these formulas give $p(a,b)=(ab(T-1/T))^2$. This also explains why the conic inputs matter. For the parametrized $a,b$, with $D=V(T^2-1)$, the four axial entries have the following numerators over $D$:
```math
(V+1)(T^2-V),\quad (V-1)(T^2+V),\quad
(T+V)(VT-1),\quad (T-V)(VT+1).
```
A possible route to a proof is to exclude simultaneous square values of these four quotients with the gcd filter and distinctness. Fixing one original step offers a different route with a smaller curve.

For a fixed admissible $a$, the unfiltered corner-product test is the quartic
```math
w^2=((1-a)^2-b^2)((1+a)^2-b^2).
```
It maps to an elliptic curve by $(b,w)\mapsto(b^2,bw)$. At $a=24/25$ the elliptic curve has rank zero and its torsion can be listed. This proves the quadratic irreducible for *every rational* $0<|b|<1/25$, even before requiring $1\pm b$ to be squares. [Entire-line proof and verifier](polynomial-specialization.md)

At $a=840/1369$ one can use the second axial pair as well. A square corner product would supply points at $b$ and $-b$ on $y^2=(1+b)p(a,b)$. Their 2-adic logarithms would force two independent rational divisor classes. A split 2-descent gives Jacobian rank exactly one. This proves the quadratic irreducible for every nonzero second step with $1\pm b$ squares on that slice. [Genus-two argument and certificate](corner-product-genus-two.md)

This use of fixed curves translates the cuboid approach one slice at a time. The resolved surface of magic squares has irregularity zero. A nonconstant rational map from it to a fixed smooth curve of positive genus would, after resolving the map, pull back a nonzero regular differential. Blowups preserve irregularity, so such a map cannot supply a single elliptic or genus-two target for the whole surface. Covers or individual factorization cases may still have such targets. [Auel and Singer, geometry of the surface](https://arxiv.org/abs/2609.09351)

There is also a fixed-step result valid for **every** $0<a<1$. After the substitution $b=\delta(t)$ the product equation is a double cover of the $t$-line branched at sixteen points. It has genus seven, so each $a$ admits at most finitely many rational axial partners. When $a$ is also axial, a nonzero partner forces all three elliptic factors of this Jacobian to have positive rank and a genus-two factor to have rank at least two. As both parameters vary, the number of square-product pairs with denominators at most $H$ is $O(H^{11/3}\log H)$ among $\asymp H^4$ admissible pairs. [Fixed-step quotient curves and density proof](corner-product-fibers.md)

At $a=9240/48841$ local squareclasses at $3,5,7$ show that a square corner product forces all four corners to be squares. A separate rank-zero quotient of the resulting degree-eight cover then excludes every nonzero rational axial partner. [Complete descent and list of rational points](cover-9240.md)

## The surface of reducible specializations

Imposing the four axial square conditions on $z^2=p(a,b)$ gives a surface of general type. In fact its smooth minimal model has $K^2=72$. This identifies a smaller surface on which to study all the exceptional parameters at once. A rational point on it gives a magic square precisely when it is admissible and passes the gcd test.

To see the geometry, compactify the parameter plane using $a=A/E,\ b=B/E$. Adjoin the four axial roots and $\sqrt{p(a,b)}$ to its function field and take the normalization of the plane. This gives a connected cover of degree $32$. The five squareclasses are independent by their orders on the four axial lines and any one corner line. The branch divisor consists of nine lines. In the group $(\mathbf Z/2)^5$, the inertia labels of the four lines $E\pm A=0,\ E\pm B=0$ are the first four basis vectors. Each of the four corner lines $E\pm A\pm B=0$ has the fifth label, and $E=0$ has the sum of the first four labels.

The nine linear forms are dual to the nine coefficient-grid points, so intersections are ordinary double or triple crossings. Each triple corresponds to a row, column or long diagonal of the grid. Six triples have two equal labels and a third independent one. The two remaining triples have three independent labels. Over the complex numbers the first type gives the local equation $w^2=x(t^2-x)$ after taking the square root of the independent line. Completing the square in $x$ gives a singularity of type $A_3$. For three independent labels the equation is $w^2=u^2+v^2$, of type $A_1$. Double crossings have independent labels and are smooth upstairs. Thus resolution preserves the canonical class. For the finite map $\pi$ to the plane, Hurwitz gives
```math
K=\pi^*\big((-3+9/2)H\big)=\pi^*(3H/2)
```
in rational divisor class, with $H$ a line. Its pullback to the resolution is big and nef, with square $32(3/2)^2=72$.

This surface retains the product of the four remaining roots, so it receives a generically degree-eight map from the full magic-square surface. General type by itself gives no test excluding isolated rational points. One concrete question is whether all rational points on the smaller surface satisfying the positivity, distinctness and gcd conditions can be excluded by descent on its fibrations. The fixed-step arguments above establish such exclusions on individual fibers.

## Finite check and comparison with the cuboid

The [box verifier](../code/check_corner_product_box.py) takes reduced $s=m/n,t=k/l$ in the canonical interval with $n,l\le1100$. It checks the stronger unfiltered claim. Among **2,807,360,843** admissible parameter pairs, necessary quadratic-residue tests at 29 primes left **752**, and exact integer square roots rejected all 752. A prime dividing a denominator is skipped for that pair. Independent enumeration without sieving reproduces the small-box totals. Run `python3 code/check_corner_product_box.py 1100` from the repository root. The bound 1,100 applies to the denominators of the two conic parameters.

Sharipov's perfect-cuboid criterion similarly asks for an admissible rational root of a specialized polynomial. The original family has degree 12, and two special parameter relations lead to polynomials of degrees 8 and 10. Asiryan's preprints report proofs for both special families, including a reduction to a fixed genus-two curve for the degree-10 case. A later preprint excludes 54 of 76 factorization patterns in the degree-12 case and leaves the general conjecture open. The transferable step is to study the arithmetic of the exceptional parameters where factorization occurs. [Sharipov, Theorem 4.1](https://arxiv.org/pdf/1108.5348#page=4) · [Degree-eight result](https://arxiv.org/abs/2510.11768) · [Degree-ten result](https://arxiv.org/abs/2610.25319) · [Degree-twelve factorization patterns](https://arxiv.org/abs/2611.10012)
