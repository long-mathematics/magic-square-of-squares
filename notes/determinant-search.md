# Listing primitive squares by local expansions

**12 December 2026 · Proposed proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Exact inequalities](../code/check_jet_numbers.py) · [Small examples](../code/check_jet_examples.py)

**Theorem.** Given an integer $B\ge2$, one can deterministically list all primitive magic squares of nine distinct positive integer squares with center root $e\le B$ in

$$
O(B^{37/100})
$$

bit operations. This includes finding the points. The argument uses neither a finiteness theorem for rational points nor a classification by geometric genus.

The constants are very large. In one step the proof uses a lattice of dimension 496,870,512. For actual searches the [edge sieve](edge-sieve.md) is much more useful. This theorem gives no upper bound on the center of a hypothetical solution.

## 1. Strategy

The [earlier point count](center-height-determinant.md) has exponent $3/8+\epsilon$ using [Salberger, Theorem 0.9](https://doi.org/10.1112/plms.12508). Here we construct auxiliary equations from local expansions **before** finding any points. The underlying divisibility argument is related to [Heath-Brown's determinant method](https://doi.org/10.2307/3062125).

Three features matter.

1. Large progression gcds give divisibility at the nodes. Small ones give a choice of two extra integral coordinates. The two searches cost $B^{0.3698}$ and $B^{0.3694}$ up to powers of $\log B$.
2. Two moduli can be joined by changing one prime exponent at a time. If a point moves to a different auxiliary curve we find it by intersection. Otherwise we can choose a prime of good reduction at the point **after** the curve is known.
3. The few possible curves with small Hilbert function can be processed once each, across all moduli and all choices of extra coordinates.

We write $\widetilde O$ to suppress powers of $\log(2B)$. All degrees, ranks and expansion orders used below are bounded by absolute constants.

## 2. Roots and progressions

Use the coefficient grid, a fixed rearrangement of the magic square, and the surface $X\subset\mathbf P^8$ of roots

$$
x_{ij}^2=e^2+iA+jB',\qquad -1\le i,j\le1,\qquad e=x_{00}.
$$

On $e\ne0$ write $a=A/e^2$, $b=B'/e^2$ and set $e=1$ in the normalized coordinates. The other eight roots have squares $\ell_{ij}=1+ia+jb$. They give an extension of degree 256 with independent sign changes, since the eight lines are distinct. The map to the plane of entries is finite.

For clarity, the coordinate ring is free over the polynomial ring on three roots whose squared entries are independent linear forms in $e^2,A,B'$. The other six roots satisfy monic square equations. Taking their exponents to be 0 or 1 gives a basis. This also proves integrality, by localization and the generic degree above. The resulting Hilbert function for $D\ge4$ is

$$
h(D)=\sum_{j=0}^6\binom{6}{j}\binom{D+2-j}{2}=32D^2-96D+112,
$$

where terms with $j>D$ are zero. Thus $X$ has degree 64.

Use the [eight progressions](eight-progressions.md#the-squareclass-of-a-triple) of three collinear cells in the coefficient grid. Choose signed roots congruent to 1 modulo 4. For a primitive point all roots are odd, and all have absolute value at most $\sqrt2 B$. For a progression $L=(u,v,w)$ write

$$
g_L=\gcd(u,v,w),\qquad d_L=(-1)^{(g_L-1)/2}g_L,\qquad F_L=(2v+u+w)/4 .
$$

We use two facts proved in the linked calculation. The positive $g_L$ are pairwise coprime and $F_L/d_L$ is a nonzero integral square. Put $G=\prod_L g_L$.

### Large product of gcds

Suppose $G>B^{0.48}$. In the degree $D$ coordinate ring require membership in $I_L^t$ for each $L$, where $I_L=(u,v,w)$. The loss in dimension for one progression is at most $32t^2$. Indeed choose a fourth root $y$ with square independent of $u^2,v^2$. Over

$$
\mathbf Q[u,v,w,y]/(u^2+w^2-2v^2)
$$

the ring is free with 32 squarefree monomials in the other roots. In degree $i$ in $u,v,w$ the dimension is $2i+1$. For each monomial the remaining degree fixes the power of $y$, so we lose at most $\sum_{i<t}(2i+1)=t^2$ per monomial.

Take $N=h(D)-256t^2$ independent forms in the intersection. This is fixed rational linear algebra. Clear denominators in the forms and in their representations in each ideal power. Every integral combination evaluated at a target root vector is divisible by $G^t$. Use

$$
D=4000,\quad t=240,\quad N=496870512,\quad \alpha=0.1849.
$$

### Small product of gcds

If $G\le B^{0.48}$, the three smallest gcds have product at most $B^{0.18}$. Try all choices of three different progressions and all positive triples up to this product. There are $\widetilde O(B^{0.18})$ choices by summing the two harmonic series. Write $d_1,d_2,d_3$ for the associated signed integers.

Adjoin two homogeneous coordinates of weight one,

$$
y_2^2=F_1F_2/(d_1d_2),\qquad y_3^2=F_1F_3/(d_1d_3).
$$

At a target with this triple we have integral lifts, with $|y_i|\le\sqrt2 B$. The extension has degree four even geometrically. Indeed the two functions have the squareclasses of the corresponding ratios up to constants. The orders at the exceptional curves over nodes of the second and third progressions detect their exponents separately, as in the [independence argument](progression-covers.md). Only that parity calculation is needed.

Take the monomial basis with the two new exponents 0 or 1. The parameters are now

$$
D=500,\quad t=0,\quad N=h(D)+2h(D-1)+h(D-2)=31681024,
$$

$$
\alpha=0.0947 .
$$

## 3. The lattice at a residue class

Use odd primes up to $L_B=\max(5,\lceil\log_2(2B)\rceil^2)$. For a point call a prime good for the surface step if all nine original roots are units there and, in the second search, the chosen $d_i,F_i$ are units too. We impose the corresponding unit tests on normalized residues. In particular these primes do not divide $G$.

Let $M$ have one or two such prime factors and $M\ge B^\alpha$. For every class modulo $M$ with $e=1$, fix a deterministic lift over each $\mathbf Z_p$ with $p^k\parallel M$. One can lift $a,b$ arbitrarily with the given residues and then take the roots specified by the class, by Hensel's lemma. The same holds for the two extra roots. All roots are power series with integral coefficients in the two changes to $a,b$, by the unit derivatives.

For an integral coefficient vector on the chosen $N$ forms let $P$ be its form. Put $r=\lfloor\sqrt{2N}\rfloor$. Impose the following homogeneous linear congruences at every $p^k\parallel M$ on the expansion of $P$ with $e=1$.

* Each coefficient of total order $i<r$ must be divisible by $p^{k(r-i)}$.

Only precision $p^{kr}$ is needed. At any compatible integral point the two parameter changes are multiples of $p^k$. Restoring the homogeneous scale $e$ gives $M^r\mid P(x)$, with the lifted coordinates included if appropriate. The index of this lattice is at most $M^s$, where

$$
s=\sum_{i=0}^{r-1}(i+1)(r-i)=\binom{r+2}{3}.
$$

One can impose one congruence at a time on a current basis. Pick an entry of the row on this basis of minimum valuation, eliminate the other entries modulo the prime power by basis additions and scale the pivot by the remaining factor. Skip a zero row. For fixed dimensions this takes polynomial time in $\log(2B)$.

By [Lenstra, Lenstra and Lovász, (1.9) and Proposition 1.26](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf), lattice reduction gives a nonzero vector of Euclidean length at most $2^{(N-1)/4}M^{s/N}$. Fix all tie choices. Thus

$$
|P(x)|\le C B^D M^{s/N},\qquad G^t M^r\mid P(x)
$$

with a computable constant $C$ independent of the triple. Use the sum of the coefficient norms of the basis forms times $2^{D/2+(N-1)/4}$, or round up. In the small-product case the forms are monomials.

In both cases $\alpha(r-s/N)+0.48t>D$. The two values of $r$ are 31,523 and 7,960. Consequently, for all sufficiently large $B$, the form vanishes at every target in the class. It is nonzero on the ambient surface by the choice of independent forms.

## 4. Plane equations and changing primes

Set $e=1$. In the second search multiply the form over the four sign choices of the extra coordinates and reduce their squares. Then in both searches multiply over all 256 sign choices of the other roots and replace their squares by $\ell_{ij}$. Integrality of the two coordinate rings shows this polynomial in $a,b$ is nonzero. Clear denominators and factor over $\mathbf Q$. Use the distinct irreducible factors $g$ with a fixed normalization of integer coefficients. Degrees are bounded and the coefficients have $O(\log(2B))$ bits, including after factoring.

Always test the singular points of each $g$ and the intersections of unequal factors of the same class. To test a finite set of plane points, take just the rational ones and check the original problem. The ratios of the squares to the center fix the primitive solution uniquely when all are positive rational squares. Take the least common denominator of their positive square roots and check the bound, distinctness and the magic sums.

For every pair of distinct allowed primes $p,q$ take the path of moduli

$$
M_j=p^j q^{b(j)},\qquad b(j)=\min\lbrace b\ge0:p^j q^b\ge B^\alpha\rbrace .
$$

Start at $j=0$ and stop at the first $j$ with $b(j)=0$. Each modulus is at most $B^\alpha\max(p,q)$ and the least common multiple of neighbors is at most $B^\alpha pq$. For **every** compatible pair of classes at neighboring vertices test all intersections of unequal factors across them. Enumerating classes at the least common multiple suffices. For any one or two prime powers the work of enumerating classes is at most the square of the modulus times a power of $\log(2B)$, by enumerating $a,b$ and lifting each choice of roots from the residue fields.

Take any as yet unlisted target. At each vertex using its good primes there must be a unique factor through its image, smooth there. The point induces compatible classes along each path, so this factor cannot change. Since the pure prime powers use the same deterministic rules on every path, there is **one and the same** $g$ for this point at every good pure prime power. It has a smooth rational point, so is geometrically integral. Otherwise the conjugate components would all pass through that point.

We next use this freedom to select a prime for a one-dimensional expansion. We need no assertion that all the auxiliary curves reduce well at the primes used to produce them.

## 5. Testing a curve without decomposing its lift

Work on the open plane where no $\ell_{ij}$ vanishes. Ignore factors supported in the complement. The inverse image in $X$ of the smooth part of $g=0$ here is étale. Above each of its geometric points each lift belongs to a unique smooth branch. Let $C$ be the projective closure of an irreducible component of this inverse image over $\overline{\mathbf Q}$, of degree $\delta$. All such components have the same degree and Hilbert function by the sign changes, which act transitively on sheets, and by Galois conjugacy. A component through a rational lifted point above a smooth point is itself defined over $\mathbf Q$ by uniqueness.

Put $d=\deg g$. Clearing $e^{2d}$ in the equation of the curve means multiplying $g(A/e^2,B'/e^2)$ by $e^{2d}$. The resulting form has degree $2d$ in the roots. Bézout gives $\delta\le128d$.

Fix $J=256$. Let $h_C(J)$ be the dimension of the restrictions of degree $J$ forms to $C$. It can be determined over $\mathbf Q(C_g)$, the function field of $g=0$, by the following calculation.

1. At a smooth point take $a$ as the variable if $g_b\ne0$, and otherwise take $b$. Solve for the other coordinate as a series. Use each choice where its derivative is nonzero.
2. Make a column for each degree $J$ monomial in the original roots, setting $e=1$. Divide the series of the monomial by its value at the expansion point. This amounts to using the square roots of the ratios of the varying $\ell_{ij}$ to their initial values, with constant terms 1.
3. Keep orders zero through $128dJ$. The rank of this matrix at the generic point is exactly $h_C(J)$. Indeed column scaling preserves rank. A nonzero section on $C$ has only $J\delta$ zeros with multiplicity, so a combination vanishing through the stated order is identically zero.

The same rank statement holds in characteristic zero at **every** smooth point under consideration, for the same reason. The normalized entries are rational functions of $a,b$ independently of the signs. This avoids factoring the lift into geometric components. At a good prime where the chosen partial derivative is a unit, we can perform the calculation modulo $p$. Any independent columns there remain independent in characteristic zero at a rational point reducing to that class.

We use the elementary lower bound

$$
h_C(J)\ge\binom{J+2}{2}-\binom{J+2-\min(\delta,J+1)}{2}.
$$

Indeed a general plane projection is birational onto a curve of degree $\delta$, so just the polynomials in the three projection coordinates give this dimension. The projection can be taken disjoint from the curve at its center and separating a general point from all others by avoiding the cone of secants through a chosen smooth point, including its tangent.

### Large Hilbert function

If $h_C(J)\ge5423$, process this factor at every pure prime power $M=p^k$ where it occurs, in its own class from Section 4. Require $g=0$ modulo $M$, some partial derivative a unit, and rank at least $n=5423$ modulo $p$ in the above calculation. Skip the class for this test if any requirement fails. Use $n$ independent columns and the **original monomials** for the next lattice.

Expand now in a single variable by Hensel lifting the equation of the curve and all the original roots. Lift the base point in the prescribed class first. With $r=n$, the index bound from Section 3 becomes $M^{n(n+1)/2}$, since there is one coefficient in each order. The short vector gives a form $H$ of degree $J$ with

$$
M^n\mid H(x),\qquad |H(x)|\le C' B^J M^{(n+1)/2}.
$$

For $M\ge B^{0.0947}$ we have $0.0947(n-1)/2>J$, so this value vanishes at every target in the class once $B$ is sufficiently large. Independence ensures $H$ is nonzero on the corresponding component. The choice of one good prime achieving the rank test for a target follows in Section 7.

### Extracting isolated points

A product over all signs could vanish identically on $g$ because $H$ might vanish on a different component. Instead compute

$$
\prod_{\sigma}(Z-H(\sigma x))=\sum_j A_j(a,b)Z^j
$$

over the 256 sign choices with $e=1$. Let $l$ be the smallest index with $g\nmid A_l$. Test the finite intersection $g=A_l=0$.

To see why this works, pass to the function field of a geometric component of the plane curve and then split the square roots. Exactly $l$ sheets give identically zero values of $H$, by the multiplicity of the root $Z=0$. The same $l$ works on each conjugate. Near a smooth point with nonzero roots all sheets exist as formal series, by étaleness, so these $l$ zero factors persist. At the target an additional sheet has value zero, since our branch is one on which $H$ vanishes at the point but is nonzero as a function. Thus $A_l$ vanishes there.

## 6. The short list of curves

If $h_C(J)<5423$, the lower bound of Section 5 gives $\delta\le21$. Store the normalized $g$ in a single list across **both** searches, all choices of triples and all moduli. Sort to remove duplicates. There are only finitely many different such $g$, independently of $B$.

Here are the details of finiteness. If $C$ spans $\mathbf P^s$ with $s<8$, the common zero set of the defining quadrics there has dimension at most one. Otherwise it would contain $X$, which spans $\mathbf P^8$. Choose $s-1$ general combinations cutting properly down to dimension one. Thus $\delta\le2^{s-1}$. In degree at most 21 the resulting lower bound $s\ge1+\lceil\log_2\delta\rceil$ also holds for $s=8$. For $\delta=1$ the arithmetic genus is zero. Otherwise write $\delta-1=m(s-1)+b_0$ with $0\le b_0<s-1$. The Castelnuovo bound

$$
p_a(C)\le\binom m2(s-1)+mb_0
$$

gives $2p_a(C)<2+3\delta$ throughout this range. On the crepant resolution the canonical class is three times the pullback of the hyperplane class. Adjunction gives negative self-intersection for each strict transform. The [finite-type argument for negative curves](center-height-determinant.md#curves-of-degree-at-most-ten-form-a-fixed-finite-set) now applies through degree 21. The plane images of this fixed finite set and their Galois orbits give only finitely many $g$. We need no a priori list or bound for their number to run the algorithm.

For an as yet unlisted target the component $C$ is geometrically integral and defined over $\mathbf Q$. By the [degree-ten exclusion](short-curves.md) and parity it has $\delta\ge12$. Thus $h_C(J)\ge3018$. For each stored $g$ independently take every odd prime in the range of Section 3 and its least power $M\ge B^{0.17}$. Enumerate just the smooth classes of $g=0$ modulo $M$ with nonzero roots modulo $p$, including every choice of their signs. This costs $\widetilde O(B^{0.17})$ per polynomial. Indeed one can start by trying all classes modulo $p$, then lift one free coordinate and solve uniquely for the other and the given signs.

Use the one-variable test of Section 5 with $n=3018$ when the rank allows it. Since $0.17(n-1)/2>J$ the argument goes through, including extraction by the coefficient $A_l$.

## 7. Good primes, effectivity and cost

For each target, the nonzero integer entries that must be units in Section 3 have product in absolute value bounded by a fixed power of $2B$. The product of the available primes grows as $\exp(\Omega((\log B)^2))$ by the prime number theorem. Thus sufficiently large $B$ gives at least two good primes. Once a common $g$ has been obtained by changing primes, take a nonzero partial derivative at the target and a nonzero minor for the required rank in that chart. Their numerators and denominators have $O(\log(2B))$ bits. This follows from fixed degrees and orders, from the coefficient bound on $g$, and from $a,b$ being ratios with denominator $e^2$ and absolute value at most 1. Hence there is a good prime where the derivative and minor are units. In the large Hilbert function case $g$ occurs at the appropriate class for this very prime by Section 4. The low Hilbert function case tests the prime independently.

All size tests here can be made effective without an unspecified threshold in the algorithm.

* Compare the explicit constants in the lattice bounds with the corresponding positive powers of $B$ using integer powers to clear fractional exponents.
* Compare the product of possible primes after dropping the largest with the bound on the input product, for instance $(2B)^{15}$ for nine roots, three signed gcds and three forms. For each $g$ also allow for clearing the derivative and the relevant minors. The recurrences use just powers of 2, the chosen partial derivative and the $\ell_{ij}$ in denominators. For any integer polynomial $Q$ used as a numerator or denominator one has
  $|e^{2\deg Q}Q(a,b)|\le B^{2\deg Q}\Vert Q\Vert_1$.
  Use the maximum of these bounds over the minors and charts, allowing for the product of the quantities to be kept nonzero. These are fixed-size calculations with $O(\log(2B))$-bit answers.
* If any sufficient size test fails, use exhaustive search for that input. Only finitely many inputs can cause this, by the strict margins and the prime product estimate. No such fallback is needed merely because an individual prime or a particular class fails a reduction test.

For completeness, the fixed-degree plane operations have bit cost polynomial in $\log(2B)$. For factoring substitute $a=T$, $b=T^m$ with $m$ larger than the total degree. The substitution encodes all possible factors injectively. Factor the resulting univariate polynomial over the rationals by [Lenstra, Lenstra and Lovász](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf), try the bounded number of subproducts, decode and check divisibility. At fixed degree the factor sizes follow also from the root bound and divisibility of leading coefficients for primitive integral factors. Intersections use nonzero resultants and rational root extraction, specializing both equations to recover the second coordinate. A singular locus is obtained using a nonzero partial derivative and checking both. Rational function ranks use ordinary polynomial arithmetic modulo $g$.

The number of paths, vertices per path and prime choices contributes only logarithmic powers. The dominant exponents for the surface and comparison steps are

$$
2(0.1849)=0.3698,\qquad 0.18+2(0.0947)=0.3694.
$$

Each class gives boundedly many factors and each one-variable test there takes polynomial time in $\log(2B)$. The stored curves cost $\widetilde O(B^{0.17})$ in total after sorting. Sorting the output also removes duplicates within the claimed bound. Absorbing logarithmic factors gives the theorem.

## 8. Reproduction and limits

From the repository root, run

```sh
python3 code/check_short_curves.py
python3 code/check_jet_numbers.py
sage -python code/check_jet_examples.py
```

The first two verifiers check the short-curve cases, the genus bounds and the four strict height inequalities using integer or rational arithmetic. The SageMath examples use a repeated grid centered at 25. They check rank-nine and rank-eleven lattices along a path using 3 and 11, including the two extra roots, and test the series ranks and extraction of an isolated point on other small examples. They do not implement the enormous full search. The proof of the algorithm, including termination and coverage, is the mathematical argument above.
