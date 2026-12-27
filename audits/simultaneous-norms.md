# Audit and priority check for simultaneous square norms

26 December 2026 · [Norm tests](../notes/simultaneous-norms.md) · [Curves](../notes/norm-curves.md)

**Verdict.** The stated partial results passed separate AI reviews and the checks below. No proof of incompatibility for all eight comparable primes was found. The review includes independently derived arguments and an independently written second sieve. These are internal checks, without external peer review or Lean verification.

## 1. Scope and proof checks

* **Separation of hypotheses.** A common imaginary defect for all four conjugation choices is essential. The real signs can be changed only by replacing a phase by its inverse and changing its coefficient sign. The norm then depends on the omitted Gaussian factor only through a rational square. The divisibility by its conjugate fourth power used in the [older search](moving-primes.md) is absent from the new search.
* **All four relations.** In local order the eight valuation rows always split into four groups of two. For a unit triple the all-positive sum comes from choosing the signs equal to the original coefficients. The two corresponding omitted pairs are disjoint. For the weighted triples, the original discrepancy vector maps to its sum and difference up to sign, so at least one is nonzero unless both vanish.
* **Gap.** The lower estimate for the real-part product allows the ideal value for the larger offset to be negative after taking $E^2-(a+b)^2$. Only the polynomial is evaluated at that value. The segment derivative bound is still valid. The mixed second difference of $r$ is strictly positive since both intervals have positive length. The reciprocal sum cannot vanish. The argument excludes only a range of nonzero errors. It cannot reject an exact square.
* **Two twists.** After the flip at slot 1, the fixed pairs change places and conjugate. This leaves $A$ fixed and takes $B$ to $-\\bar B$. Odd valuation in the Gaussian expression forces divisibility in its conjugate, including at inert primes. The determinant bound requires coprime $z,\\bar z$. All the variable fractions here are primitive. Only an upper bound is inferred from elliptic points, which need not lift. Dujella's height cutoff dominates the coefficients as well as the point heights.
* **Fixed level.** We independently expanded the reciprocal polynomial, cubic discriminant and resultants. The normalized cubic has six ordered roots in the sense of six permutations of its three distinct roots. The map is unramified there. The 24 simple branch points are on a genus-one curve. At $a=2$ the collapse gives elliptic components, so one cannot infer genus at least two from the six boundary directions. This value is excluded by the dyadic unit calculation. The level may vary with the primes.
* **Closure.** Surface non-density is a specified external hypothesis on each twist over $K=\\mathbf Q(\\mathrm i)$. No general-type conclusion for the whole fourfold is needed. The signs separate the three wedge terms because the three pair characters are distinct. On a component with infinitely many configurations the first slot must be nonconstant. Counting uses a parameter over $\\mathbf Q$ on the descended curve. Using an arbitrary Gaussian parameter would lose a factor of two in the counting exponent.
* **Boundary.** Fourth roots are included as coordinates of the lifted curves. Specializing only the underlying phases would not justify the extraction in (4). The quadratic argument was rederived separately, including the two eigenspace ranks and the distinction between the quartic involution and negation. At the reciprocal involutions the norm calculation takes place in $K$, where $-1$ is a square. The torsion bounds use two reduction primes in each field to control possible residue-characteristic torsion. The last sign contradiction needs both weighted triples. No contradiction has been deduced at a general cubic residue field.
* **Parameter count (original degree-three estimate, superseded by the [cubic exclusion and revised sieve](cubic-boundary.md)).** For a fixed rational branch all sufficiently large comparable primes avoid the finitely many bad primes. Squarefree centers force order one in the boundary directions and in the corresponding specialized factors. At a prime of $K$ over a center prime only one factor can contribute. The conjugate Gaussian prime accounts for the negative row. There are eight positive and eight negative rows. The original lower bound on the degree of the first slot was 24. In that hypothetical equality case the eight cubic numerator factors over $K$ paired with their conjugates would give disjoint irreducible sextics over $\\mathbf Q$. Root count Mertens estimates give the required dimension-eight sieve bound, with the ratio of the products up to $w$ and $z$ equal to $(\\log z/\\log w)^8(1+O(1/\\log w))$ for $2\\le w\\le z$. All implicit constants may depend on the finite collection of curves.

## 2. Direct sieve

The following counts use the same first twelve fields in both implementations. The first three rows are regression checks within the fourth, so the counts are not additive. Every row requires 2 to be a fourth power at every selected prime.

| Maximum | Class | Ratio bound | Primes | Disjoint oriented triples of pairs | After 12 fields | After 55 |
|---:|---|---:|---:|---:|---:|---:|
| 10,000 | 1 mod 16 | 5/4 | 69 | 5,294,400 | 2,776 | 0 |
| 25,000 | 1 mod 16 | 5/4 | 154 | 863,712,000 | 455,890 | 0 |
| 40,000 | 1 mod 16 | 5/4 | 252 | 34,665,557,280 | 18,416,926 | 0 |
| 100,000 | 1 mod 16 | 5/4 | 587 | 4,805,487,021,600 | 2,550,167,072 | 0 |
| 32,000 | 1 mod 16 | 2 | 204 | 917,846,888,640 | 487,227,097 | 0 |
| 40,000 | 1 mod 8 | 5/4 | 505 | 2,042,139,132,000 | 1,083,204,745 | 0 |

[First program](../code/six_norm.cpp). Sort the pairs by decreasing larger prime, choose the largest prime with positive orientation, and use both orientations for every other label. For largest prime $p$ with $k$ eligible smaller primes in the window the expected count is $480\\binom{k}{5}$. The program reports this theoretical count. It computes fourth powers of the norm-one phases in $\\mathbf F_{q^2}$ for each inert prime $q$ and indexes them by a generator of the subgroup of order $(q+1)/4$. Dividing the sum by its first term preserves its norm. Masks encode which third terms have square norm for the sum with two given terms, including zero. The first twelve masks are intersected in parallel. The remaining tables are queried only for disjoint survivors. Every mask bit corresponds to an actual oriented pair. Sign reversal of all six factors conjugates the sum. It is the only orientation symmetry used.

[Independent program](../code/verify_six.cpp). For the first four rows it instead fixes the smallest prime and gives it positive orientation. It generates primes by a sieve and tests the fourth power of 2 by direct enumeration of fourth powers, cross-checking the sum-of-two-squares criterion. It lists the finite subgroup by its defining equation and tests the squared length as 3 plus twice the sum of three scalar products. It counts disjoint choices by population counts of masks **before** testing. All three counts match at each cutoff, including 100,000. The two wider windows were checked with the first sieve and independent combinatorial totals only.

The fields are the primes $q=3\\bmod4$ from 11 through 599, with indices 6 through 17 (zero-based in increasing order) moved to the front. All modular coordinate computations fit in signed 32 bits at these auxiliary primes. Modular powering at the center primes uses 64-bit intermediate products. Counts fit in unsigned 64 bits. A separate undefined-behavior sanitizer run through 12,000 for 1 mod 8, ratio 5/4, had 1,307,472,480 tests and no final survivors.

### Reproduction

Run at repository root with Python 3 and SymPy, g++ with OpenMP and assertions enabled. The first executable writes the survivor list to standard output and the counts to standard error. The survivor lists should be empty.

```sh
set -eu
out=$(mktemp -d)
python3 -B code/check_norms.py
g++ -O3 -std=c++17 -fopenmp -Wall -Wextra code/six_norm.cpp -o "$out/six"
g++ -O3 -std=c++17 -fopenmp -Wall -Wextra -march=native code/verify_six.cpp -o "$out/verify"
for x in 10000 25000 40000 100000
do
    OMP_NUM_THREADS=5 "$out/six" "$x" 16 5 4 > "$out/hits"
    test ! -s "$out/hits"
done
OMP_NUM_THREADS=5 "$out/six" 32000 16 2 1 > "$out/wide"
OMP_NUM_THREADS=5 "$out/six" 40000 8 5 4 > "$out/eight"
test ! -s "$out/wide"
test ! -s "$out/eight"
OMP_NUM_THREADS=6 "$out/verify" 100000
```

The [symbolic checks](../code/check_norms.py) also cover the rectangle product and mixed difference, the two elliptic maps, all sixteen projection sizes, the finite elliptic point counts, the weighted sign contradiction and the genus-13 elimination identities.

## 3. Priority and attribution

The searches covered Gaussian fourth powers, magic hourglasses, prime-support projections, simultaneous square norms, low-genus curves, quartic twists and Fermat equations over the Gaussian field. We compared the following sources.

* [Houston (2016)](https://bosker.wordpress.com/2016/08/02/squares-of-squares-and-the-group-of-rational-points-on-the-circle/) uses rational circle points for the sum and difference conditions. [Cain (2019), §§3–4](https://arxiv.org/abs/1908.03236) gives the fourth-power encoding, real sums and Gaussian supports.
* [Schwarz, composite blocks](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/composite-blocks.md), especially (6)–(7), already obtains the rational quotient, and also develops projection orientations and relations between the two coefficient types. The individual necessary norm test follows immediately. Earlier work here includes [projected phases](../notes/projected-phases.md), [two-factor recovery](../notes/two-factor-search.md), [coprime projection](../notes/coprime-projection.md), [axial factors](../notes/block-factors.md) and [the first moving-prime sieve](../notes/moving-primes.md). The new enumeration omits both members of one pair and uses no exact-sum filter.
* [Carlson](https://aixiv.online/abs/2612.02329v2) and [Dzoba](https://www.alphaxiv.org/abs/2612.low-genus-curves-rank-magic-squares-of-squares) study the surface of exact grids. [Lavault's formalization](https://github.com/ALavault/mss-finiteness-lean) concerns qualitative finiteness for those grids. The square-norm covers here have additional points, and we do not transfer those curve classifications to these covers.
* [Dujella, Acta Arithmetica 217 (2025), 309–332](https://doi.org/10.4064/aa231221-9-10), [Corollary 1.3 in the preprint](https://arxiv.org/pdf/2312.03655), supplies the uniform elliptic point estimate. We use the case of a rational point of order two over a fixed number field.
* The Gaussian Fermat–Hilbert obstruction is classical. See also [Quartic equations with trivial solutions over Gaussian integers](https://arxiv.org/abs/1607.08648). The boundary proof includes its own rank and torsion argument. The double-cover formula is classical, as in [Hirzebruch, Algebraic surfaces and examples of Hilbert modular surfaces](https://hirzebruch.mpim-bonn.mpg.de/id/eprint/99/1/M8_Aufsatz.pdf), Part I, Example 4. The sieve uses [Garcia–Lee, Theorem 1](https://arxiv.org/pdf/2007.10313) and [Tao, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/).
* [He and Jian, Effective Strong Bombieri–Lang and Integral Points on Surfaces](https://hexagonmath.org/pdf/2612.08413v1) describe a potential effective route to the exceptional curves under the inputs specified there. We have not run such an algorithm or certified an exceptional equation here.

No identical treatment of the four-triple quadratic boundary obstruction, the error gap, the counting bounds for these norm conditions or the direct six-prime windows was located in this comparison. This is a scoped literature check and establishes no claim of first discovery.
