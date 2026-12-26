# Audit of quartic matching and the moving-prime search

26 December 2026 · [Proof and scope](../notes/moving-primes.md)

This is an internal AI audit. The checks use separate derivations and independently written programs by the same assistant. There has been no independent human review or formal verification. The unbounded incompatibility claim remains unproved.

## Mathematical checks

* **Equivalence.** In (1) the summand of negative valuation is the inverse phase for a positive sign, and the phase itself for a negative sign. Clearing this pole gives the negative of the stated sum in both cases. The opposite summand has valuation $4k$. Combining moduli gives $e^4$ only for a single consistent choice of all the Gaussian factors. Arbitrary independent local fourth powers would lose that implication.
* **Dependencies.** Rechecked the ordinary specialization of the [four-factor argument](../notes/block-factors.md). The product of the four real forms is $16E^2 b^2$. At $p^k$ in the center the aligned form has order at least $4k$, exhausting the product there. At an odd prime off the center, after dividing out the common outer gcd power, either no residual step valuation remains or the three real numerators become units of equal square. Exactly one sign choice then receives the residual even valuation. At 2 the last three valuations are $1,1,2$. The common sign follows from strict Cauchy–Schwarz with $b$ nonzero. For an odd $q$ dividing $f_2$ with $(2/q)=-1$, the two unequal signs on $a,d$ would change $W^{(q-(-1/q))/4}$ by a minus sign despite both values being $(e/q)$. A vanishing midpoint would already force $(2/q)=1$. This justifies the support used for $f_2$.
* **Direct check of the character actually needed.** In column 2 of the table only rows 0, 1 and 3 have entries. At alignment 2 replace $f_2$ by the other three factors in the Legendre symbol, since their combined product with $f_2$ has character one. The three classes multiply to $1/4$, a fourth power since 2 is a square. Thus the multiplier of $Q_p(L)$ is $Q_p(2)$ exactly in rows 0 and 3. Multiplying over $D$ selects row 3 alone. Multiplying over the complementary product selects row 0 alone. Both Jacobi symbols equal one because the signs on $a,c$ agree at $q$ dividing $f_2$ and $(e/q)=1$ there.
* **Quartic reciprocity.** The sign in [Theorem 3.14](https://websites.math.leidenuniv.nl/algebra/cft.pdf) has exponent $(q^2-1)(N-1)/16$, even. For a split rational denominator the product is a quotient after transporting conjugate fourth roots to one residue field. For an inert one the exponent on the norm-one element has the opposite sign. Either sign gives the same answer on fourth powers of the phase ratio equal to $1$ or $-1$. The argument would fail if $L$ were a nonsquare at a center prime, since changing orientation could then change its symbol. Squareness is obtained before using reciprocity. The $e$ restriction follows by changing the norm-$e$ parameter from that for $b$ to that for $a$, which changes the local fourth power from $1$ to $-1$ at every prime of $L$.
* **Sharpness of the dyadic count.** The image lattice contains twice every coordinate vector. Thus fixing the parity of all eight parameters leaves the four exponents determined modulo 4 up to a common shift by 2. All lifts are possible. The check enumerates all 256 signatures with the actual phase powers modulo 64. The proof of realizability at growing archimedean scale also needs the prime theorem, which is separate from the algebraic obstruction.
* **Boundary.** The factorization uses both exact relations. The projected search then needs just one of them in addition to the local eligibility test. It would be circular to assume the real sum for a single local candidate and deduce the other moving congruences. We use the real sum only as a necessary condition for a global solution.

## Exhaustion record

A probe is a pair of indices in the folded search before the bit filter. The third column counts eligible prime anchors or composite root choices after identifying simultaneous conjugates. A disjoint record uses six different primes away from the anchor.

| Bound | Mode | Anchors or roots | Probes | Modular hits | Disjoint | Square norms |
|---:|---|---:|---:|---:|---:|---:|
| 12000 | free | 161 | 138898595301 | 836987 | 775089 | 0 |
| 20000 | largest | 273 | 397042969646 | 1 | 1 | 0 |
| 20000 | largest composite | 1 | 7243438758 | 0 | 0 | 0 |
| 32000 | twice | 416 | 176041276175 | 0 | 0 | 0 |
| 32000 | twice composite | 7 | 31527828388 | 0 | 0 | 0 |
| 40000 | tight | 515 | 10999769635 | 0 | 0 | 0 |
| 40000 | tight composite | 8 | 3752241446 | 0 | 0 | 0 |

The single disjoint record from the largest-prime run has anchor 4561 and oriented pairs $(2657,-4273),(2897,-3617),(-449,593)$ with coefficients $(1,1,-1)$. A negative prime denotes conjugation from the representation with positive odd real and positive even imaginary coordinates. The residual norm divided by $4561^4$ is 11 modulo 13, a nonsquare.

The folded enumeration includes ties. The bit filter stores every low 21-bit residue, with all collisions retained by exact lookup. Signed 64-bit additions are safe since $3(40000)^4<2^{63}$. Modular products use signed 128-bit multiplication. The prime root lift works since the fourth power of a root modulo $p$ is 1 there, and raising it to $p^3$ lifts the fourth-power identity modulo $p^4$. For a composite anchor both Newton steps use the totient of the full modulus. All lifts are checked. No floating-point comparisons determine a match.

The prime runs preceded the composite extension. On prime inputs the generalized search replaces exclusion by equality with exclusion by gcd, which is equivalent for two primes. The second program below checks the full tight window independently, including composites.

## Independent computations

* The Python search through 1800 constructs prime roots by Newton iteration and uses the unfolded signed residues with direct dictionary lookup. It reproduces all 11 disjoint records of the free run up to permutation and overall sign, and zero for the other modes. It also checks the dyadic counts 64 and 16. For prime norms through 40000 the symbol checks with fourth power $+1$ use 305 inert and 327 split cases. With fourth power $-1$ and auxiliary primes through 400 they use 382 inert and 404 split cases.
* The two Python norm evaluations agree on the exclusion of all 775090 disjoint records. One constructs $H$ directly. The other expands its squared length using $3\prod n_i^4+2\sum_{i<j}c_i c_j n_k^4\operatorname{Re}(\beta_i^8\bar\beta_j^8)$ for $n_i=\mathrm N(\beta_i)$ and remaining index $k$.
* The second C++ implementation uses a prime sieve, two successive squarings of sets for eligibility, base-$n$ digit lifts, Euclidean inversion and the unfolded sum and difference test. It checks all 523 root choices in the tight window. It finds **zero** hits even allowing overlaps between the three pairs. Only this window was rerun in full with two different modular searches.
* The prior factorization and explicit approximation scripts passed again. The certified example fails all eight growing-prime tests for each defect.

## Reproduction

Run from the repository root using Python 3.10 or newer with assertions enabled, and a compiler with OpenMP and 128-bit integers. The recorded runs used g++ 14.2.0. Use temporary storage for the roughly 35 MB of output. The composite runs must produce empty output for these bounds.

```sh
set -eu
out=$(mktemp -d)
g++ -O3 -std=c++17 -Wall -Wextra -fopenmp code/block_sieve.cpp -o "$out/sieve"
g++ -O3 -std=c++17 -Wall -Wextra -fopenmp code/recheck_tight.cpp -o "$out/recheck"
python3 -B code/check_moving.py "$out/sieve"
OMP_NUM_THREADS=6 "$out/recheck"
"$out/sieve" 12000 free 6 > "$out/free"
for args in "20000 largest" "32000 twice" "40000 tight"
do
    set -- $args
    "$out/sieve" "$1" "$2" 6 > "$out/$2"
    "$out/sieve" "$1" "$2" 4 composite > "$out/$2-composite"
    test ! -s "$out/$2-composite"
done
cat "$out/free" "$out/largest" "$out/twice" "$out/tight" > "$out/all"
test "$(wc -l < "$out/all")" -eq 775090
python3 -B code/filter_hits.py < "$out/all"
python3 -B code/recheck_norm.py < "$out/all"
python3 -B code/check_block_factors.py
python3 -B code/check_block_example.py
```

## Priority check

Searches covered magic squares of squares, Gaussian center primes, prime-power and composite blocks, quartic reciprocity, fourth powers and rank restrictions. The comparison is scoped to the accessible literature and research notes.

* [Schwarz, composite Gaussian block balance](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/composite-blocks.md), especially equations (6)–(7), already gives the real-product argument and integral quotient. The norm condition is an immediate consequence. See also the [independent prime-power reconstruction](https://labs.ofertiber.com/magic-square/research?doc=research%2Fprime-support-audit%2FPROOF.md). The contribution of §3 here is the particular elimination of one unrestricted block and the checked ranges.
* [Dzoba](https://www.alphaxiv.org/abs/2612.low-genus-curves-rank-magic-squares-of-squares) treats genus and rank restrictions. For [Lavault](https://hexagonmath.org/2612.08411v1) this check relies on the [earlier repository review](rank-strata.md), since the direct preprint link was inaccessible on recheck. Qualitative finiteness alone supplies no exclusion in the windows here. Neither result is an input.
* [Jääskeläinen and Gebra Eyesus](https://doi.org/10.1080/0025570X.2026.2627855) study geometric configurations of Gaussian squares. Their published summary concerns rectangles and rhombi.
* Earlier work here includes [quartic characters on central gcds](../notes/quartic-reciprocity.md), [eight progressions](../notes/eight-progressions.md), [quadratic matching](../notes/block-factors.md) and [the moving-prime identities and approximation argument](../notes/balanced-approximation.md). The quartic matching uses classical Gaussian reciprocity on the outer gcd product. The construction prescribing its sign patterns uses [Kai, Theorem 1.2.1](https://arxiv.org/pdf/2209.11816).

I did not locate the same quartic matching, the 64-to-16 refinement or these block-product exclusions in the material checked. This does not establish priority.
