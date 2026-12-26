# Audit of the axial factorization and the balanced approximation

26 December 2026 · [Block factors](../notes/block-factors.md) · [Approximation](../notes/balanced-approximation.md)

The same AI system developed the argument and conducted this review. The independent checks consist of alternative calculations and separate exact code. There was no independent human or agent referee and no formal verification. The goal of excluding every balanced full-rank grid remains open.

## Scope and potential failure modes

* **Signs.** Fix each signed root to be $1\bmod4$. An arbitrary single-column reversal can change which two classes are paired. The reflection $u-v\mapsto v-u$ reverses that column on transposition. The absolute moment bound is invariant under these reversals.
* **Center.** The four factors account for $4k$ powers at $p^k\parallel e$ before any contribution from the omitted step. At an interior slot the two neighboring vertices can have unequal weights. Taking a full block at both vertices doubles the charge. If the omitted step itself vanishes modulo $p$, the aligned form also absorbs its entire squared contribution. A simple center prime dividing a step is allowed in (4). The subsequent matching rule requires ordinary primes.
* **Outer gcds.** If a zero midpoint has order below the step order, division by the common root power leaves three nonzero real numerators with equal squares modulo $q$. If the step order is exactly twice the common root order, there is no remaining charge. Dropping the outer factor would change the squareclasses and the modulus-32 conclusion. No coprimality with that factor was assumed.
* **Reciprocity.** In the split algebra one must keep conjugate coordinates together. For the nonsplit algebra the exponent in (5) is $(q+1)/2$ on the ratio, since the conjugate is the $q$th power. In either case raising the ratio to half the group order yields the character of its norm parameter. For $q\mid L_b$ both the equality and the reflected equality hold, forcing $\eta(q)=1$. For $q\mid f_1 f_2$ individually we only proved $q\equiv\pm1\bmod8$. The modulus-16 result is on the two whole factors.
* **Independent check of the blank entries in (8).** In a chosen split component replace $R_j$ by $s I j(1-E^2/(2j^2)+\cdots)$ with fixed sign $s$. For the aligned form the coefficient of $E^2$ is $I(-1/a+1/(2c)+1/(2d))=I b^2/(acd)$. After division by $m_i$ this supplies the missing residue up to a fourth power of a unit. The code compares fourth-power classes including this coefficient directly, without solving for the missing character from the other three. The normalized $2Ia=1$ in the test follows by a common fourth-power rescaling.
* **Dyadic modulus.** The first congruence $R_j\equiv E\bmod32$ by itself is too weak to divide by 4 and retain modulus 32. For ordinary centers the fourth powers of the ratios first imply $16\mid u,v$. This raises the precision to 128 before division. The final sign bit for $N_3$ uses $\eta(f_3)=(2/N_1)$ and not a blanket assumption that all three odd factors are $\pm1\bmod16$.
* **Counting.** There are $2^8$ formal assignments of the residues 1 and 5 modulo 8 to the eight block products. The four disjoint equalities leave $2^4$. This is a count of sign-labelled patterns. No density among actual candidate centers or independence from all prior tests is claimed.
* **Analytic estimates.** The minimum form can occur at any of the four indices. The argument uses the least $B_i$ and the largest real numerator bound separately. In (12) the duplicate cost for common primes concerns only the primes $\pm1\bmod8$. The bound counts an outer double prime once after removing one extra copy. The $10/7$ consequence for the unadjusted split radical inherits the sharp inputs, an exceptional equation and a height cutoff. The earlier congruences use none of these.
* **Approximation.** The power 32 in the local right inverse is the product of the column norm squared 8 and the exponent 4 on a norm-one parameter. A real direction uses $4\arg\pi$, and the output uses the square of a norm-one phase. The modulus norm grows like a fixed power of $\log X$. The area loss $\exp(-2(\log X)^{1/3})$ is smaller in the exponent than the square-root log error in Mitsui's theorem. The two deliberate shifts have the same sign and dominate all the angular errors. This gives nonzero defects without assuming nonexistence.
* **Center congruences.** In the example the root $I=-x/y$ modulo the norm of $x+\mathrm i y$ must be lifted to the fourth power of that norm. An initial check used the fraction at full precision, which failed the square-root assertion. The corrected program uses two Newton lifts and checks the actual scaled residue identity for both defects at all eight primes. Neither defect passes any of the eight tests. This is an example only.

## Reproduction

From the repository root, with Python 3.10 or later and assertions enabled, run

```sh
python3 -B code/check_block_factors.py
python3 -B code/check_block_example.py
python3 -B code/check_eight_progressions.py
python3 -B code/check_balanced_directions.py
python3 -B code/check_fourfold.py
python3 -B code/check_joint_radical.py
```

The first program checks 14,688 center lifts, including 10,800 interior cases, and 2,192 outer cases. It tests 1,612 local quartic configurations, 214,032 finite-algebra inputs, 8,192 dyadic form cases, 512 Gaussian power residues, 30,208 character twists and 156,849 real size configurations by integer inequalities. The reciprocity check enumerates sign matrices and the matching check enumerates all 256 block residue assignments. For a separate check of the local approximation, the code uses digit lifting in the rational circle parametrization at $2,3,5,7,13,17$ and verifies all 24 output coordinates modulo $p^{45}$.

The example uses 77 recursive Lucas certificates above the base prime 2. The program checks distinct prime norms, their relative sizes, the split valuations, positivity, primitivity, the four opposite pairs, both nonzero errors and all sixteen scaled center identities with integers. Floating point is used only for the final display. The finite example is independent of the asymptotic prime theorem. The four prior scripts also passed, including the earlier 336 center equality cases.

## Priority check

I searched for composite Gaussian blocks, magic hourglasses, congruences on center primes, quartic and quadratic reciprocity, progression gcds and simultaneous approximation in magic squares of squares. I also compared the following source materials directly.

* [Bremner, On squares of squares II](https://www.impan.pl/shop/publication/transaction/download/product/82367) records the classical parametrization and a seven-square example. Its pattern of missing entries does not supply four complete opposite pairs.
* The [Schwarz project](https://github.com/uwe-schwarz/magic-squares-of-squares) already develops [prime powers](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/block-balance.md), [composite blocks](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/composite-blocks.md), [a weighted three-block problem](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/three-block-p2qr.md) and the [three-offset normal form](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/hourglass-sunit.md). This includes both coefficient patterns, Gaussian orientations and monomial inequalities.
* [Dzoba](https://www.alphaxiv.org/abs/2612.low-genus-curves-rank-magic-squares-of-squares) treats rank restrictions and low-genus curves. [Bąk](https://aixiv.online/abs/2612.02222) treats directional elliptic ranks. The [previous comparison](fourfold.md) discusses the mixed projector and sign distributions. No result about one rank alone was taken to exclude the other.
* The earlier [direction argument](../notes/balanced-directions.md) already uses the real linear forms and interpolation. The [quartic tests](../notes/quartic-reciprocity.md) and [eight-progression argument](../notes/eight-progressions.md) already use local fourth-power characters, outer gcds and the character of $2+\sqrt2$. The [dyadic reconstruction](../notes/dyadic-reconstruction.md) already warns that separate finite-depth solutions need not fit a global grid. The new approximation uses actual ordinary integer opposite pairs, eight comparable prime norms, an interior real target and arbitrary fixed auxiliary primes.
* The external analytic input is [Mitsui's theorem as stated in Kai, Theorem 1.2.1](https://arxiv.org/pdf/2209.11816), including the uniform error for convex regions and invertible residue classes. The stronger theorem with a possible exceptional zero is unnecessary.

I did not find the same axial four-factor decomposition with the matching rule, or the same eight-prime approximation result, in these comparisons. This review is scoped and establishes no claim of first discovery.
