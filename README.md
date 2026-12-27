# The 3 × 3 magic square of squares

## Only finitely many primitive integer solutions

Using [OpenAI’s effective Vojta inequality](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) and [Carlson’s curve classification](https://aixiv.online/abs/2612.02329v2), **we prove that there are only finitely many primitive 3 × 3 magic squares of nine distinct positive integer squares**.

A square is primitive if its nine positive square roots have greatest common divisor one. Equivalently, there are only finitely many solutions up to common square scaling.

**Lean 4 formalization.** Antoine Lavault independently formalized the qualitative finiteness result stated above. His [paper](https://hexagonmath.org/2612.08411v1) credits Christopher D. Long’s earlier observation that Carlson’s classification and strong Bombieri–Lang imply finiteness up to common square scaling. His [Lean 4 repository](https://github.com/ALavault/mss-finiteness-lean) includes the proof and verification instructions. Our effective enumeration theorem lies outside the scope of this formalization.

**Is the finite list empty?** This remains open. We have neither found a square nor proved nonexistence.

[Ongoing research](RESEARCH.md) · [Paper](paper/exceptional-equations.pdf) · [Verification record](audits/verification.md)

## Paper and main results

[**Exceptional equations and effective enumeration for magic squares of squares**](paper/)<br>
Christopher D. Long · [Hexagon 2612.01455v1](https://hexagonmath.org/2612.01455v1) · [PDF](paper/exceptional-equations.pdf) · [TeX](paper/main.tex) · [Audit](audits/exceptional-equations.md)

**Effective enumeration.** Carlson’s Corollary 1.3 already gives finiteness under a non-density hypothesis. Our Theorem 1.2 gives a terminating procedure to list every primitive integer solution. It also treats any given number field up to common square scaling, with nonzero center. We have prepared the [first input and verification code](notes/effective-enumeration.md). We have no certified output equation or practical running-time bound.

**Unconditional degree criterion.** Normalize the center to one. Consider polynomials in the eight remaining roots that vanish at every rational point, including repeated grids, without vanishing identically on the surface. Such a polynomial of degree at most seven exists **if and only if no distinct square exists**. Theorem 1.1 gives the exact minimum degree in terms of two symmetry invariants.

## Rank restrictions · 26 December 2026

The [axial factorization and reciprocity test](notes/block-factors.md) pairs the eight Gaussian sign classes when the center root is coprime to all four steps. Each pair must have equal block products modulo 8. An [approximation theorem](notes/balanced-approximation.md) and [certified example](code/check_block_example.py) show how closely eight nearly equal primes can approach the addition equations while keeping all four opposite pairs exact. The two integer errors are nonzero. [Audit and limitations](audits/block-factors.md)

The [quartic matching theorem](notes/moving-primes.md) strengthens this restriction when every center prime is $1\bmod8$. Even for eight comparable primes $1\bmod16$, it leaves only 16 of the 64 labelled quartic signatures realizable by auxiliary approximation. A [verified search](audits/moving-primes.md) excludes ordinary centers with all eight blocks occupied, every prime $1\bmod16$, largest block at most 40,000 and largest-to-smallest ratio at most $5/4$. The unrestricted case remains open.

The [simultaneous norm tests](notes/simultaneous-norms.md) give a stronger exclusion for eight distinct primes, one per block, when 2 is a fourth power at every prime. For primes $1\bmod16$ with largest-to-smallest ratio at most $5/4$, **at least two primes must exceed 100,000**. Two [independent implementations](audits/simultaneous-norms.md) checked the range.

The [cubic exclusion](notes/cubic-boundary.md) raises the minimum residue degree of a sign row over $\mathbf Q(\mathrm i)$ to **four**. One high-genus curve realizes all sixteen rows at degree four. A curve carrying infinitely many comparable prime configurations must have a common degree at all rows and a disconnected cancellation graph at some row. Under the [surface non-density hypothesis](notes/norm-curves.md), the count of surviving configurations is $O_C(X^{1/4}/(\log X)^8)$. The general incompatibility question remains open.

The [quartic restrictions](notes/quartic-rows.md) exclude disconnected rows over every quartic field containing $\sqrt2$. Across fields of degree at most seven only finitely many normalized rows with an edge can occur. Degree eight admits infinitely many. A second [high-genus example](notes/edgeless-boundary.md) has all sixteen rows of equal degree and no edges, so the low-genus condition matters.

The [boundary valuation draft](notes/boundary-ties.pdf) gives a restriction in **every residue degree**. Under common support, at each odd place at least three of the four aligned boundary ratios have equal valuation on curves of genus zero or one. In genus zero they are the three smallest valuations. The [zero-counting note](notes/zero-counting.md) records a necessary bound for all sixteen norms and the open step toward excluding edgeless configurations. [TeX](notes/boundary-ties.tex) · [Checks and scope](audits/boundary-ties.md)

**One norm test is not enough · 27 December 2026.** An [elliptic curve and its unramified covers](notes/zero-count-limits.md) satisfy one of the sixteen tests over $\overline{\mathbf Q}$, with all six boundary directions, and **meet the zero-count bound $24n$ exactly**. A proof that excludes low-genus curves by counting zeros must therefore combine several tests. Weil reciprocity supplies one further global condition. For [disconnected reductions at 5](notes/disconnected-reductions.md), edgeless unit data without cancellation exist locally from residue degree four on, so the edgeless case needs a global argument. Without connectivity, the final step of the five-adic argument still shows that a genus-one vertex whose multiplicities are all divisible by 5 meets at most eight directions. [Independent review and priority check](audits/boundary-ties.md#independent-review-and-priority-check)

The [fourfold sign calculation](notes/fourfold.md) strengthens the joint bound when the four signs are biased toward one parity. Under the sharp height assumptions, approaching the exponent $64/21$ above a cutoff and off an exceptional equation requires at least **200 distinct primes** whose squares divide the four-step product. This restriction is specific to near equality. The note also gives an every-height alternative for center roots with at most five prime divisors. [Audit and exact checks](audits/fourfold.md)

The [joint radical inequality](notes/joint-radical.md) counts every prime of $uv(u+v)(u-v)$ once. Assuming sharp four-term $abc$ and a marked-line height bound, its radical is at least $e^{64/21-\epsilon}$ above a cutoff and off a fixed exceptional equation, where $e$ is the center root. A separate every-height test for Gaussian rank deficiency forces a four-term tuple of quality greater than $10/9$. [Proof checks and limitations](audits/joint-radical.md)

The [mixed-rank argument](notes/mixed-collision.md) bounds twelve two-cell root gcds at every height. If a coefficient of the primitive elliptic relation has magnitude at most three, all four associated gcds equal one. The [eight-mark estimate](notes/eight-marks.md) bounds the number of independent elliptic relations by one outside a fixed exceptional equation and bounded height. The [Gaussian calculation](notes/gaussian-section.md) forces at least a $1/3-\epsilon$ share of the logarithmic center into large reduced denominators under the conditions of (2).

The [Gaussian $abc$ test](notes/gaussian-spacing.pdf) gives an every-height necessary condition in mixed rank, including phase rank four. A proper mixed-rank grid would give a triple over $\mathbf Q(\mathrm i)$ of quality greater than $32/31$ with the normalized finite-prime radical. With the cited number-field estimate, the resulting cutoff is still far beyond search. [TeX](notes/gaussian-spacing.tex) · [Exact checks](code/check_gaussian_spacing.py)

[Results and assumptions](RESEARCH.md#two-remaining-rank-cases) · [Independent checks and priority](audits/rank-strata.md)

## Further results

| Scope | Result |
| --- | --- |
| [Unrestricted search](notes/edge-sieve.md) | The center root must exceed $2\cdot10^{15}$. A separate count checks the coverage of the computation. |
| [Explicit height estimates](notes/tower-bound.md) | A proposed bound for the largest root using ten iterated powers of two, still beyond feasible search. |
| [Slopes through 330](notes/slope-bound-330.md) | All 33,104 admissible reduced slopes in this range are excluded at every center height. |
| [Infinite families](notes/prime-slope-families.md) | Prime patterns give infinitely many excluded slopes, with a quantitative lower bound. |
| [Bounded enumeration](notes/determinant-search.md) | Theoretical search in $O(B^{37/100})$ bit operations for center root at most $B$. The constants are too large for practical searches. |

The [research guide](RESEARCH.md) covers open cases, descent attempts, literature audits and reproduction commands. This work is AI-assisted and has not been peer reviewed.
