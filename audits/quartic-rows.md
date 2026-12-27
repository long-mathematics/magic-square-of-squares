# Audit and priority for disconnected rows

26 December 2026 · [Quartic rows](../notes/quartic-rows.md) · [Edgeless example](../notes/edgeless-boundary.md)

This is an AI-assisted audit with an independent mathematical route for the quartic exclusion over $\mathbf Q(\zeta_8)$ and separate arithmetic checks. There was no external referee or Lean verification.

## A second proof over the eighth cyclotomic field

Write $F=\mathbf Q(\zeta_8)$. Suppose $[M:F]\le2$ and $a^2=1-t^4,\ b^2=1+t^4$ with $t\ne0$ and $t^8\ne1$. Then
$$
 x=a/b,\qquad y=\sqrt2\,t/b,\qquad x^4+y^4=1,\qquad 1+x^2=2/b^2 .
$$
The Fermat point is noncuspidal and $1+x^2$ is a square in $M$. This is a specialization of the familiar Fermat correspondence, compare [Yao, Theorem 9.2](https://hexagonmath.org/pdf/2612.01748v1#page=21).

[Ishitsuka, Ito and Ohshita, §7, Theorem 7.3](https://arxiv.org/pdf/1804.07109#page=11) list all 188 points over extensions of $F$ of degree at most two. The twelve cusps do not qualify. Each of the other 176 has field of definition of degree two, so that field must be $M$. Taking fourth powers in their list gives the following table. For each seed $b_0$ take the orbit under $b_0\mapsto 1-b_0$ and $b_0\mapsto 1/b_0$. These operations just permute the three homogeneous fourth-power terms.

| Field over $F$ | Seed for $x^4$ | Points | Split prime | Reduced orbit |
|---|---|---:|---:|---|
| $F(\sqrt[4]2)$ | $-1$ | 48 | 73 | $2,37,72$ |
| $F(\zeta_3)$ | $-\zeta_3$ | 32 | 97 | $36,62$ |
| $F(\sqrt{-7})$ | $\alpha^4,\ \alpha^2-\alpha+2=0$ | 96 | 113 | $8,15,16,98,99,106$ |

The seeds and orbit values are units at the respective primes. For every pair of fourth roots of the reduced orbit value and its complement, $1+x^2$ is a nonzero nonsquare. The [standalone verifier](../code/check_fermat_lifts.py) enumerates all pairs in the three prime fields. This proves the quartic case of the two-square lemma independently of the Jacobi trace elimination. The main proof also covers odd-degree rank-zero extensions of $F$.

## Reproduction

From the repository root, with Python 3.10 or later and SymPy, run

```sh
python3 code/check_quartic_rows.py
python3 code/check_fermat_lifts.py
python3 code/check_edgeless.py
```

All passed. The last two require only the standard library.

## Adversarial checks

* **Trace elimination.** The two norm arguments address both possible vanishing denominators before using the addition formula. When $t'=-t$ the nonsquare class of $u=t^2$ matters. This case uses the entire lists on the two cubics, including the points with $x=\pm1\pm\sqrt2$ on $E_{-1}$. In the other cases the sextics were independently split into six linear terms each over $F[p]$ and the 36 comparisons checked. The [published checker](../code/check_quartic_rows.py) instead computes their resultant over the rationals and the common factors at all surviving $p^2$. No normality of an odd-degree extension is assumed.
* **Ranks.** The reduction argument uses one place with residue degree dividing four at each split prime. A factor of degree three would leave a degree-one place. Reduction at 5 only handles the prime-to-5 part. At 13 the 5-torsion splits into the two eigenspaces and the order over the fourth residue extension is divisible by 25 exactly. Both 5-eigenlines cannot occur over the same quartic field. The order-four translations on the minus quartic require the additional test $2(1+b)$, since checking a point of order five alone would miss translates.
* **Finiteness.** Zero is allowed in every square test. With 2 nonsquare, a vanishing unit cross test forces a second one because a square and twice that square cannot both be nonzero squares. The resulting progression has fixed difference one. Its center is a fourth power after a possible sign reversal. For the genus-49 cover, a nonconstant function of degree 15 would meet the diagonal in only 30 points counted with multiplicity, fewer than the 32 distinct fixed points of each flip. The gonality argument gives finiteness through degree seven, with no explicit bound on heights. It does not prove that the finite set is empty. The field-generation step uses the lower bound four and would fail in degree eight.
* **Degree eight.** A nonconstant morphism of smooth genus-one curves becomes an isogeny upon choosing compatible origins, so the positive rank on the target does imply positive rank on the source. The order test uses the ordinary integral equation $y^2=x^3-2x$. At a cancellation the fifth-order corrections dominate an order-four pole. At infinity the derivative of the common phase contributes the shift by one. The code checks all sixteen choices separately. The disjoint odd prime valuations for the example at 13 certify both degree eight and the exclusion of $\sqrt2$.
* **Quartic converse.** The point on the genus-49 curve supplies all square roots over its residue field. Interpolation uses a primitive element of that field. No assumption that the middle coordinate is primitive is needed. When restricting to the image, an order of one forces ramification index one, and the previously proved lower bound forces residue degree four.
* **Empty graphs.** The [second construction](../notes/edgeless-boundary.md) uses only the eight linear fractional functions. In the [verifier](../code/check_edgeless.py) one calculation works from the $V_j$, the other from the Laurent coefficients of the original $Z_j$. Their corresponding leading classes agree up to sign and a rational square. Valuation parities give rank 17 at every mark, independently recovered by split-prime quadratic characters. Rank 16 of the length classes forces the full global degree already at one mark. The rational place at infinity is needed for the asserted geometric degree. There is no deduction of genus zero from having a rational parameter on the underlying line.

## Priority check

Searches on 26 December 2026 covered quadratic points on the Fermat quartic, simultaneous quartic squares, torsion over cyclotomic fields, five squares in progression, gonality and low-genus curves for magic squares.

* The quadratic Fermat classification is prior work as credited above. See also [González-Jiménez, Theorem 1](https://arxiv.org/abs/2602.01398) for Mordell's method, the role of two elliptic ranks and an odd-degree torsion result over the rationals. The [Explicit-Formulas Database](https://www.hyperelliptic.org/EFD/g1p/auto-jquartic.html) gives the Jacobi law used after scaling. [Newman](https://arxiv.org/abs/1602.08934) studies torsion growth over quadratic extensions of quadratic cyclotomic fields. The present statements require simultaneous lifts and apply to the four-triple residue tests.
* [González-Jiménez and Nguyen Xuan Tho](https://arxiv.org/abs/2602.01380) study five squares in progression over certain quartic fields over $\mathbf Q$. Our quartic degree is over $\mathbf Q(\mathrm i)$, and the fourth-power center and fixed difference lead to a different cover. The bounded-degree finiteness argument is classical, see G. Frey, *Curves with infinitely many points of fixed degree*, Israel J. Math. 85 (1994), 79–83. The point $(13,239)$ on $z^2=2t^4-1$ is classical, see [Euler, Elements of Algebra](https://www.hlevkin.com/hlevkin/90MathPhysBioBooks/Math/Euler/ElementsOfAlgebra_LeonhardEuler_Edition2015.pdf#page=335).
* [Carlson](https://aixiv.online/html/2612.02329v2) and [Dzoba](https://www.alphaxiv.org/abs/2612.low-genus-curves-rank-magic-squares-of-squares) study the surface of exact grids. Neither lifted example here imposes the exact addition equations. The degree-eight example concerns individual rows. The common-support example concerns a curve of high genus.

I found no identical application to the four norm projections, no matching seven/eight cutoff for their nonempty graphs, and no matching construction of all sixteen edgeless rows with common support. This scoped comparison cannot establish first discovery.
