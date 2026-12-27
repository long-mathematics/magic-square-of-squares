# Checks on the boundary valuation and zero-counting drafts

26 December 2026 · Internal verification record · Unrefereed

[Boundary draft](../notes/boundary-ties.pdf) · [Source](../notes/boundary-ties.tex) · [Zero-counting draft](../notes/zero-counting.md)

## Scope

The results concern the [simultaneous norm cover](../notes/norm-curves.md) with the signed fourth roots retained. The [support lemma](../notes/cubic-boundary.md#5-a-restriction-in-every-degree-for-curves-carrying-prime-values) explains the application to a fixed curve carrying infinitely many comparable eight-prime configurations. The valuation theorem allows arbitrary numbers of marks per row. The connected-reduction obstruction in Theorem 5 and the count in the companion use all sixteen directions of common size.

## Proof checks

* **Offsets on a ray.** Equal absolute orders give equal slopes far along a terminal ray. The four constant terms can differ. The proof uses persistence of a positive tie and harmonicity of the second and third absolute values. The conclusion that all four agree everywhere in §7 uses the additional unit hypothesis at every mark.
* **Reduction and genus.** The geometric inputs are the [genus formula (4.18.1) and slope formula, Theorem 5.15, of Baker, Payne and Rabinoff](https://arxiv.org/pdf/1404.0279). For a fixed pair the two coefficient determinants have absolute value 1 or 2. Thus the two quartics have disjoint simple branch sets even at 3. The separate determinant of absolute value 3 in §5 is used only after inert primes have been excluded. Factoring off Frobenius is necessary before using unramifiedness of a map between genus-one curves.
* **The exceptional vertex.** The congruence restriction $p\equiv1\bmod8$ in Theorem 4 uses descent to $\mathbf Q$, conjugation on the phases, and roots defined over $K=\mathbf Q(\mathrm i)$. It is stronger than the three-way tie in Theorem 1, which has no such descent requirement.
* **Unshared zeros.** In §8 a zero of one shifted factor can meet a pole of the other. For opposite orders the pole has even order $4m$. For equal orders with the third slot opposite, one unshifted factor has positive order, so its shifted factor is a unit. The common-zero count via the quadratic in $A/B$ uses $b>0$. The constant-ratio case in §9 uses a unit triple with $PQ$ outside $\{0,1\}$.
* **Degree and residue degree.** A place with residue field $\mathbf F_5$ can occur even in a high-degree field. Conversely, when $n=4$ with one closed point per direction and all ratios units over the chosen prime above 5, a local degree-three residue extension would leave a degree-one place. Section 6 excludes the latter under the unit hypothesis. Thus a row field with residue degree four is needed there.
* **Global multiplicity.** The correction at each mark for the zero-counting draft uses the minimum order of the individual terms. The degree of the effective divisor is independent of any further leading cancellation. The proposed strict lower bound for the support of at least one test is unproved.

## Reproduction

Run from the repository root with assertions enabled.

~~~sh
python3 -B code/check_boundary_ties.py
python3 -B code/check_zero_counting.py
tectonic notes/boundary-ties.tex
~~~

Both Python programs use the standard library. The first compares the twelve pair tests with the direct flips, checks the fields of sizes 5, 13 and 25, and produces a middle-tie violation for each of the eight rows of the [high-genus example](../notes/edgeless-boundary.md). Its final check concerns the nonzero characteristic-zero data $(1,16,256,4096)$, which the reduction theorem excludes on a full low-genus curve.

The second program checks all 32 factor counts and enumerates the normalized unit tuples over the field of size 125. The count vector in lexicographic order with plus first is $(0,0,6,6,0,6,0,6)$. A separate computation using base-five integer coordinates and the explicit twelve pair tests gave the same counts. The order-35 computation checks the possible orders after reduction and distinctness of the four squares. The formal lifting argument is in §10 of the draft.

Both programs passed. The PDF rebuilt to eleven pages and its extracted text agreed with the stored draft. These are internal checks of the calculations. The geometric proofs await independent review. Neither draft establishes a global low-genus exclusion or nonexistence of a magic square.
