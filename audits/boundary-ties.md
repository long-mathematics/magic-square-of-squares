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

## Independent review and priority check

27 December 2026 · Second reading by a reviewer who did not write either draft

**Verdict.** No error was found in Theorems 1, 4 and 5, Lemma 2, Corollary 3, the tables of §6 or the example of §10 of the boundary draft, or in §§1–3 of the zero-counting draft. The steps below were rederived by hand. The finite calculations were repeated by programs written separately from the repository's, with their own field constructions.

* **§3, genus one.** If a component $D$ of $\{M_2>0\}$ inside a component $C$ of $\{M_1>0\}$ had no boundary point in $C$, it would be open and closed in $C$. Then $D=C$, which is impossible since $C$ contains a singleton. So $D$ abuts a singleton, as the draft states.
* **§§7–9 without connectivity.** The reduction to residue curves at the start of the proof of Theorem 5 does not use connectivity, and neither does the final Cartier step. Together they exclude a genus-one active vertex with $a=0$ as the only active vertex at $p=5$; see [Proposition 1 of the disconnected note](../notes/disconnected-reductions.md#4-what-survives-without-connectivity). Connectivity enters only through the pair $12$ at rational vertices and the function $L$ at genus-one vertices.
* **The pair 12.** For the other five pairs, both constant products $PQ$ lie in $\{0,1\}$ exactly at the edge values of the ratio, where both tests through the pair are identically squares. The remark at the end of §9 is therefore specific to the pair 12.
* **The order-35 example.** Its reductions are edgeless at 5 and 7. Only 7 to 9 of the sixteen tests are squares in $\mathbf F_{5^6}$, and only 8 to 12 in $\mathbf F_{7^4}$. A mark with these data therefore has residue degree at least 12 above 5, residue degree at least 4 over $\mathbf F_{49}$ above 7, and degree at least 48 over $K$. The only primes at which a ratio of signed entries can reduce to $\pm2$ divide $\Phi_{35}(2)=71\cdot122921$ or $\Phi_{35}(-2)=281\cdot86171$. At all four the reduced graph is still disconnected, as §10 asserts.
* **The sum of sixteen bounds.** Every test can individually attain the zero-counting bound $24n$ in genus one, by the [single-test example](../notes/zero-count-limits.md#1-one-test-is-sharp-in-genus-one). The proposed strict inequality must therefore couple at least two tests.

**Programs.** `code/audit_boundary_ties.py` builds its own fields, using the lexicographically last irreducible modulus rather than the first. It checks the ratio differences behind Lemma 2, the determinants and sign coherence in Theorem 4, the tables of §6 at 5 and 13, connectivity of all 64 unit rows over $\mathbf F_{25}$, the $\mathbf F_{125}$ counts and aligned-cancellation masks, the order-35 reductions above, and middle-tie failures for the high-genus example. `code/unit_rows.c` enumerates unit rows over $\mathbf F_{5^f}$ for $f\le6$ and over prime fields, with Zech logarithms. Its counts at 125 agree with the repository's: $(0,0,6,6,0,6,0,6)$.

**Priority check.** Searches of arXiv and the web combined magic squares of squares with Berkovich skeletons, tropical or nonarchimedean methods, Gaussian norm equations, cancellation graphs and logarithmic differentials. They found no prior use of these arguments. The closest recent paper, [Auel–Singer](https://arxiv.org/abs/2609.09351), is reviewed [separately](auel-singer.md) and does not overlap. The [aixiv classification](https://aixiv.online/html/2612.02329v2) cited in the draft concerns the addition equations. The ingredients are standard and cited: the slope and genus formulas of [Baker–Payne–Rabinoff](https://arxiv.org/abs/1404.0279), Riemann–Hurwitz, and the expansion of a function in a $p$-basis. The single-test discussion in the new note relies on [Corvaja–Zannier (2013)](https://doi.org/10.4310/jdg/1361844938) and [Capuano–Turchet (2021)](https://doi.org/10.1007/s40879-021-00502-8) only for context.

~~~sh
python3 -B code/audit_boundary_ties.py
gcc -O3 -o unit_rows code/unit_rows.c && ./unit_rows 5 3
~~~

All checks passed. The review covers the arguments as written. It does not supply the missing global zero count, and neither draft establishes nonexistence of a magic square of squares.
