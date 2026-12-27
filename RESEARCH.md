# Ongoing research on magic squares of squares

[Main results](README.md) · [Paper](paper/exceptional-equations.pdf) · [Verification record](audits/verification.md)

The existence question remains open. The sections below collect proposed proofs, searches and obstacles. Individual notes specify which assumptions and computational checks each argument uses. This work is AI-assisted and has not been peer reviewed.

| Research direction | What to look for |
| --- | --- |
| [Two remaining rank cases](#two-remaining-rank-cases) | Eight elliptic marks, divisibility tests and Gaussian rank three |
| [Effective enumeration](#effective-enumeration) | The missing exceptional equation and how to test it |
| [Rational points](#rational-points-and-the-general-conjectures) and [counts](#counting-possible-solutions) | Point counts on slope curves, general conjectures and density bounds |
| [Polynomial obstruction](#a-polynomial-irreducibility-criterion) | A criterion for the remaining four entries to be squares |
| [Elliptic curves](#elliptic-curves-and-2-adic-rank-obstructions), [sign directions](#sign-directions) and [rank three](#rank-three) | Quotient tests, Gaussian valuations and outstanding exponent patterns |
| [Other approaches](#three-further-routes-toward-nonexistence) and [descent](#descent-and-transformations) | Restrictions on possible transformations and local arguments |
| [Literature audits](#parallel-audits-of-the-literature) and [checks](#reproduce-the-checks) | Evidence, limitations and reproduction commands |

## Two remaining rank cases

**26 December 2026.** Use $H=\log e$ for the center **root** and the coefficient grid $e^2+iu+jv$. The ranks $(2,3)$ and $(3,3)$ refer to the two triples of elliptic points. The phase rank refers to the four opposite pairs. Both cases below still need a nonexistence proof or a construction.

* **Mixed $(2,3)$, phase rank four.** The [twelve gcds](notes/mixed-collision.md) divide three explicit elliptic denominators attached to $(12,36)$ on $y^2=x^3-36x$. Their product has log at most $O(H^{2/3})$, improving to $O(\sqrt H)$ for a two-term relation. This holds for any phase rank and at every height.
* **$(3,3)$, phase rank three.** Let $R$ be the largest absolute coefficient in the primitive phase relation. The [Gaussian section formula](notes/gaussian-section.md) bounds the logarithmic mass in every two-plane by $2/3+\epsilon$. For every $6K^3<R$, at least $1/3-\epsilon$ of the mass must have reduced denominator greater than $K$. These are simultaneous estimates outside one fixed equation and bounded height for each $\epsilon$. The [elementary gcd bounds](notes/gaussian-gcd.md) apply at every height.
* **All ranks.** The [eight-point Gram inequality](notes/eight-marks.md) extends Dzoba's six-point restriction to include both diagonals. Outside a fixed equation and bounded height, at most one independent elliptic relation survives. In phase rank three the normalized Gram matrix is asymptotically diagonal in the precise sense of [formula (10)](notes/gaussian-section.md#7-the-gram-matrix-of-eight-elliptic-marks).
* **Exceptional equations.** The [two eliminants and counting bounds](notes/rank-equations.md) give a subpower count for phase rank three under Carlson's curve classification and Faltings. A separate deduction uses the plane height bound quoted in [Lavault's Lean preprint](https://hexagonmath.org/2612.08411v1). Its full qualitative finiteness theorem is stronger for counting. The rank estimates isolate what follows from fewer inputs.

See the [audit and priority record](audits/rank-strata.md) for the source versions and the scope of the checks. No exceptional equation covering all proper grids was computed.

### A joint radical for all four steps

The [working proof](notes/joint-radical.md) uses paired four-term zero sums over the Gaussian field and five lists of reciprocal entries. Let $\Lambda=\log\operatorname{rad}(uv(u+v)(u-v))$. Let $D$ be twice the largest positive height excess over the radical among the fourteen tuples, and $J$ the corresponding maximum for the five lists, without doubling. The finite inequality is

$$
 \Lambda+19D+\tfrac{17}{21}J\ge\tfrac{64}{21}H .
$$

* **Gaussian dependence at any height.** If the phase rank is below four, some tuple among the first twelve has $h\ge(10/9)R+(\log 2)/27$. Its radical is normalized by the field degree. This test has no exceptional equation and assumes no height conjecture.
* **With sharp height estimates.** For every tolerance $\epsilon>0$, above a cutoff and outside a fixed proper equation, sharp four-term $abc$ forces phase rank four and $\operatorname{rad}(e)\ge e^{1-\epsilon}$. Adding the sharp genus-zero marked-line bound yields $\Lambda\ge(64/21-\epsilon)H$ and $\max(u,v)/\gcd(u,v)\ge e^{5/7-\epsilon}$. The inequalities allow full-rank sign distributions and leave the exceptional grids unresolved.
* **Equation construction.** Given the four-term exceptional polynomial of degree $N$, the [conversion code](code/four_term_pullback.py) produces a parameter equation of degree at most $56N$, or $48N$ for the rank test. We have not computed the source polynomial or the height constant.

The [audit](audits/joint-radical.md) records a correction at simple center primes, checks of both height normalizations and exact reproduction commands for the [local tests](code/check_joint_radical.py).

### Balanced prime blocks and the two addition equations

The [four-factor identity](notes/block-factors.md) decomposes each axial step by the three Gaussian signs on the other slots. It includes primes where a pair has a common divisor. For a center coprime to all four steps we obtain the following restrictions at every height.

* The eight sign classes fall into four pairs whose block products must agree modulo 8. Exactly 16 of the 256 formal assignments of residues 1 and 5 satisfy this condition. This counts patterns, not solutions.
* For either axial step $b$ the product of the two outer root gcds of that step is congruent to $\pm(e^2+b)$ modulo 32.
* For $P$ the largest absolute pair moment, the part of $uv$ supported on primes $\pm1\bmod8$ is at least $(3/64)e^2\exp(-6P)$. This bound allows square central gcds as well. A separate bound for its radical retains the height excesses.

The [approximation theorem](notes/balanced-approximation.md) constructs four exact opposite pairs with eight comparable prime norms, full Gaussian rank and simultaneous approximation at the real place and any fixed set of auxiliary primes. Both addition errors stay nonzero. The final section gives the two exact tests at the growing center primes. Proving a failure of at least one test for every balanced configuration remains open.

[Audit and prior work](audits/block-factors.md) · [Local checks](code/check_block_factors.py) · [Certified near miss](code/check_block_example.py)

### Fourth powers at growing center primes

For ordinary centers with every prime $1\bmod8$, the [quartic matching theorem](notes/moving-primes.md) forces the products of the quartic characters of 2 to agree across each matched pair. It also forces $e\equiv1\bmod16$. For one prime $1\bmod16$ in each class, 64 labelled signatures occur with arbitrary real and auxiliary precision. Exactly 16 pass the matching rule.

If all eight blocks occur and all primes are $1\bmod16$, the [block search](audits/moving-primes.md) requires at least two block products above 12,000 and one above 20,000. The largest must exceed 32,000 for ratio at most 2 and 40,000 for ratio at most $5/4$. The last range has a second complete modular implementation. The bounds refer to products within sign classes, including prime powers.

### Simultaneous Gaussian square norms

[Four projections and sixteen tests](notes/simultaneous-norms.md) study candidates before imposing the two addition equations. For ordinary centers with one prime per block and 2 a fourth power at each prime, the $5/4$ ratio window is excluded through 100,000 for primes $1\bmod16$, and through 40,000 for primes $1\bmod8$. In the first window the [independent verifier](code/verify_six.cpp) reproduced the [six-prime sieve](code/six_norm.cpp) on all 4,805,487,021,600 disjoint orientations. The two omitted primes are unrestricted for each tested projection.

Without a size cutoff, at fixed positive lower bound on $t_2/E$, simultaneous square norms require either exact addition or a largest addition error of order at least $E^{5/8}$. The number of labelled candidates with eight prime blocks bounded by $X$ is at most $X^{4+o(1)}$ by two elliptic curves.

The [geometric reduction](notes/norm-curves.md) gives a genus-13 curve at each fixed admissible level of an auxiliary invariant. The [cubic boundary theorem](notes/cubic-boundary.md) raises the minimum residue degree of a sign row over $\mathbf Q(\mathrm i)$ to four. The proof classifies all 32 closed cubic points of $y^2=1-t^8$ and rejects the simultaneous square lifts at 17. Assuming non-density for the signed double-cover surfaces, the number of candidates with all eight primes in $[X/C,X]$ is $O_C(X^{1/4}/(\log X)^8)$. The remaining curves and isolated points have not been determined.

All sixteen rows occur at degree four on one high-genus curve. For a fixed curve carrying infinitely many comparable configurations, however, the entire boundary must consist of those sixteen rows, with a common degree. Cancellation graphs connected at every row force genus at least two. This excludes the case in which every boundary field is $\mathbf Q(\mathrm i,\sqrt2,\sqrt3)$. Further [quartic restrictions](notes/quartic-rows.md) show that a disconnected row in degree four requires $\sqrt2\notin M$ and rank at least two on each of $y^2=x^3\pm x$ over $M$. With any edge it yields five consecutive squares centered at a fourth power. The resulting genus-49 curve has gonality 16. Across all residue fields the normalized rows with edges are finite through degree seven, and degree eight has an infinite family.

The [edgeless example](notes/edgeless-boundary.md) realizes the entire support of sixteen rows with common degree 65536 on a single curve. Its genus is at least 212993. Thus a general obstruction needs more than the row and support conditions. The low-genus case remains open.

[Quartic audit and priority](audits/quartic-rows.md) · [Trace and rank checks](code/check_quartic_rows.py) · [Independent Fermat check](code/check_fermat_lifts.py) · [Edgeless certificate](code/check_edgeless.py)

[Norm audit](audits/simultaneous-norms.md) · [Algebra and count checks](code/check_norms.py) · [Cubic audit and priority](audits/cubic-boundary.md) · [Arithmetic checks](code/check_cubic.py) · [Independent enumeration](code/check_cubic_jacobian.py)

### Low-genus curves and edgeless rows

For the [boundary valuation draft](notes/boundary-ties.pdf), order the four valuations of the aligned ratios at an odd place as $b_1\le b_2\le b_3\le b_4$. Under common support the following restrictions hold without a bound on the degree of the mark.

| Genus | Necessary condition |
| --- | --- |
| 0 | $b_1=b_2=b_3$ |
| 1 | $b_1=b_2=b_3$ or $b_2=b_3=b_4$ |
| 2 through 4 | $b_2=b_3$ |

Any single row of the degree-65536 example violates the middle equality at some odd place. For genus at most one and all sixteen directions of common size, if all aligned ratios are units above a fixed prime over 5, at least one reduced graph must be disconnected. Some mark must then have residue degree at least three at that prime. The order-35 example in §10 gives compatible local expansions whose graphs stay disconnected. Realizing them on a single curve remains open.

The [zero-counting research note](notes/zero-counting.md) derives the upper bound $24n$ for the number of distinct zeros across the two normalized factors of each square norm, where $n$ is the number of geometric marks per direction. **Open problems** include forcing a violation for at least one test from the remaining hypotheses and treating disconnected reductions at 5. The local calculation over $\mathbf F_{125}$ gives 24 normalized edgeless tuples, each with a vanishing three-term sum.

**Where a zero count must come from.** [One test is sharp in genus one](notes/zero-count-limits.md). The curve $(1+x+y)(x+y+xy)=2xy$ and its unramified covers satisfy one unit test over $\overline{\mathbf Q}$ with all six boundary directions, and attain the bound $24n$ with every zero shared between the factors. A proof of the strict inequality must couple at least two tests. For a single test the inequality is an instance of the function-field Vojta conjecture, with this curve in the exceptional set. The orbifold Chern numbers of the corresponding double cover are $c_1^2=c_2=24$, the borderline for Bogomolov's method. Weil reciprocity applied to the same divisors gives a new condition: the norm to $\mathbf Q$ of each aligned sum $\sum\lambda_tV_t$ is a rational square when the two factors share no zero of odd order. It is vacuous for the order-35 example.

**Disconnected reductions at 5.** [Enumeration over $\mathbf F_{5^f}$](notes/disconnected-reductions.md) for $f\le6$ finds edgeless unit rows with no aligned cancellation from $f=4$ on: 416 per row at $f=4$ and 1,000,752 at $f=6$. Local arguments therefore cannot settle the edgeless case. Without connectivity, a genus-one active vertex whose attachment multiplicities are all divisible by 5 meets at most eight of the sixteen directions. Aligned cancellations give pointwise conditions whose coefficients move with the data. For the degree-three data over $\mathbf F_{125}$, no combination of them yields a quadratic differential regular at all three conjugate points. Among split primes below 1500, a degree-one place with four unit ratios is impossible for $p\in\{5,13,17,41,89,233\}$ and forces a connected reduced graph for $p=97$. The edgeless case remains open.

[TeX source](notes/boundary-ties.tex) · [Verification and limitations](audits/boundary-ties.md) · [Boundary checks](code/check_boundary_ties.py) · [Zero counts and finite fields](code/check_zero_counting.py) · [Single-test limits](notes/zero-count-limits.md) · [Disconnected reductions](notes/disconnected-reductions.md) · [Independent review](audits/boundary-ties.md#independent-review-and-priority-check)

### Four Gaussian signs and repeated primes

The [fourfold calculation](notes/fourfold.md) keeps the product of the four normalized Gaussian valuations at each center prime. Let $t$ be the absolute logarithmically weighted mean of these products. At every height,

$$
 \frac{\Lambda+19D+(17/21)J}{H}\ge
 \max\left\{\frac{64}{21}+\frac t3,\frac{124+17t}{41},\frac{11+3t}{4}\right\}.
$$

* **Separate local contributions.** Resolving each progression gives 16 Galois orbits of nodes on an axis and eight on a diagonal. The common divisor of the steps contributes at 256 signed smooth points. The joint inequality also contains the six pair moments, the fourfold moment and, in its elliptic version, all eight marks. It holds to arbitrary tolerance above a cutoff and off a fixed proper equation.
* **Near equality.** With both sharp height inputs and the same qualifications, approaching the radical exponent $64/21$ requires at least 200 distinct primes whose squares divide $uv(u+v)(u-v)$. At least 142 distinct primes must divide $\gcd(u,v)$, and at least 21 simple center primes must divide a step. These counts do not apply to arbitrary grids.
* **At most five prime divisors of the center root.** With just the sharp four-term input, four ordinary sign classes of the same parity must each carry a quarter of the logarithmic center, up to the tolerance. With exactly four primes the sign rows form a Hadamard matrix. The proof also gives an every-height alternative involving computable quantities.
* **Mixed elliptic rank.** Without either sharp estimate, the eight interpolated sign classes each have asymptotic weight $1/8$ off the geometric exceptions. The tests still allow a fully balanced, independent grid at the level of the inequalities.

[Audit and source comparisons](audits/fourfold.md) · [Exact checks](code/check_fourfold.py)

### A Gaussian radical test

The [working note](notes/gaussian-spacing.pdf) ([source](notes/gaussian-spacing.tex)) combines the outer two points on $y^2=x^3-x$ using complex multiplication. Write $\xi=x(P_1+[\mathrm i]P_{-1})^2$ and $K=\mathbf Q(\mathrm i)$. Let $R_K$ count the primes where $\xi$ or $1-\xi$ fails to be a unit, weighted by half the logarithm of their norms.

* **Mixed rank, every height.** A rank-two directional triple forces $h(\xi)\ge (32/31)(R_K(\xi)+(9/8)\log 2)$ and $h(\xi)\ge4H$. This implication uses no $abc$ estimate and removes no exceptional curve. In particular the coefficient magnitudes $(1,1,4)$ and $(3,4,5)$ are excluded in every order by separate local arguments.
* **With number-field $abc$.** Over this one fixed field, the qualitative estimate suffices for mixed finiteness. The [all-degrees estimate](https://github.com/lsernau/abc-lean/blob/6b1a33c1a329/src/Theorems/AbcNumberField.lean) at $n=31$ gives $\log e<2^{2^{462}}$. This upper bound leaves a very large interval above the existing search.
* **Phase rank three.** Under the same qualitative input, use (12) in the working note with the Gaussian section formula. For each axis $r=u,v$, let $c_r=\sqrt{\gcd(e^2,r)}$ and $d_r$ be the squarefree part of $r$. Then $d_r\ge e^{1-\epsilon}c_r^2$ and $c_r\le e^{1/4+\epsilon}$ above a cutoff and outside a fixed exceptional equation, both depending on $\epsilon>0$. The argument still allows two large axial squarefree parts. It does not bound both diagonal squarefree parts or decide existence.

## Effective enumeration

**[Unrestricted search](notes/edge-sieve.md) gives $e>2\cdot10^{15}$.** Generating the two edge offsets determines all four corners. No candidate survived all 32 prime tests. The exact count of 1,574,860,884,387,649 candidate pairs agrees with a separate calculation. Five smaller tests also gave identical survivor lists using integer arithmetic on the CPU. [Source and checks](code/edge_sieve/)

**[Four coprime opposite pairs](notes/coprime-projection.md) force the center root to satisfy $e>10^{22}$.** Projecting away two Gaussian factors gives a stronger lower bound on the remaining factors, independent of the sizes of the two removed. The 64 parts of the computation agree with an independent count of 18,294,633,534 factor tuples. Primitivity alone only requires a common gcd of one across the entire grid.

**[Constructing equations from local expansions](notes/determinant-search.md).** We propose an algorithm listing all solutions with $e\le B$ in $O(B^{37/100})$ bit operations. It uses the eight progression gcds and a way to change primes while keeping track of the exceptional curves. This improves the asymptotic exponent for bounded search. The lattice sizes rule out using this version for the actual numerical range.

**[A simpler sublinear search in the center bound](notes/two-factor-search.md).** We give a deterministic procedure listing all primitive solutions with center root at most $B$ in $B^{9/10}$ times a power of $\log B$ bit operations. If the roots in each opposite pair are coprime, the exponent is $3/4$. Two unknown circle variables leave at most eight isolated possibilities per tuple of known factors. The SageMath reference code tests this reduction at small bounds.

**A numerical upper bound.** For the largest root $M$ in a primitive solution we propose $M\lt T_{10}(10^{17})$, where $T_i$ iterates $x\mapsto 2^x$ exactly $i$ times. A separate route using an additional announced statement gives six levels. Both are far above the range reached by exhaustive search. [Argument and assumptions](notes/tower-bound.md) · [PDF](notes/tower-bound.pdf)

The [exceptional-equations paper](paper/) gives a separate procedure that terminates in principle. One way to reach a practical decision is to find a low-degree equation proved to vanish on all rational root points and nonzero in the coordinate ring. Passing the [algebraic tests](notes/effective-enumeration.md#reproduction) alone cannot certify this.

1. **Produce a certified equation.** The [surface request](code/MagicRequest.lean) records the input data for the effective Vojta approach. The proof search has not been run. A direct argument producing an equation would also be useful.
2. **Reduce and test it.** Separate the root signs, remove the forced axis factors and pass to the two invariants. A nonzero constant relation would exclude every distinct grid.
3. **Resolve any remaining curves and points.** Lift plane curves to the root surface before applying the genus classification. Check singular points and omitted loci separately. A finite list settles nonexistence only if it is empty.

[Proof and computational scope](notes/effective-enumeration.md) · [Audit of the paper](audits/exceptional-equations.md) · [Earlier conditional height bound](notes/conditional-height.md)

## Rational points and the general conjectures

**The degree of a curve is bounded in terms of its genus.** Let $g$ be the geometric genus of a curve on the surface of roots whose generic entries are distinct and nonzero. Using Carlson’s differentials, we obtain $n\le4968(2g-2)$ for the degree $n$ of its projection to a general line in the plane of entries. This gives a uniform margin in the Riemann–Hurwitz calculation on exceptional curves. [Proposed proof and determinant check](notes/genus-degree.md)

**Infinitely many admissible slopes have exactly 256 rational points, unconditionally.** Among reduced slopes $0<u<v\le B$, the number excluded is $\gg B^2/(\log B)^4$ at every center height. The additive relations give a rank-zero elliptic quotient on two explicit families. For example, one takes $u=p$, $v=12q$ and requires $p,q,12q-p,12q+p$ to be primes in the specified congruence classes. Green and Tao's theorem on linear equations in primes supplies the count. [Isogeny descent and quantitative theorem](notes/prime-slope-families.md) · [A disjoint family with both coefficients odd](notes/odd-prime-pattern.md)

**One square would force at least 768 rational points on its fixed-slope curve.** Every such genus-321 curve has 256 known points at zero. A nonzero solution adds 512 points by signs and reflection. The symmetries among the Jacobian factors also put quadratic Chabauty within reach at ranks above the genus. The announced higher-level Chabauty–Kim dimension inequality, if correct, gives a finite local set at each slope. A uniform upper bound of 767 on that set would prove nonexistence. [Exact count, rank criterion and limits of genus-only uniformity](notes/nonabelian-slope-descent.md)

**Under the classical Chabauty rank condition the count is either 256 or 768.** An annihilating differential on any deficient genus-three factor determines at most one positive scale. The test works at both 2 and 3. Coefficients from different factors must give the same squared scale, which provides an additional exclusion test. [One-scale theorem and coefficient tests](notes/one-scale-chabauty.md)

A separate $3$-adic argument uses the difference $v-u$ to construct a rational point on a genus-two quotient. It gives **exactly 256 rational points on each of 112 slopes** in a computed conic family. The largest denominator in those 112 certificates is 15,108. [Diagonal identity, proof and rank certificates](notes/ternary-scale.md)

**The slopes $299:489$ and $1499:2289$ are excluded at every height.** In each case a genus-two quotient has Jacobian of rank exactly one. A $2$-adic integral shows that a known rational point on the quotient accounts for the only possible value of the squared scale in the relevant disk. Its valuation rules out every magic square. The argument applies to an explicit conic family whenever this Jacobian has rank one. [The 2-adic criterion and exact rank checks](notes/two-adic-scale.md)

The nine linear forms defining the entries give a second application. Their even orders at primes make primitive squares Darmon points on a surface with big orbifold canonical divisor. Truncated Vojta and Carlson's curve classification imply finiteness over $\mathbf Q$. Over varying totally real fields of degree at most eight we obtain a Zariski-dense set of positive nondegenerate squares. [Nine-line orbifold and bounded-degree construction](notes/orbifold-and-bounded-degree.md)

BSD gives a simultaneous nonvanishing target for the elliptic and genus-two quotients at a given slope. Exact examples show why checking only the ranks of the two steps and their sum and difference leaves a common-center condition. [BSD and the two steps](notes/bsd-and-the-two-steps.md)

## Counting possible solutions

**[No curve of degree at most ten through a distinct square](notes/short-curves.md).** This holds for geometrically integral curves defined over $\mathbf Q$ on the surface of roots. The proof uses the poles of four functions and the real unit circle. It does not use a low-genus classification. In particular it removes the need for the quartic classification in the earlier determinant count.

**[A diagonal test excludes a proportion tending to one of locally soluble edge ratios](notes/edge-density.md).** For the opposite-parity representative with both coordinates at most $B$, at most $B^2(\log B)^{-3+\sqrt6+o(1)}$ survive a linear system over $\mathbf F_2$ and the norm condition. This leaves a set of density zero among the locally soluble ratios, which could still contain exceptions. The [local classification and Gaussian argument](notes/edge-local-global.md) give an infinite family of failures of the Hasse principle for the genus-five and genus-49 curves, including the full system at $557:472$. A [second descent](notes/diagonal-tangent.md) leaves seven of the 84 locally soluble full ratios of nonsquare norm in the box through 1,000. A [quartic sign from seven entries](notes/diagonal-sign.md) reduces seven to five and extends one of Carlson's exclusions beyond his residue hypothesis.

* Averaged over positive squarefree step classes $d\le X$, the number of normalized completions per class tends to zero, even with both center and partner heights unrestricted. This follows from Smith's rank estimates, the rank-one obstruction and uniform Mordell–Lang. [Proof and the announced Goldfeld specialization](notes/heuristic-and-rank-statistics.md)
* The number of primitive squares with center root at most $B$ is $O(\sqrt B)$ by the determinant method. Either Carlson's exclusion of rational quartics or the degree-ten argument improves the bound to $O_\epsilon(B^{3/8+\epsilon})$. [Center-height proof](notes/center-height-determinant.md)
* At a good prime the four corner tests pass with conditional probability $1/16+O(p^{-1/2})$. For first conic-parameter denominator at most $H$, at most $O(H^2(\log H)^K)$ ordered axial pairs pass even the corner-product test, with unrestricted second denominator and an absolute $K$. [Local sign counts, larger sieve and genus-two descent](notes/local-independence-sieve.md)

## A polynomial irreducibility criterion

**[An infinite family through <i>a</i>=9240/48841 is excluded at every height](notes/rank-one-step-families.md).** For every admissible $a$ equal to $2310$ times a rational square, the degree-eight cover has precisely 64 rational points, all over $b=0$. Iterating $a\mapsto4a(1-a^2)/(1+a^2)^2$ gives infinitely many distinct examples starting at $9240/48841$. The proof applies Heard’s rank-one obstruction to the fixed congruent-number curve for the step.

At $a=240/289$ the exclusion and positive rank on all three original elliptic factors are unconditional. A [local descent criterion](notes/cover-step-examples.md) also determines all eight genus-seven rational points at this and three other steps. Infinitely many simultaneous positive-rank specializations have yet to be established. [Rank-jump calculation](notes/fixed-squareclass-rank-jumps.md)

**[A single quadratic gives an exact nonexistence target](notes/polynomial-obstruction.md).** Two independent rational parameters make the center and four axial entries squares. For the four remaining corners, primitive normalization gives a computable gcd condition under which their product is a square exactly when each corner is a square. The question becomes whether the resulting quadratic is irreducible at every admissible specialization passing that condition.

For every fixed axial step there are only finitely many rational axial partners passing the corner-product test. They lie on a genus-seven curve. A nonzero partner forces positive rank on all three elliptic factors and rank at least two on a genus-two factor. At $a=9240/48841$ the genus-seven Jacobian already has rank at least nine. As both parameters vary, the fraction of admissible pairs passing the product test tends to zero. [Finiteness, rank obstruction and density bound](notes/corner-product-fibers.md)

**[The step <i>a</i>=9240/48841 is excluded at every height](notes/cover-9240.md).** Descent at the primes 3, 5 and 7 shows that every rational point on the genus-seven curve lifts to its degree-eight cover. A rank-zero elliptic quotient of that cover leaves only $b=0$. There are eight rational points downstairs and 64 upstairs. The separate [Selmer calculation for the remaining elliptic factor](notes/step-9240-rank.md) gives Mordell–Weil rank one under the announced pointwise 2-converse. The step exclusion is unconditional.

The corner-product test also excludes [the entire normalized step <i>a</i>=24/25 by an elliptic curve](notes/polynomial-specialization.md) and [the step <i>a</i>=840/1369 by genus-two descent](notes/corner-product-genus-two.md). We also checked all 2,807,360,843 admissible pairs with both canonical conic-parameter denominators at most 1,100. The uniform irreducibility assertion remains open.

## Elliptic curves and 2-adic rank obstructions

**All 33,104 admissible reduced slopes $0<u<v\le330$ have exactly 256 rational points.** At each slope an elliptic quotient has rational rank zero or a six-entry genus-two quotient has Jacobian rank at most one. This excludes those slopes at every center size. At $237:317$ all 126 four-entry elliptic quotients have positive rank. An elliptic quotient of a six-entry curve gives the rank-zero obstruction there. [Verified extension through 330](notes/slope-bound-330.md) · [Proofs of the quotient tests](notes/uniform-rank.md)

The generic slope Jacobian has no constant abelian factor, even after finite base change. Beyond the verified range the genus-three quotient curves also have only the isomorphisms induced by identity and reflection on their branch labels, up to the hyperelliptic involution. [Frobenius certificate for the 219 factors](notes/no-constant-slope-factor.md) · [Branch-set symmetries and low-degree sections](notes/generic-octic-witnesses.md)

Of the 126 four-entry families, [only 22 can give rank zero for <i>v</i>&gt;16](notes/generic-slope-ranks.md). Four six-entry Jacobians have [generic rank exactly one](notes/generic-genus-two-ranks.md), but [all four simultaneously gain rank at infinitely many rational slopes](notes/simultaneous-rank-jumps.md). Whether suitable quotients cover every rational slope remains open.

A square on any fixed nondegenerate slope would produce [312 independent rational divisor classes](notes/slope-jacobian.md) on a Jacobian of dimension 321. The proof uses 2-adic logarithms of points forced by the same square. A separate [conditional height bound](notes/conditional-height.md) combines Alpöge’s announced special-set statement with Carlson’s curve classification to give a finite upper limit on the largest primitive root. Its size leaves the global existence question open.

## Sign directions

**[A lower bound for the center in the square-gcd case.](notes/square-gcd-sieve.md)** If all eight progression gcds are perfect squares, the center root exceeds $10^{36}$. This includes all eight gcds equal to one. Factoring two Gaussian integers reduces the calculation to a search in two dimensions. With [at least seven square gcds](notes/partial-square-gcd.md), the bound is $10^{26}$. The same note gives a pair of positive-rank tests for a curve and its twist by $-1$ without any gcd hypothesis.

**[The eight progressions force a positive quartic product.](notes/eight-progressions.md)** Let $C,D$ be the gcds of the two opposite root pairs at offsets $a+b,a-b$. Among primes occurring to odd exponent in $CD$, an even number have 2 as a quadratic but not a fourth-power residue. This resolves the sign left open by the four central progressions. Each center prime congruent to 5 modulo 8 also forces a quadratic nonresidue among the prime factors of the four outer gcds.

**[At least three sign directions of the same parity are necessary.](notes/balanced-directions.md)** Complete the exceptional coordinate of each Gaussian valuation row in both ways, identifying opposite sign vectors. If at most two directions of each parity occur, two products must be integers. A check modulo 16 rules out the remaining independent cases. This applies also in rank four. Four independent directions of a single parity are still possible in this test.

## Rank three

**[An arithmetic progression of phases](notes/angular-progression.md).** The relation $(U_c/U_a)^\alpha(U_d/U_a)^\beta=1$ forces two distinct primes to occur to exponent at least 97 in the center root. For coprime signed coefficients, their difference is divisible by 64 and every prime factor of $\alpha\beta(\alpha+\beta)/2$ is $\pm1\bmod8$. The proof also gives exact valuations of the phase differences without assuming any relation.

**[Rank three requires at least six prime factors in the center root](notes/rank-three-five-factors.md).** For distinct primes, we propose proofs excluding $e=p^3qr$ and $e=p^2q^2r$ altogether, and forcing rank four for $e=p^2qrs$. The stronger bound obtained by dividing each Gaussian valuation row by its gcd covers infinitely many larger center roots. The same phase calculation also excludes every $e=p^4qr$. [Three-prime cubic case](notes/p3qr.md) · [Two repeated primes](notes/p2q2r.md) · [Four prime divisors](notes/rank-three-p2qrs.md) · [Projected phase certificates](notes/projected-phases.md)

**[Intermediate-exponent result](notes/rank-three-intermediate.md).** We propose a proof excluding every center root $e=p^2qr$ for distinct primes. This was the three-prime input to the six-factor bound above. The [independent audit](audits/schwarz-p2qr.md) reduces 134 weighted patterns to 16. Laurent polynomial identities, local congruences and elliptic descent exclude all 16, even for disjoint composite groups with those same row directions.

**[A restriction for arbitrary exponents](notes/three-prime-small-intermediate.md).** For $e=p^kqr$ with three distinct primes, an intermediate Gaussian exponent of magnitude $m$ must satisfy $m>k/3$. The same proof treats powers of the other two primes when their rows contain only endpoint entries.

**[Uniform effective bound for one exceptional direction](notes/paired-wronskian.md).** Suppose all nonfull Gaussian rows coincide after normalization up to sign and the rank is three. Then the gcd of the roots of the exceptional opposite pair is less than $2^{300}$. A simultaneous approximation and Wronskian reduce all the possible weights to finitely many quartic equations, giving a double exponential bound for the center root. This bound still lies far beyond direct search.

* Every exceptional prime must occur to exponent at least 51 in $e$. For the [paired weights](notes/rank-three-one-direction.md) $M,M,N,N$ with $M<N$, the gap $g=N-M$ satisfies $101g\le N$ and $g^2<4N$. [Interval calculation with 537 Laurent polynomials](notes/paired-intervals.md)
* With [equal pairs of weights](notes/rank-three-pairs.md) there are only finitely many possibilities at each fixed ratio even if both heavy columns have exceptions. The uniform bound above needs a single exceptional column.
* [Zero-coefficient relations](notes/rank-three-zero.md) exclude infinite families by denominator parity and elliptic descent.
* [Local tests](notes/rank-three-local.md) handle unequal valuations and include a signed quartic obstruction independent of rank.

**[Proposed exclusion theorem](notes/rational-points.md).** A primitive magic square must have valuation rank four if every Gaussian exponent at $p^k\parallel e$ is $0$ or $\pm k$. In particular this holds for **every squarefree center root**. The [earlier reduction](notes/rank-three-finiteness.md) eliminates seven relation patterns and reduces the eighth to two curves. We now exclude all admissible lifts on both curves by 2-descent, a Mordell–Weil sieve and elliptic Chabauty. The proofs are unrefereed.

| Part of the argument | Scope |
|---|---|
| [Short multiplicative relations](notes/rank-three-characters.md) | Elliptic descent excludes the patterns 0111, 0112 and 1111 even with intermediate exponents. The digits give the sorted absolute coefficients of a primitive relation. |
| [Row classification and prime sieve](notes/rank-three-primes.md) | Enumerates 2,024 triples of directions, eliminates 1112 and most of 1123 under the row hypothesis, and derives a positive-density restriction on primes. |
| [Aligned groups of primes](notes/rank-three-blocks.md) | Eliminates the last placement of 1123, all of 1223 and the balanced-corner placements of 1234. The [last 1234 case](notes/rank-three-finiteness.md#the-last-placement-of-1234) falls by a separate denominator argument. |
| [Earlier restrictions on the 1122 curves](notes/rank-three-mixed.md) | An exact search gives $PQ>10^{11}$, where $PQ$ is the product of the prime powers with a zero exponent in one pair. It is independent of the size of the other prime factors. |
| [Geometry for general relations](notes/rank-three-geometry.md) | Includes intermediate exponents. Every fixed ratio of two proportional columns allows only finitely many squares. The corner ratio 2 to 1 and edge ratio 3 to 1 are impossible. |

**[Rational points on the two curves](notes/rational-points.md).** The genus-three curve has exactly four rational points. For the genus-two curve we have 14 points, a proof that they exhaust all cases needed for the theorem, and a [sieve and reconstruction proof](notes/genus-two-height.md) that any additional point must have $x$ of height greater than $2\cdot10^{15}$.

**Open cases.** A rank-three solution would require a prime power with an intermediate exponent $0<|n_{pj}|<k$. The first remaining lists of normalized widths sum to six, including $(3,2,1)$ and $(2,2,2)$ on three primes. Rank four remains a separate problem. The [rational-point record](notes/rational-points.md) distinguishes the complete genus-three computation from the more general question of enumerating every genus-two point.

## Three further routes toward nonexistence

**[Covers of the smooth locus.](notes/progression-covers.md)** Deleting just the 256 nodes gives a complex surface with fundamental group $(\mathbf Z/2\mathbf Z)^7$ by our calculation. The eight progression gcds determine the seven double-cover tests at a primitive square. Every smooth projective compactification of such a finite cover has irregularity zero. Further covers can be studied after deleting more of the boundary.

| Direction | What the current argument establishes | What remains |
|---|---|---|
| [Mixed-prime descent](notes/mixed-prime-descent.md) | For a fixed-label division removing a factor $P$ with at most two prime divisors, the smaller center root is at most $4P^5$. A stronger divisor test eliminates 15 such moves at every height. | A descent needs a move that always works. These exclusions constrain the move itself. |
| [Prime valuations](notes/valuation-rank.md) and [quartic characters](notes/quartic-reciprocity.md) | The Gaussian exponent matrix must have rank at least three. A separate argument excludes at least a constant times $Y/(\log Y)^{3/4}$ candidate center roots in $(Y/2,Y]$ for all sufficiently large $Y$. | Rank three and four allow many assignments. The counting estimate concerns a subfamily. |
| [Brauer–Manin obstructions](notes/brauer-manin.md) and [dyadic reconstruction](notes/dyadic-reconstruction.md) | We give a proposed proof of finiteness for the proper Brauer group modulo constants. On the open surface four explicit families of tests recover a rational square if one adelic point passes every level. | Every finite depth of these families admits local witnesses even with four fixed primes and one fixed 2-adic point. Their exponents can change with depth. |

**The shared open question.** Can a single finite matrix of Gaussian exponents of rank three or four satisfy the two exact offset relations with all nine entries distinct? The [height criterion](notes/dyadic-reconstruction.md#3-a-quantitative-stopping-rule) gives a sufficient precision for a given denominator. A uniform argument has to control how that denominator grows.

## Descent and transformations

Write the center as $e^2$. A descent must produce a new valid square with a smaller positive center root after the roots' common divisor is removed.

| Research note | Result and scope |
|---|---|
| [Gaussian descent](notes/gaussian-descent.md) | Removing a common prime layer from three maximal pairs breaks their signed linear relation. A separate argument excludes transformations with at most two rotation classes. |
| [Bounds from prime valuations](notes/prime-bounds.md) | If $p^k\parallel e$ and a corner offset has $p$-adic valuation $r>0$, then $`p^{k+2r}<2\sqrt2\,e`$. A first-difference variant applies to edge offsets. |
| [Simultaneous multiplication](notes/multiplication-obstruction.pdf) · [TeX](notes/multiplication-obstruction.tex) | Multiplication by the same integer of magnitude at least two on Robertson's three points fails even after rearrangement. |

The open step is to construct a smaller solution despite these restrictions, or prove that the necessary conditions are jointly inconsistent. Neither follows from a finiteness theorem alone.

## Parallel audits of the literature

Each audit identifies the paper version, checked statements, new deductions and limits of the verification.

| Study | Main finding |
|---|---|
| [Várilly-Alvarado's survey and Bruin–Thomas–Várilly-Alvarado](audits/varilly-alvarado.md) | The general estimate needs a hypothesis. A repair preserves the finiteness result and gives a bound for symmetric differentials vanishing on a hyperplane. |
| [Auel and Singer](audits/auel-singer.md) | A five-class certificate confirms the reported intersection-matrix problem. The rank-518 argument fails. The symmetry calculation survives. |
| [Carlson's two papers on curves](audits/carlson-curves.md) | Independent checks of regularity, resultants and Newton polygons. Both the original 544-slope calculation and a shorter 305-slope certificate passed. |
| [Carlson's edge-ratio paper](audits/carlson-edge-ratios.md) | A rounding correction to the density bound, a simplification of the local tests, and a construction of excluded ratios from any qualifying seed. |

[Lines through a valid square](notes/lines-through-solutions.md) combines the arrangement and parity arguments. Every such line lifts to curves of genus 49, 129 or 321. This rules out infinite generation along finitely many fixed lines, without assuming a complete classification of curves.

## Reproduce the checks

Run from the repository root with Python 3.10 or later, with assertions enabled. The scripts in the following block use only the standard library. The [intermediate-exponent certificates](notes/rank-three-intermediate.md#6-reproduction-and-limits) use Python, SageMath and PARI/GP. The [curve computations](notes/rational-points.md#reproduction) additionally use PARI/GP and SageMath, with C++17 and GMP for the height certificate.

~~~sh
python3 code/magic_vojta.py
python3 code/check_valuations.py
python3 -B code/check_boundary_ties.py
python3 -B code/check_zero_counting.py
python3 code/check_balanced_directions.py
python3 code/check_paired_intervals.py
python3 code/check_paired_wronskian.py
python3 code/check_multipliers.py
python3 code/check_mixed_descent.py
python3 code/check_rank.py
python3 code/check_rank_strata.py
python3 -B code/check_joint_radical.py
python3 -B code/check_fourfold.py
python3 -B code/check_block_factors.py
python3 -B code/check_block_example.py
python3 code/check_rank_characters.py
python3 code/check_rank_primes.py
python3 code/check_rank_blocks.py
python3 code/check_rank_finiteness.py
python3 code/check_rank_geometry.py
python3 code/search_rank_mixed.py 100000000000
python3 code/check_quartic.py
python3 code/check_brauer.py
python3 code/check_dyadic.py
python3 code/audit_btva.py
python3 code/audit_edge_ratios.py
~~~

The checks for the [single-test](notes/zero-count-limits.md#4-reproduction-and-next-steps) and [disconnected-reduction](notes/disconnected-reductions.md#reproduction) notes use SymPy, and the unit-row enumerator is written in C.

~~~sh
python3 -B code/audit_boundary_ties.py
python3 -B code/check_single_test.py
python3 -B code/check_disconnected.py
python3 -B code/check_weil_reciprocity.py
gcc -O3 -o unit_rows code/unit_rows.c && ./unit_rows 5 4
~~~

The enumeration check verifies the incidence data of the resolution. The valuation script checks 307 Gaussian pair/prime combinations and 2,100 local root configurations. The multiplier script checks the elliptic multiplication identity on 1,360 synthetic inputs. Other checks cover 355 candidate output centers, 31,104 combinations of exponent rows, quartic character tables and dyadic bounds, four Frobenius polynomials, and 63 levels of the finite-depth construction. No test uses or supplies a global solution. The written proofs give the general arguments.

The [matrix audit](audits/auel-singer.md#reproduction) uses NumPy and a hash-checked copy of the published matrix. The [curve audit](audits/carlson-curves.md#reproduction) uses NumPy, python-flint and a hash-checked tensor file. Both notes link to pinned upstream data and give commands. The [run record](audits/verification.md) summarizes what we executed.

## Background

- [John P. Robertson, *Magic Squares of Squares*](https://doi.org/10.1080/0025570X.1996.11996457), on the elliptic-curve reformulation.
- [Schwarz project, *Refined prime-power block balance*](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/block-balance.md), on Gaussian factorization and alignment. These are unrefereed research notes.
