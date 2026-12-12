# Audit of the exceptional-equations paper

**12 December 2026** · [Manuscript](../paper/exceptional-equations.pdf) · [Reproduction commands](../notes/effective-enumeration.md#reproduction)

This is a same-project, AI-assisted check. The review found no unresolved gap in the deductions from the stated hypotheses. The external preprints have not been independently verified in full. The paper declares partial human understanding covering the statements and results.

## Mathematical checks

| Point checked | Conclusion |
| --- | --- |
| Grid and root coordinates | All eight lines in the displayed order sum to three times the center. The affine coordinate ring is free over the coefficient plane by adjoining eight monic quadratic roots. Independence over the generic point follows from the eight different branch lines. |
| Sign separation | Each rational point on the unit-center chart has no vanishing root. The opposite entry would be 2. The 256 character projections therefore recover all coefficients on rational grids. |
| Repeated grids | Both axes give infinitely many rational points. Other collisions give steps in ratio $1,2,1/2$ up to signs, so they force at least five consecutive rational squares in arithmetic progression. This use of Fermat is specific to the rational argument. |
| Degree, both directions | Reducing by the monic quadrics cannot increase the degree when $a,b$ have cost two. The parity basis over $s,p$ respects this filtration. Substitution back into the roots gives the reverse inclusion. The empty invariant set gives least degree four. |
| Surface input | The 28 quartics have no base point away from the nodes by 36 pair tests. At each of eight triple patterns all three local parameters occur up to units. These are generators of the node ideal, including the scheme structure. The graph followed by Segre gives 252 coordinates. |
| Height comparison | The prescribed integer constant is available in positive dimension. The same globally generated presentation is used on both sides. The contact test is the constant 1. The logarithmic root discriminant is bounded separately, so no ineffective additive error is absorbed. |
| Descent to curves | Retain isolated points, singularities and geometric intersections before normalization. A smooth point lifts with its residue field unchanged. No such assertion is needed at singularities. Integral curves over the rationals with several geometric components are allowed by Theorem A. |
| Field restrictions | Test embeddings of the root field. A grid over an extension can have a zero off-center entry. Include the omitted patch complement. Infinitely many examples with zero center over some fixed fields were already proved by Auel and Singer. |

## Computational checks

Using SageMath 10.9, the [independent script](../code/check_exceptional_equations.py) compared two dimensions for eight synthetic sets and each degree from 0 through 24. One counts the kernel of direct evaluation in the coefficient plane, imposing the axes and summing over root-sign blocks. The other uses Proposition 2.2 and evaluation in the invariant plane. All 200 comparisons passed. The first nonzero degrees were **4, 8, 12, 12, 16, 16, 20, 8**. The last example uses two different orbits with the same value of $s$. Five iterates including the initial zero-center example and one example outside the input patch were also checked exactly.

The [input generator](../code/magic_vojta.py) passed the geometry incidence tests, reduction of all eight patch equations, synthetic cuts with residual points or curves, and reconstruction of the invariant polynomials. It rejected a test missing a forced axis. A candidate orbit of size eight passed the symmetry stage and failed the rational-square test as expected.

The generated declarations for $(r,H)=(1,1)$ and $(4,512)$ checked as `Input × ℤ` using Lean 4.34.1 and Mathlib revision `d13f23b723b8a846827a245b89c10fc7d3f11612`. The check used the definitions preceding the challenge theorems in [EffectiveVojta.lean](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/EffectiveVojta.lean), with the two generated declaration bodies appended and the second renamed. This does not prove `Problem.Encoded`, replay the solver proof, or supply an exceptional polynomial.

## Priority and reference checks

The search covered arXiv and Hexagon title and abstract records for both singular and plural forms of “magic square of squares”, broader searches for “magic square”, “Vojta” and “Bombieri-Lang”, [aiXiv's problem record](https://aixiv.online/problems/magic-square-of-squares-problem), public web results and relevant GitHub repositories. We found no earlier statement of the same filtered degree formula in the sources checked. The search cannot establish priority, particularly for very recent or unindexed work.

* [Bruin, Thomas and Várilly-Alvarado, Theorem 1.5](https://arxiv.org/abs/1912.08908v3) give algebraic quasi-hyperbolicity. [Auel and Singer, Lemma 1.1 and Propositions 3.3–3.4](https://arxiv.org/abs/2609.09351v1) give the canonical bundle calculation and the zero-center elliptic results. The paper uses no Picard-number estimate.
* [Carlson, Theorem 1.1 and Corollary 1.3](https://aixiv.online/abs/2612.02329v2) give the curve classification and the conditional qualitative conclusion. The attribution to Dzoba follows Carlson, who describes the original source as no longer public. See the [earlier computational audit](carlson-curves.md).
* The December 9 [special-set note](https://github.com/long-mathematics/magic-square-of-squares/blob/394149dbfddcf76944da6e158188568cc4f84f05/notes/conditional-height.md) already gives another conditional exhaustive search under the Alpöge announcement. The statement archive was checked against the digest in that note. The [varying-field note](https://github.com/long-mathematics/magic-square-of-squares/blob/394149dbfddcf76944da6e158188568cc4f84f05/notes/orbifold-and-bounded-degree.md) gives the stronger degree-eight construction.
* For [OpenAI's December 11 manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L252-L287), we checked Theorem A, the discussions of Theorems B and C, the challenge specification and the [solver statement](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/EffectiveVojta/SolverTheorems.lean#L386-L397). The effective conclusion uses the special geometry here. Theorem C alone would supply finiteness.
* The remaining references were checked against their bibliographic records and relevant statements, including the four-squares theorem, the two computational algebra references, Stacks Project tags 0BS6, 0E8S and 01OF, and Sutherland's Proposition 12.27. All 18 distinct external links in the PDF resolved on the audit date.

## Build record

The source at commit `94232c3` compiled locally with pdfLaTeX. The nine-page private Hexagon preview had the same extracted text and link list as the local build. The source SHA-256 is `6cffa239da78438f30f91d470d5f008c63f08687ebebb95a28563c58a4cb5b21`. The file in `paper/` is the local build, without a repository stamp.
