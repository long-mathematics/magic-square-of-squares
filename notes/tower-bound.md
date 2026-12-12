# An explicit height bound for magic squares of squares

**12 December 2026 · AI-generated working note for review** · [Proof (18 pages)](tower-bound.pdf) · [TeX source](tower-bound.tex) · [Numerical checks](../code/check_tower_estimates.py) · [Research guide](../RESEARCH.md)

Let $M$ be the largest of the nine positive roots in a primitive square with distinct entries, and $e$ the center root. Put $T_0(x)=x$ and $T_{i+1}(x)=2^{T_i(x)}$.

| Proposed upper bound | Inputs |
| --- | --- |
| $M\lt T_{10}(10^{17})$ | OpenAI’s arithmetic lemmas and Carlson’s geometric results, with our [degree–genus estimate](genus-degree.md) |
| $M\lt T_6(10^{17})$ | The three-variable arithmetic argument, Carlson’s classification and an additional [announced plane-curve inequality](https://alpo.ge/statements_only.tar.gz) |

The second route uses `MordellPlaneCurves.lean`, which contains a statement with a proof placeholder in the archive we checked. This is separate from the [earlier Ackermann estimate](conditional-height.md) using `BombieriLangHeights.lean`. Neither new argument depends on that estimate. Neither has been formally verified or refereed.

## How close is this to a decision?

[Ofer Tiber’s project](https://labs.ofertiber.com/magic-square/) reports excluding $e\le10^{15}$ by computation. We have not reproduced that search. Since $e\lt M\lt\sqrt2 e$, a sufficient upper bound would be $M\le10^{15}$, or one could work directly with $\log e\le15\log 10$. Both towers leave an enormous interval open. **Nonexistence remains unresolved.**

## Proof outline and audit

1. **Get an equation through a large point.** In the grid of entries $E+iA+jB$ at most three cells vanish modulo each odd prime. The largest two root valuations give at least the full logarithmic cost of the roots after subtracting one prime count. Choosing two small entries and the center as coordinates preserves a positive margin at the real place. The appendix adapts [OpenAI’s one-target construction](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L1344) to turn this margin into a relation. Its degree bound stays fixed as the allowed relative coefficient height decreases.
2. **Lift before projecting.** The exceptional relation can depend on the point. Adjoin the square roots of the eight cell ratios, choose a linear combination separating the generic sheets and take a plane equation. A discriminant test handles a singular fiber or conjugate components through the point. [Carlson’s Theorem 1.1](https://aixiv.online/abs/2612.02329v2) applies on the lifted curve. The six-level route can now apply the separate plane-curve estimate directly.
3. **Count the marked fibers for the ten-level route.** If a projection of degree $n$ has all its branch values among $m$ marks on the projective line, the number of distinct geometric points upstairs over those marks is
   $n(m-2)-(2g-2)$.
   The subtraction includes the full ramification degree $2g-2+2n$. We impose high vanishing orders on the normalization in both affine charts. This controls the radical of the marking polynomial with an explicit allowance for primes in the denominators.
4. **Keep the value large at infinity.** One poorly chosen projection can make the marking polynomial very small at the real point. A finite collection of projections from a very ample series covers the curve. A bounded identity in the integral closure supplies a quantitative lower bound at the point for at least one projection.
5. **Handle nonrational marks.** Factor the marking polynomial at a sufficiently large auxiliary prime. A second Bézout identity restores a common factor on jets after clearing denominators, so the argument also works when the marks do not split over the rationals. A binary relation with sufficiently small coefficients would contradict the rational root theorem.

The arithmetic inputs are [Theorem 3.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L1344), [Lemma 5.4](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L2795), the finite auxiliary lemmas in Sections 6–7 and the Witt substitution rules cited in the proof. This approach bypasses the general proof search for a uniform exceptional equation.

## Reproduction and limits of testing

From the repository root, run the following commands with Python 3.10 or later and a TeX installation with `latexmk`.

```sh
python3 code/check_tower_estimates.py
mkdir -p build
latexmk -pdf -halt-on-error -outdir=build notes/tower-bound.tex
```

The Python checks cover the small grid, numerical margins for the prime groups, sample Riemann–Hurwitz dimensions, the tail estimate and selected inequalities at the top of the towers. The argument in the PDF is needed for the symbolic inequalities, the geometry, the Witt identities and the arithmetic obstruction. The tests do not compute the towers or enumerate solutions.

The SHA-256 digest of the [statement archive](https://alpo.ge/statements_only.tar.gz) used here is `8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796`. This working note is separate from the [submitted paper](../paper/).
