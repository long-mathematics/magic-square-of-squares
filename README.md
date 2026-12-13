# The 3 × 3 magic square of squares

## Only finitely many primitive integer solutions

Using [OpenAI’s effective Vojta inequality](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) and [Carlson’s curve classification](https://aixiv.online/abs/2612.02329v2), **we prove that there are only finitely many primitive 3 × 3 magic squares of nine distinct positive integer squares**.

A square is primitive if its nine positive square roots have greatest common divisor one. Equivalently, there are only finitely many solutions up to common square scaling.

**Is the finite list empty?** This remains open. We have neither found a square nor proved nonexistence.

[Ongoing research](RESEARCH.md) · [Paper](paper/exceptional-equations.pdf) · [Verification record](audits/verification.md)

## Paper and main results

[**Exceptional equations and effective enumeration for magic squares of squares**](paper/)<br>
Christopher D. Long · [Hexagon 2612.01455v1](https://hexagonmath.org/2612.01455v1) · [PDF](paper/exceptional-equations.pdf) · [TeX](paper/main.tex) · [Audit](audits/exceptional-equations.md)

**Effective enumeration.** Carlson’s Corollary 1.3 already gives finiteness under a non-density hypothesis. Our Theorem 1.2 gives a terminating procedure to list every primitive integer solution. It also treats any given number field up to common square scaling, with nonzero center. We have prepared the [first input and verification code](notes/effective-enumeration.md). We have no certified output equation or practical running-time bound.

**Unconditional degree criterion.** Normalize the center to one. Consider polynomials in the eight remaining roots that vanish at every rational point, including repeated grids, without vanishing identically on the surface. Such a polynomial of degree at most seven exists **if and only if no distinct square exists**. Theorem 1.1 gives the exact minimum degree in terms of two symmetry invariants.

## Further results

| Scope | Result |
| --- | --- |
| [Unrestricted search](notes/edge-sieve.md) | The center root must exceed $2\cdot10^{15}$. A separate count checks the coverage of the computation. |
| [Explicit height estimates](notes/tower-bound.md) | A proposed bound for the largest root using ten iterated powers of two, still beyond feasible search. |
| [Slopes through 330](notes/slope-bound-330.md) | All 33,104 admissible reduced slopes in this range are excluded at every center height. |
| [Infinite families](notes/prime-slope-families.md) | Prime patterns give infinitely many excluded slopes, with a quantitative lower bound. |
| [Bounded enumeration](notes/determinant-search.md) | Theoretical search in $O(B^{37/100})$ bit operations for center root at most $B$. The constants are too large for practical searches. |

The [research guide](RESEARCH.md) covers open cases, descent attempts, literature audits and reproduction commands. This work is AI-assisted and has not been peer reviewed.
