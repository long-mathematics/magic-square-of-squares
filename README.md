# The 3 × 3 magic square of squares

Can nine **distinct positive integer squares** fill a 3 × 3 grid with the same sum in every row, column and main diagonal?

**Open as of 12 December 2026.** No example or proof of impossibility is known to us.

[Ongoing research](RESEARCH.md) · [Paper](paper/exceptional-equations.pdf) · [Verification record](audits/verification.md)

## Main results

[**Exceptional equations and effective enumeration for magic squares of squares**](paper/)<br>
Christopher D. Long · Submitted to Hexagon as `2612.01455v1` · [PDF](paper/exceptional-equations.pdf) · [TeX](paper/main.tex) · [Audit](audits/exceptional-equations.md)

**An exact degree criterion.** Normalize the center to one. Consider polynomials in the eight remaining roots that vanish at every rational point, including repeated grids, without vanishing identically on the surface. Such a polynomial of degree at most seven exists **if and only if no distinct square exists**. Theorem 1.1 gives the exact minimum degree in terms of two symmetry invariants.

**Conditional enumeration.** Assuming the [effective Vojta inequality](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) and [Carlson’s classification](https://aixiv.online/abs/2612.02329v2), a terminating algorithm lists all primitive integer solutions. Theorem 1.2 extends this to any given number field up to square scaling, with nonzero center. We have prepared the [first input and verification code](notes/effective-enumeration.md). We have no certified output equation or practical running-time bound.

## Further results

| Scope | Result |
| --- | --- |
| [Slopes through 330](notes/slope-bound-330.md) | All 33,104 admissible reduced slopes in this range are excluded at every center height. |
| [Infinite families](notes/prime-slope-families.md) | Prime patterns give infinitely many excluded slopes, with a quantitative lower bound. |
| [Counting primitive squares](notes/center-height-determinant.md) | The determinant method gives $O(\sqrt B)$ possibilities for center root at most $B$. |

The [research guide](RESEARCH.md) covers open cases, descent attempts, literature audits and reproduction commands. This work is AI-assisted and has not been peer reviewed.
