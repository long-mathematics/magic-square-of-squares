# The 3 × 3 magic square of squares

Can nine **distinct positive integer squares** fill a 3 × 3 grid with the same sum in every row, column and main diagonal?

**Status · 8 December 2026.** Open. This repository records AI-assisted mathematical research, exact checks and attempts to disprove the existence of a solution. The notes have not been peer reviewed. An obstruction to a proposed transformation leaves the possible existence of an isolated square open.

## Three routes toward nonexistence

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
| [Bounds from prime valuations](notes/prime-bounds.md) | If $p^k\parallel e$ and a corner offset has $p$-adic valuation $r>0$, then $p^{k+2r}<2\sqrt2\,e$. A first-difference variant applies to edge offsets. |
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

Run from the repository root with Python 3.10 or later, with assertions enabled. The scripts below use only the standard library.

~~~sh
python3 code/check_valuations.py
python3 code/check_multipliers.py
python3 code/check_mixed_descent.py
python3 code/check_rank.py
python3 code/check_quartic.py
python3 code/check_brauer.py
python3 code/check_dyadic.py
python3 code/audit_btva.py
python3 code/audit_edge_ratios.py
~~~

The first checks 307 Gaussian pair/prime combinations and 2,100 local root configurations. The second checks the elliptic multiplication identity on 1,360 synthetic inputs. The five newer checks cover 355 candidate output centers, 31,104 combinations of exponent rows, quartic character tables and dyadic bounds, four Frobenius polynomials, and 63 levels of the finite-depth construction. No test uses or supplies a global solution. The written proofs give the general arguments.

The [matrix audit](audits/auel-singer.md#reproduction) uses NumPy and a hash-checked copy of the published matrix. The [curve audit](audits/carlson-curves.md#reproduction) uses NumPy, python-flint and a hash-checked tensor file. Both notes link to pinned upstream data and give commands. The [run record](audits/verification.md) summarizes what we executed.

## Background

- [John P. Robertson, *Magic Squares of Squares*](https://doi.org/10.1080/0025570X.1996.11996457), on the elliptic-curve reformulation.
- [Schwarz project, *Refined prime-power block balance*](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/block-balance.md), on Gaussian factorization and alignment. These are unrefereed research notes.
