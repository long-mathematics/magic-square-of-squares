# The 3 × 3 magic square of squares

Can nine **distinct positive integer squares** fill a 3 × 3 grid with the same sum in every row, column and main diagonal?

**Status · 8 December 2026.** Open. This repository records AI-assisted mathematical research, exact checks and attempts to disprove the existence of a solution. The notes have not been peer reviewed. An obstruction to a proposed transformation leaves the possible existence of an isolated square open.

## Descent and transformations

Write the center as $e^2$. A descent must produce a new valid square with a smaller positive center root after the roots' common divisor is removed.

| Research note | Result and scope |
|---|---|
| [Gaussian descent](notes/gaussian-descent.md) | Removing a common prime layer from three maximal pairs breaks their signed linear relation. A separate argument excludes transformations with at most two rotation classes. |
| [Bounds from prime valuations](notes/prime-bounds.md) | If $p^k\parallel e$ divides a corner offset to order $r>0$, then $p^{k+2r}<2\sqrt2\,e$. A first-difference variant applies to edge offsets. |
| [Simultaneous multiplication](notes/multiplication-obstruction.pdf) · [TeX](notes/multiplication-obstruction.tex) | Multiplication by the same integer of magnitude at least two on Robertson's three points fails even after rearrangement. |

The open step is to construct a smaller solution despite these restrictions, or prove that the necessary conditions are jointly inconsistent. Neither follows from a finiteness theorem alone.

## Reproduce the checks

Run from the repository root with Python 3.10 or later, with assertions enabled. The two scripts use only the standard library.

~~~sh
python3 code/check_valuations.py
python3 code/check_multipliers.py
~~~

The first checks 307 Gaussian pair/prime combinations and 2,100 local root configurations. The second checks the elliptic multiplication identity on 1,360 synthetic inputs. No test uses or supplies a global solution. The written proofs give the general arguments.

## Background

- [John P. Robertson, *Magic Squares of Squares*](https://doi.org/10.1080/0025570X.1996.11996457), on the elliptic-curve reformulation.
- [Schwarz project, *Refined prime-power block balance*](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/block-balance.md), on Gaussian factorization and alignment. These are unrefereed research notes.
