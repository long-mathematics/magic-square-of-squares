# Verification record

**Updated 12 December 2026.** The research notes contain the proofs and limitations. These checks target specific calculations and possible failure modes. They are not a formal verification of every paper.

## Arithmetic

| Program | Inputs and result |
|---|---|
| [Pair valuations](../code/check_valuations.py) | 307 pair/prime checks through center root 500. For 2,100 local six-cell tests at ten split primes, the second-difference norm had the predicted exact valuation and leading residue. |
| [Multiplication](../code/check_multipliers.py) | 80 progressions times 17 multipliers. All 1,360 rational computations passed for the three possible middle terms and the predicted valuation. |
| [Edge ratios](../code/audit_edge_ratios.py) | 484 forbidden residue classes reconstructed, 13 seed pairs verified, 155-digit primality certificate checked. Directed rounding and an elementary tail estimate reproduce the [intervals](carlson-edge-ratios.md). |
| [Surface counts](../code/audit_btva.py) | The local formulas agree through order 300. The script also verifies 256 nodes, the genus counts, all 69 joins of vertices and the stated Riemann–Roch bounds. |

The first two programs use local or synthetic configurations rather than a known magic square of nine distinct squares.

## Gaussian valuation checks added on 12 December

* The [sign-direction checker](../code/check_balanced_directions.py) finds 12 dependent sets and 11 with a zero constant among the 36 balanced sets. All 192 primitive residue pairs modulo 16 fail at least one required congruence in each of the 13 remaining sets. The [proof](../notes/balanced-directions.md) handles intermediate entries by convex combinations.
* The [paired-weight checker](../code/check_paired_intervals.py) verifies 537 multipliers, 6,840 leading coefficient tests and 287,850 small-denominator tests. The [proof](../notes/paired-intervals.md) explains the common-sign assumption and the interval coverage. The coefficients were found by lattice reduction. Neither the search nor a computer algebra system is needed to replay them.

These two checks used standard Python 3.14. They leave the general existence question open.

## Geometry

[Matrix check](auel-singer.md#reproduction). We obtained inertia $(63,455,686)$ on the posted matrix and $(1,423,780)$ after the conditional repair. Each triple counts positive, negative and zero eigenvalues. The code verifies exact column dependencies and signs of rational pivots. It makes no claim to have reconstructed every divisor from its defining equations.

[Curve check](carlson-curves.md#reproduction). The regularity inequalities, quartic first integral, line counts and independent modular resultant computation passed. The independent prime was 998244353. At slope $-2$ the two resultant degrees were 30164, the affine gcd degree was 24262, and the homogeneous gcd degree was 27184. These results agree with the separate reruns of the author's programs at two primes and slopes described in the audit.

For the Newton polygons, the short sweep uses 305 distinct slopes. Its four chart groups require 193, 234, 305 and 264 specializations respectively. The output records each completed slope, one line per slope, in deterministic order. The SHA-256 of this output with LF line endings is `4d6f515e035f23e35ee581129fcb5224a4f3c5e631a68cd5a91e65b4866de5c0`. An output digest checks run bookkeeping. The verification itself is in the exact coefficient and convex-hull comparisons.

We also completed the entire original 544-slope run with the independent code. All three minors passed at all prescribed charts. The slope order matched the first 544 entries in [the upstream list](https://github.com/drew2apps/magic-square-of-squares-lean/blob/e0b37ddd8f8e8353c0dac4898ad3455e600e99b5/experiments/curves_on_the_surface/genus1_classification/lines_1977.txt). The SHA-256 of that run's output is `a36de3aa1e6b30bf38c41e0316ce0873bf7c3d182a6cc248a2c55544d791e0a3`.

## Data and scope

The public matrix and tensor data are pinned and hash-checked by the programs before use. The audits link directly to source versions. No remote code is executed by the audit scripts. Python assertions must be enabled. Computations for the curve certificate used CPython 3.13, NumPy 2.5.5 and python-flint 0.9.0. The matrix check also ran with NumPy 2.3.5.

These results do not verify the asserted geometric Picard number of 426 in a separate preprint, the full Cassels–Tate and analytic density machinery, or any announcement of a proof of Bombieri–Lang. None of those statements is needed for the local descent obstructions or the result on lines through a solution.
