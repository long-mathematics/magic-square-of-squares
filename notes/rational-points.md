# The two remaining curves and the rank-three exclusion

**8 December 2026 · AI-assisted research, not peer reviewed.** The two curves arise from [the last mixed placements of 1122](rank-three-characters.md#what-happens-for-mixed-placements). Their rational-point problems are different from the question of which points can lift to magic squares.

## Theorem for the magic-square problem

Suppose a primitive magic square of nine distinct positive squares has center $e^2$. If for every $p^k\parallel e$ all four [Gaussian exponents](valuation-rank.md) lie in $`\{-k,0,k\}`$, then **the Gaussian valuation matrix has rank four**.

In particular a squarefree center root requires at least four distinct prime divisors, and the valuation columns must be independent. For a general center, any rank-three example must have an intermediate exponent $0<|n_{pj}|<k$ for some $k\ge2$. We have no proof excluding those examples or rank four.

**Proof.** Lower ranks are [excluded separately](valuation-rank.md). For rank three under the stated hypothesis, the [eight-type reduction](rank-three-finiteness.md) leaves only the following two possibilities.

* The positive sign requires a rational point of $C_2$ below with $x$ a 2-adic unit different from $\pm1$. The real parts of the normalized phases are odd and the imaginary parts are divisible by eight, so their signed product again has odd real part. A value $\pm1$ forces the sine of the combined angle to vanish and identifies the two absolute offsets. The [unit-class proof](genus-two-unit.md) leaves only $\pm1$.
* The negative sign requires a rational point of $C_3$ below with $x=(u^2-1)/(u^2+1)$ different from $\pm1$. All rational points have $u=0$ or $\infty$. Thus this sign fails too.

This proves the assertion. The argument does not assume a conjectural rational-point bound or any recent announced breakthrough. It does not require a complete list of the points on $C_2$ outside the unit classes.

## Genus three, complete

$$
C_3:\quad w^2=u^8-16u^6+126u^4+80u^2+1.
$$

Its rational points on the smooth projective model are $(0,1),(0,-1),\infty_+,\infty_-$. The two points at infinity are distinguished by $w/u^4=\pm1$ in the reciprocal chart. We give two proofs.

1. [Jacobian descent, the Mordell–Weil sieve and Chabauty–Coleman](genus-three.md) on the genus-two quotient. Its Jacobian has rank one. At 23 only two residue discs remain, and a differential annihilating the Mordell–Weil group has no zero in either disc.
2. [An Eisenstein integer cover](genus-three-covers.md) followed by 2-descent on a quadratic twist. This proof has a standalone standard-library checker.

## Genus two

$$
C_2:\quad v^2=(8x^3-12x^2+4x-1)(16x^3-12x^2-4x-1).
$$

The Jacobian has [rank three](genus-two-descent.md), so the classical rank-below-genus criterion does not apply to $C_2$ directly. We use $t=1-2x$ and [five squareclasses over a second cubic field](genus-two-second-field.md). The equation becomes $v^2=(t^3-t+1)(2t^3-3t^2-2t+4)$. There are no rational points at infinity since the original leading coefficient is 128.

The following 14 points are known. The [joint sieve and rational reconstruction](genus-two-height.md) prove completeness for $x$ of naive height at most $2\cdot10^{15}$. Only the first two rows are needed for the exclusion theorem, and [elliptic Chabauty over the first cubic field](genus-two-unit.md) proves that those two rows exhaust the 2-adic unit class of $x$.

| $x$ | $v$ | $t$ |
|---:|---:|---:|
| $-1$ | $\pm25$ | $3$ |
| $1$ | $\pm1$ | $-1$ |
| $0$ | $\pm1$ | $1$ |
| $-2$ | $\pm143$ | $5$ |
| $1/2$ | $\pm2$ | $0$ |
| $3/2$ | $\pm10$ | $-2$ |
| $1/4$ | $\pm5/4$ | $1/2$ |

The first four rows exhaust **all points with $x$ integral at two**, equivalently all odd $t$. The fifth exhausts the separate class $t\equiv0\pmod{16}$. For $t\equiv1\pmod4$ the [rank-two elliptic cover](genus-two-one.md) gives $t=1,5$. For $t\equiv0\pmod{16}$ the [rank-one cover](genus-two-zero.md) gives $t=0$.

The [simultaneous Mordell–Weil sieve](genus-two-joint-sieve.md) reduces the two unresolved classes to $t\equiv-2\pmod{16}$ and $2t\equiv1\pmod{16}$. The last two rows exhibit points in them. Any additional point must have $x$ of height **greater than two quadrillion**. A [bounded search](../code/curve_search.gp) through naive height $10^6$ in $x$ (the maximum of the absolute numerator and the positive denominator in lowest terms) finds exactly the 14 points displayed. It also checks the genus-three curve in $u$ and its quotient in $u^2$ to the same height. Search alone gives no upper bound on heights.

Combining the cubic fields gives [elliptic covers over a degree-nine field](genus-two-mixed.md). The [full 2-descent](genus-two-full.md) bounds their ranks by six at $t_0=-2$ and five at $t_0=1/2$. Both bounds are below nine. In both cases localization at two has a kernel on the candidate space, so a further argument is needed to determine the global logarithm space.

## Reproduction

Run from the repository root with PARI/GP, Python 3 and a SageMath-enabled interpreter for the last command. Check the GP output for errors as well as the printed success messages.

~~~sh
gp -fq code/genus_two_descent.gp
gp -fq code/genus_two_unit.gp
python3 code/genus_three_covers.py
gp -fq -s 128M code/genus_two_one.gp
gp -fq code/genus_two_zero.gp
gp -fq -s 128M code/genus_two_mixed.gp
gp -fq -s 256M code/genus_two_full.gp
gp -fq -s 128M code/genus_two_joint_sieve.gp
gp -fq code/curve_search.gp
python code/genus_three.py
~~~

The [height certificate](genus-two-height.md#3-reproduction) additionally uses a C++17 compiler and GMP. The checkers verify arithmetic used in the proofs. The rank bounds, lifting arguments and implications for the original problem also require the mathematical arguments linked above.
