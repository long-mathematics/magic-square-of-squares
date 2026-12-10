# Rank three requires at least six prime factors in the center root

**Proposed theorem · 8 December 2026 · AI-assisted, unrefereed.** Let $e^2$ be the center of a primitive magic square of nine distinct positive squares. If its Gaussian valuation matrix has rank three, then
```math
\Omega(e)\ge 6,
```
where $\Omega$ counts prime factors with multiplicity. In fact the bound holds even after dividing each valuation row by the common divisor of its entries.

## Proof with normalized rows

For $p^{k_p}\parallel e$ let $n_p$ be its row of four Gaussian exponents, and define
```math
g_p=\gcd_j |n_{pj}|,\qquad d_p=k_p/g_p,\qquad P_p=p^{g_p}.
```
At least three of the entries have magnitude $k_p$, so $g_p$ is positive and divides $k_p$. The integral row $n_p/g_p$ has maximum magnitude $d_p$ and gcd one. Its phase base is $(\pi_p/\bar\pi_p)^{2g_p}$ and $e=\prod_p P_p^{d_p}$. The original and divided matrices have the same rational rank. When $d_p=1$, the row has only endpoint entries, meaning zero or one of the signed extremes.

There must be at least three distinct primes for rank three. If every $d_p=1$, the [endpoint theorem](rational-points.md) excludes rank three. Up to permutation this leaves exactly four possible lists with $\sum_p d_p\le5$.

| List of $d_p$ | Proof for the corresponding prime-power bases |
|---|---|
| $(2,1,1)$ | The [weighted audit](../audits/schwarz-p2qr.md) reduces to 16 matrices. Its [single-prime-power transfer](p2q2r.md#reduction-when-at-most-one-repeated-prime-has-an-intermediate-entry) and the [grouped Laurent and angular exclusions](rank-three-intermediate.md) apply. |
| $(3,1,1)$ | The [weighted inequalities](p3qr.md) give ten matrices. In all 80 sign cases [eliminating a full phase](projected-phases.md) contradicts the nonempty support of another phase. |
| $(2,2,1)$ | Both width-two rows have an entry of magnitude one by the gcd condition. The [census, local inequalities and plane eliminations](p2q2r.md) exclude all 312 matrices. |
| $(2,1,1,1)$ | The [four-prime argument](rank-three-p2qrs.md#four-prime-powers-with-the-same-normalized-indices) treats all 446 matrices of rank three, including those with four distinct directions. |

Each height argument in the table uses bases that are powers of *single distinct primes*. When a divisor power divides a product of factors pairwise coprime at the underlying prime, its full power divides one factor. This is the reason the indicated prime-power transfers apply. The finite calculation for the third row includes the permitted single-prime powers in its bounded range.

Consequently
```math
\boxed{\displaystyle\sum_{p\mid e}\frac{k_p}{\gcd_j|n_{pj}|}\ge6}.
```
Since $d_p\le k_p$, the claimed ordinary bound follows. The two three-prime shapes $p^3qr$ and $p^2q^2r$ are excluded altogether, as their matrices have at most three rows and [ranks below three are impossible](valuation-rank.md). The four-prime shape $p^2qrs$ requires rank four. All these statements hold at arbitrary height.

For example, in $e=p^6q^5r^7$, an exceptional $p$ entry of magnitude two or four gives $d_p=3$. If the other two rows have only endpoint entries, $d_q=d_r=1$. The $(3,1,1)$ exclusion applies although $\Omega(e)=18$.

## The remaining cases at equality

If the sum of the divided widths is exactly six, the additional [width-four projection](projected-phases.md#the-next-three-prime-shape) rules out $(4,1,1)$ at every height. The remaining lists to consider have the following forms. This is a list of necessary candidates.

| Number of distinct center primes | Widths |
|---:|---|
| 3 | $(3,2,1)$, $(2,2,2)$ |
| 4 | $(3,1,1,1)$, $(2,2,1,1)$ |
| 5 | $(2,1,1,1,1)$ |

Six distinct primes would give only endpoint rows. Moreover, in each displayed case **at least two nonfull row directions** are necessary, with directions considered up to sign after division by the row maximum. Indeed, for a single nonfull direction the [paired-weight theorem](rank-three-one-direction.md) gives coprime weights $N>M>0$ with $N\ge23$, and fractional exceptional magnitude $(2M-N)/N$. Its reduced denominator, which equals $d_p$ at such a prime, is $N/\gcd(N,2)\ge12$. The full rows must span two dimensions, so in this one-direction case the total of the divided widths is at least 14.

A [uniform interval argument](three-prime-small-intermediate.md) gives an additional restriction for three prime divisors at arbitrary width. If one prime carries a genuinely intermediate entry of magnitude $m$ at exponent $k$ and both other rows have endpoint entries, then $m/k>1/3$.

## Counting the directions when all kernel coefficients are nonzero

There is a separate finite bound on the number of *distinct* directions for any fixed full-support kernel vector $h$ in rank three. If $E$ distinct directions have a nonfull row and $F$ distinct directions have a full row, both counted up to sign, then
```math
E+2F\le6.
```

To prove this, change column signs to make every coefficient of $h$ positive. Divide a row by its maximum so that it lies in the cube $[-1,1]^4$. A nonfull row lies in the interior of one edge, since three coordinates are extreme. A full row is a vertex. Consider the 24 paths from $(-1,-1,-1,-1)$ to $(1,1,1,1)$ that switch the four signs in some order. The linear form $h\cdot x$ increases strictly along each path, so the path meets the kernel hyperplane exactly once.

An interior point on an edge from a vertex with $j$ positive signs lies on $j!(3-j)!\ge2$ paths. A vertex with $j$ positive signs lies on $j!(4-j)!\ge4$ paths. Distinct points on the hyperplane use disjoint sets of paths. Count each selected point and its antipode to get $4E+8F\le24$. Thus when the kernel has full support all center primes can be collected into at most six groups with proportional valuation rows, regardless of the size of the center. The height comparisons used above may still require individual primes. A zero kernel coefficient is outside this counting argument because the form can be constant on an edge.

One further restriction follows when a kernel coefficient is at least the sum of the other three magnitudes. All nonfull rows then have their exception in the column of that coefficient. Indeed, if that entry were extreme while another were strictly smaller, the other three terms could not cancel it. If the largest magnitude is strictly greater than the sum of the other three, all four eligible directions come from edges varying that coordinate. If equality holds, the two edges at the extreme sign assignments meet the hyperplane at antipodal vertices, leaving three nonfull directions and one full direction.

## Verification

From the repository root, run the following commands with Python assertions enabled. The first four use ordinary Python. The last three use SageMath-enabled Python.

~~~sh
python3 code/audit_schwarz_p2qr.py
python3 code/check_p3qr.py
python3 code/check_p2q2r.py
python3 code/check_small_intermediate.py
sage -python code/check_projected_phases.py
sage -python code/check_p2q2r_laurent.py
sage -python code/check_rank_p2qrs.py
~~~

The notes linked in the table document earlier elliptic descent and curve computations used as dependencies. The new calculations use exact integer, finite-field and rational polynomial arithmetic.
