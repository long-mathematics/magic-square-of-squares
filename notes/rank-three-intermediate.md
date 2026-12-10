# Intermediate Gaussian exponents and the center root p²qr

**8 December 2026 · Proposed proof, AI-assisted and unrefereed.** The case of arbitrary intermediate exponents remains open. The arguments here give a center exclusion with no height cutoff and several restrictions that apply to arbitrarily many prime factors.

## Results

**Theorem 1.** A primitive magic square of nine distinct positive squares cannot have center $e^2$ with
```math
e=p^2qr
```
for distinct primes $p,q,r$. In particular **a rank-three example must have at least five prime factors of $e$ counted with multiplicity**. Indeed the [rank bound](valuation-rank.md) requires at least three distinct primes. The [endpoint theorem](rational-points.md) rules out squarefree $e$ in rank three. For at most four factors with multiplicity the sole remaining case is the displayed one.

**Theorem 2.** Each of the 16 matrices in the table below is impossible even with the three individual primes replaced by three nonempty disjoint groups. More precisely, take pairwise coprime integers $P,Q,R>1$ supported on split primes and put $e=P^2QR$. Each prime of $P$ must carry the displayed first row multiplied by its exponent in $P$, and similarly for the other groups. Independent row and column signs and the physical exchanges described below are allowed. This extension applies to the **16 matrices themselves**. The reduction from 134 to 16 uses individual primes.

**Other exclusions.** Combining the [two-pair curve argument](rank-three-pairs.md) with [denominator estimates](rank-three-gap-extension.md) and a [finite calculation](rank-three-one-direction.md) shows that if the relation magnitudes are $M,M,N,N$ with $M<N$ and all nonextreme entries are confined to one column, then $N/M<6/5$ and $N\ge23$. The [zero-coefficient argument](rank-three-zero.md) excludes infinite families with magnitudes $0,a,a,c$. The [local tests](rank-three-local.md) constrain arbitrary relations and include a separate signed quartic obstruction even without the rank hypothesis.

## 1. Reduction to the table

Use the [Gaussian exponent matrix](gaussian-descent.md#2-the-gaussian-encoding) with columns in the order $a,b,c=a+b,d=a-b$. At least three entries in each row are extreme. If $e=p^2qr$, rank four is impossible. The endpoint theorem therefore forces a single entry of magnitude one in the $p$ row. All entries in the other rows are zero or extreme.

[Schwarz's weighted classification](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/prime-support/three-block-p2qr.md) gives 134 candidate matrices up to symmetry and eliminates 118. Our [audit and independent derivation](../audits/schwarz-p2qr.md) reproduce the same 16 survivors. In particular the reduction does not need exact valuation at a balanced exception. The [independent checker](../code/audit_schwarz_p2qr.py) regenerates the classes and verifies the inequalities by exact rational arithmetic.

The indices below are zero-based in the order of the surviving rows of the [pinned table](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/coupled-p2qr-scan/class_table.h). First row C means $(-1,-2,-2,-2)$ and E means $(-2,-2,-1,-2)$. The symbols in the next two columns are the literal entries $0,\pm1$. The weights are the absolute primitive kernel coefficients **in column order**, not sorted.

| Index | First | Second | Third | Weights | Exclusion |
|---:|:---:|:---:|:---:|---|---|
| 0 | C | `--++` | `-+-+` | 4,3,3,4 | Laurent and [mixed pairs](rank-three-pairs.md#6-the-mixed-34-ratio-with-one-exceptional-column) |
| 1 | C | `-+-+` | `-++-` | 4,4,3,3 | [Cubic descent](rank-three-pairs.md#5-excluding-the-reverse-aligned-ratio) |
| 2 | E | `0--+` | `-+0+` | 2,5,8,3 | Laurent |
| 3 | E | `0--+` | `-+-0` | 7,1,6,5 | Laurent |
| 4 | E | `0-++` | `-+0+` | 2,3,8,5 | Laurent |
| 5 | E | `0-++` | `-++0` | 5,1,6,7 | Laurent |
| 6 | E | `--++` | `-+0-` | 2,1,4,3 | Laurent |
| 7 | E | `--++` | `-+-0` | 3,5,8,6 | Laurent |
| 8 | E | `--++` | `-+-+` | 3,4,4,3 | Laurent and mixed pairs |
| 9 | E | `-+0-` | `-+0+` | 1,1,4,0 | [Fermat obstruction](rank-three-zero.md#3-even-c-including-the-pattern-0114) |
| 10 | E | `-+-0` | `-++0` | 1,1,0,2 | [Doubled coefficient](rank-three-characters.md#a-doubled-coefficient) |
| 11 | E | `-+-+` | `0--+` | 6,3,8,5 | Laurent |
| 12 | E | `-+-+` | `0-++` | 6,5,8,3 | Laurent |
| 13 | E | `-+-+` | `--0+` | 3,2,4,1 | Laurent |
| 14 | E | `-+-+` | `-+0-` | 3,1,4,2 | Laurent |
| 15 | E | `-+-+` | `-++-` | 3,3,4,4 | [Elliptic obstruction](rank-three-pairs.md#4-excluding-an-infinite-family-of-aligned-ratios) |

## 2. Three phases with disjoint supports

For each prime choose the Gaussian prime over it to align its row as in the table. Put
```math
X=\prod_{p\mid P}(\pi_p/\bar\pi_p)^{2v_p(P)}
```
and define $Y,Z$ similarly for $Q,R$. These are rational points on the unit circle, themselves squares on that circle. Each has nonzero valuations precisely above the primes in its own group. In particular no nonconstant monomial in them is a root of unity.

For column $j$ with exponent vector $(u_j,v_j,w_j)$ put $M_j=X^{u_j}Y^{v_j}Z^{w_j}$. The normalized offsets are $`s_j\mathop{\mathrm{Im}}\nolimits M_j`$ for signs $s_j$. This includes inversion of an individual column and the Gaussian units in its encoding. Exchanging corners negates one edge and exchanging edges can be realized by negating the second corner. Thus allowing arbitrary signs handles both exchanges. Negate all four signs together to arrange $s_a=1$. This leaves eight choices.

Write $[M]=M-M^{-1}$. The two magic equations are
```math
F=s_a[M_a]+s_b[M_b]-s_c[M_c]=0,\qquad
G=s_a[M_a]-s_b[M_b]-s_d[M_d]=0.
```
The proof uses these equations both locally and globally.

## 3. Finding additional Gaussian integers

Let $S$ be a Laurent polynomial over $\mathbb Z$ in $X,Y,Z$. For each variable separately, suppose $S$ has a representative modulo $(F,G)$ with no positive powers of that variable and another with no negative powers. All six representatives must have integer coefficients, but they need not be the same polynomial.

Then **$S(X,Y,Z)\in\mathbb Z[i]$**. At any Gaussian prime at most one of the three variables has a nonzero valuation. Use the representative whose powers of that variable have nonnegative valuation. Every summand is integral there. This proves integrality at all finite primes. It is the step that would fail for overlapping supports.

For example at index 2 with all signs positive, one certificate is
```math
S=(2Y^{-1}+Y)(X^{-1}-Z).
```
It vanishes at $(1,1,1)$ and is bounded by 6 on the unit torus. Integrality and the congruences below force $S=0$. But $2Y^{-1}+Y$ cannot vanish by absolute values, and $XZ=1$ contradicts disjoint support.

Here is the exact finite verification of the six representations in the general case. Use a symmetric exponent box of radii $(4,3,3)$, enlarged to $(5,4,4)$ for indices 0 and 8. Form the integer coefficient rows of all monomial translates of $F,G,F+G,F-G$ fitting in the box. For a chosen variable restrict the rows to its strictly positive exponents. Express that part of each $S$ as an integer combination of those restricted rows. Subtract the **unrestricted** combination to remove all positive powers. Repeat with the other sign and other variables. The [checker](../code/check_rank_intermediate.py) verifies both the matrix equality and denominator one for every rewrite.

For discovery, intersect the six rational row conditions, restrict to small monomial supports, take short integral combinations by lattice reduction and subtract the value at $(1,1,1)$. The [certificate file](../code/intermediate_certificates.json) supplies the resulting 184 polynomials. The check does not depend on the lattice search being exhaustive or optimal. Each term is stored as three exponents followed by its coefficient. A key such as `2_ppmm` records index 2 and signs $+,+,-,-$.

## 4. Bounding and sieving the integer values

For each supplied $S$, write $S(X,Y,Z)=a+ib$ and let $B$ be its coefficient one-norm. Then $a^2+b^2\le B^2$. Also
```math
32\mid a,\qquad 24\mid b.
```
Indeed for a Gaussian prime $u+iv$ of odd norm $p$, the real part of $(u+iv)^4/p^2$ is $1-8u^2v^2/p^2$, congruent to 1 modulo 32 since one coordinate is even. The imaginary part is divisible by 8. These properties persist under multiplication and inversion, and $S(1,1,1)=0$. At 3 the norm-one group has order four, so each of its squares is real. Thus $3\mid b$ as well.

For each auxiliary prime $7,11,19,23,31,43$ the three phases reduce into the squares of the norm-one group in $\mathbb F_{p^2}$. These primes are inert, so there is no collision with the denominators. Enumerate every triple in that subgroup satisfying $F=G=0$. Discard a candidate integer value of $S$ only when its reduction is absent from the corresponding list. Each polynomial can be tested independently, which can only enlarge the surviving set.

In the 96 sign cases for the 12 Laurent rows, every surviving value is zero except that for index 0 with signs $+,-,+,-$ or $+,+,-,+$ one polynomial also permits $-32$. We retain both alternatives. This gives 98 polynomial systems.

## 5. Elimination

For each value $c$ impose $S=c$ and its conjugate, obtained by inverting all three variables since $c$ is real. Clear Laurent denominators and add $rXYZ-1$ using a new variable $r$. Work over $\mathbb Q$. The following counts result.

| Consequence | Systems | Exact check |
|---|---:|---|
| $X^2=1$ | 69 | Zero remainder modulo a Gröbner basis |
| $(XZ)^2=1$ | 11 | Zero remainder modulo a Gröbner basis |
| Degree-eight equation in $X$ | 18 | Eliminate $Y,Z,r$ and check the resulting polynomial belongs to the ideal |

In the last row the checker computes the roots in $\mathbb Q(i)$ exactly. None has norm one and fourth power different from one. Thus all three outcomes contradict the nonempty disjoint supports. This proves every Laurent exclusion. The four separate angular arguments in the table cover the remaining indices, proving Theorem 2 and hence Theorem 1.

## 6. Reproduction and limits

Use Python 3 for the elementary checks, PARI/GP for the additional local tests and a SageMath-enabled Python for the last two commands. Assertions must be enabled.

~~~sh
python3 code/audit_schwarz_p2qr.py
python3 code/check_rank_characters.py
python3 code/check_rank_zero.py
python3 code/check_rank_pairs.py
python3 code/check_rank_gap.py
python3 code/check_rank_gap_extension.py
python3 code/check_rank_two_triples.py
gp -fq code/check_rank_local.gp
python code/check_rank_runge.py
python code/check_rank_intermediate.py
~~~

Subsequent calculations treat [both three-prime shapes and rank three for <i>p</i><sup>2</sup><i>qrs</i>](rank-three-five-factors.md), giving a lower bound of six on the sum of the normalized widths. Excluding a particular list of matrices does not establish the same exclusion for all matrices with the same kernel magnitudes. A fourth independent prime group may produce poles that none of the six representatives controls.
