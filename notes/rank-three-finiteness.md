# Finiteness for rank three with zero or extreme exponents

**Follow-up.** The [rational-point calculations](rational-points.md) exclude all admissible lifts on both curves. This note records the reduction they use.

**Research note · 8 December 2026.** The result below combines the row classification, the prime comparisons, and the geometry of explicit curves. It is a proposed proof, developed with AI and not independently refereed. The assertion is ineffective and does not settle nonexistence.

## Theorem and scope

Let $e$ be the center root of a primitive $3\times3$ magic square of distinct positive squares. For every $p^k\parallel e$ suppose that the [Gaussian exponents](valuation-rank.md) satisfy
```math
n_{pj}\in\{-k,0,k\}\quad\text{for all four labels }j.
```
Then **only finitely many such primitive squares have valuation rank three**. This includes all rank-three squares with **squarefree center root**. Neither the center height nor the number of center primes is bounded in the hypotheses.

Equivalently, with finitely many possible exceptions, a primitive square with squarefree center root would need four multiplicatively independent Gaussian phases modulo torsion. This follows from the theorem and the [exclusion of lower ranks](valuation-rank.md). It says nothing about how many rank-four squares there are. For repeated factors the hypothesis fails if even one exponent satisfies $0<|n_{pj}|<k$.

### Reduction to one type

A rank-three matrix has one primitive relation up to sign. The [classification](rank-three-primes.md#1-what-an-endpoint-row-means) takes all triples of independent normalized rows, allowing zero or an extreme value in each position and requiring three extreme positions per row. It discards zero columns and equal columns up to sign. Its 2,024 candidate triples give eight possible sorted lists of coefficient magnitudes. Signs and assignment to the four labels still matter.

| Relation magnitudes | Conclusion under the theorem's hypotheses | Argument |
|---|---|---|
| 0111, 0112, 1111 | Impossible | [Unit-circle identities and elliptic descent](rank-three-characters.md) |
| 1112 | Impossible | [Composite prime comparison](rank-three-primes.md#application-to-1112-and-1123) |
| 1123 | Impossible | [Prime comparison](rank-three-primes.md#application-to-1112-and-1123) and [two integral quotients](rank-three-blocks.md) |
| 1223 | Impossible | [One aligned triple](rank-three-blocks.md#5-a-triple-bound-eliminates-1223-and-restricts-1234) |
| 1122 | Only mixed corner–edge assignments remain. Two curves of genera 2 and 3 suffice. | [Two equal pairs](rank-three-characters.md#two-equal-pairs-of-coefficients) |
| 1234 | Impossible. A denominator bound eliminates the last placement. | [Block inequalities](rank-three-blocks.md#5-a-triple-bound-eliminates-1223-and-restricts-1234) and the calculation below |

In particular the theorem does not use the conjectural completeness of a list of low-genus curves on the surface, the disputed Picard calculation or the Chebotarev sieve. The basic finiteness input is [Faltings' theorem](https://doi.org/10.1007/BF01388432).

## The last placement of 1234

Orient columns in coefficient order $A,B,C,D$ as in the [block argument](rank-three-blocks.md). At groups $P,Q,R$ the rows are
```math
(1,1,1,1),\qquad (1,0,-1,-1),\qquad (1,-1,1,0).
```
For each group form its rational norm-one phase, for instance $x=\prod_{p\mid P}(\pi_p/\bar\pi_p)^{2v_p(P)}$, and similarly $y,z$ for $Q,R$. The normalized offsets up to independent signs are the imaginary parts of
```math
xyz,\qquad x/z,\qquad xz/y,\qquad x/y.
```
This factorization is where the normalized-row hypothesis is used. The corner labels are $A,C$. The two other labels are their sum and difference up to signs. Interchanging which signed sum is used can be absorbed in the sign of $C$. After an overall negation if necessary the equations therefore read
```math
\mathop{\mathrm{Im}}\nolimits(xF)=\mathop{\mathrm{Im}}\nolimits(xG)=0,\qquad
F=yz+\epsilon z/y-r/z,\qquad G=yz-\epsilon z/y-s/y
```
with $`\epsilon,r,s\in\{\pm1\}`$. Write $Y=Q^2y$ and $Z=R^2z$. Each is a product of fourth powers of Gaussian primes and has absolute value $Q^2$ and $R^2$, respectively.

**Eliminate the common phase.** Since $|x|=1$ and both products are real, $F\bar G-\bar F G=0$. As a Laurent polynomial in $y$, the top power of this expression is
```math
(-2\epsilon-s z)y^2.
```
Indeed in $F\bar G$ the term $yz$ multiplies $-\epsilon y/z-sy$, and in $\bar F G$ the term $\epsilon y/z$ multiplies $yz$. All other powers of $y$ have exponents at most one, and their coefficients are integral Laurent polynomials in $z$.

For each $q^j\parallel Q$ choose the Gaussian prime above $q$ where $y$ has valuation $-2j$. The number $z$ is a unit there. Divide by $y^2$ and reduce modulo this prime to exponent $2j$. We obtain $2\epsilon+s z\equiv0$. Taking norms of $2\epsilon R^2+sZ$ and canceling the factor $R^2$ prime to $Q$ gives the integer divisibility
```math
Q^2\mid 5R^2+4\epsilon s\mathop{\mathrm{Re}}\nolimits Z.
```
The right side is positive and strictly less than $9R^2$, since $z$ is nonreal. Thus $Q^2<9R^2$.

**Use the other edge.** As shown in [the block comparison](rank-three-blocks.md#6-the-last-1234-placement-requires-at-least-five-center-primes), $R^2$ divides either $`\mathop{\mathrm{Re}}\nolimits Y`$ or $`\mathop{\mathrm{Im}}\nolimits Y`$, with one common choice for the whole group. To see the fixed sign directly, $D$ is the edge balanced at $R$. The $A,C$ phases $xyz,xz/y$ have the same exponent there. Reducing their signed difference or sum at the common pole, using the second magic equation, gives $y^2\equiv\epsilon$ modulo that Gaussian prime to exponent $2j$ for each prime power of $R$. Multiplying by $\bar y$ selects either the real or the imaginary coordinate of $Y$. These coordinates are nonzero by disjoint Gaussian factorization.

Each prime of $Q$ and $R$ is $1\bmod8$ by the [edge residue condition](quartic-reciprocity.md). For a prime over such a rational prime choose the associate with odd real coordinate. Its even coordinate is divisible by four, so its fourth power is $1\bmod16$ componentwise. Hence
```math
\mathop{\mathrm{Re}}\nolimits Y\equiv1,\qquad \mathop{\mathrm{Im}}\nolimits Y\equiv0,\qquad R^2\equiv1\pmod{16}.
```
Dividing the selected coordinate by $R^2$ gives a nonzero integer of absolute value below 9 congruent to 0 or 1 modulo 16. Its only possible value is **1**. The complementary coordinate would then have square $Q^4-R^4$. As explained in the block comparison, this produces a rational right triangle of positive square area, impossible by Fermat's theorem. This eliminates 1234.

[The exact checker](../code/check_rank_finiteness.py) expands the two trinomials for all eight signs in the Laurent polynomial ring. It verifies the leading coefficient, norm identity, fourth-power residues and small quotient test. The divisibility argument holds at arbitrary exponents.

## What an effective proof still needs

Only the mixed placements of 1122 survive the table. Every such square gives a rational point on at least one of the following curves, as derived in [the character note](rank-three-characters.md#what-happens-for-mixed-placements).
```math
\begin{aligned}
v^2&=(8x^3-12x^2+4x-1)(16x^3-12x^2-4x-1),\\[0pt]
w^2&=u^8-16u^6+126u^4+80u^2+1.
\end{aligned}
```
They have genera two and three. Their finite rational point sets need not lift to valid squares. Determining the points and checking their lifts could settle this entire class of rank-three matrices. Another problem is to handle intermediate exponents. The eight-type table does not exhaust those matrices.

[Further arithmetic restrictions and the search record](rank-three-mixed.md) show that the product of prime powers with a zero coordinate must exceed $10^{11}$ in either surviving branch. This is a lower bound, independent of the two unrestricted full groups. The geometric finiteness proof supplies no matching effective upper bound.
