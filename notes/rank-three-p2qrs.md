# Four prime divisors and a single squared prime

**Proposed theorem · 8 December 2026 · AI-assisted, unrefereed.** Suppose the central entry of a primitive magic square of nine distinct positive squares is $e^2$, with $e=p^2qrs$ for distinct primes $p,q,r,s$. Then the Gaussian valuation matrix has rank four. The argument gives no upper bound on the primes and leaves the rank-four case open.

The proof has two parts. Height inequalities use the four primes individually. Laurent identities then work after merging identical row directions, and also when the four distinct rows satisfy one integral dependence. For earlier work on three blocks, see [Schwarz’s weighted classification](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/prime-support/three-block-p2qr.md) and the [MagicNumbers complementary-block results](https://labs.ofertiber.com/magic-square/research?doc=research%2Fintermediate-20260909%2FTHREE_PRIME_COROLLARY.md).

## 1. The finite set of matrices

Use the signed offsets $D=(a,b,a+b,a-b)$, with the first two columns called corners. For a split prime $v$ choose a Gaussian factor $\pi_v$ and set $V_v=(\pi_v/\bar\pi_v)^2$. In the [Gaussian encoding](gaussian-descent.md), the normalized offsets $D_j/e^2$ are signed imaginary parts of $\prod_{v\mid e}V_v^{n_{vj}}$. A row at $v^k\parallel e$ has at least three entries of magnitude $k$. Equal or opposite columns violate distinctness.

[Lower ranks](valuation-rank.md) and [rank three with endpoint entries](rational-points.md) have already been excluded. Thus a rank-three example here has one entry of magnitude one in the $p$ row, with the three others of magnitude two. Each remaining row has entries $0,\pm1$ with at most one zero.

Invert columns to make the first row negative, compensating these switches by signs on the imaginary parts. Exchange the two corners and the two edges independently, again allowing signs, and normalize each remaining row up to sign. Permute only the three simple prime rows. The checker enumerates triples with repetition from the normalized simple rows, treats a corner or edge exception in the squared row, tests exact rank three and distinct columns, and canonicalizes under the four exchanges. Opposite columns are already impossible in this normalization. The resulting counts are as follows.

| Distinct row directions | Two aligned triples | Short relation | Height inequalities | Earlier grouped exclusion | Additional Laurent calculation | Total |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 72 | 13 | 264 | 20 | 27 | 396 |
| 4 | 24 | 12 | 10 | 0 | 4 | 50 |

For the first test, a signed triple covers every prime row in which that triple consists of equal extremes after the chosen switches. Two triples whose union covers all rows imply the [two-group obstruction](rank-three-one-direction.md#1-two-groups-with-aligned-triples). If just one triple covers all rows, its columns already coincide up to sign. The short-relation tests use the primitive vector of signed $3\times3$ minors. Among the 25 matrices excluded in this column, 18 have magnitudes $0,1,1,2$, six have $3,3,4,4$ with one exceptional column, and one has $0,1,1,4$ with both corners of weight one. See the [short-relation](rank-three-characters.md), [two-pair](rank-three-pairs.md), and [zero-coefficient](rank-three-zero.md) arguments.

## 2. Height inequalities at the four individual primes

For every triple, omit column $o$ and choose orientations $`t_j\in\{1,-1\}`$ on the retained columns. The signs of the Gaussian integers $W_j=\pm e^2U_j^{t_j}$, where $U_j=\prod V_v^{n_{vj}}$, can make their imaginary parts equal the desired signed offsets. The magic relation makes the corresponding integral combination $T$ real. It is nonzero by the [equal-length argument](gaussian-descent.md#3-obstruction-to-deleting-a-common-layer). Its coefficient one-norm is three for an omitted edge, four for an omitted corner. For a corner divide by two, since all real coordinates are odd. Consequently $0<|T|<K_o e^2$ with $K_o=3$ for an edge and $K_o=2$ for a corner, using $T$ for the halved integer in the latter case.

Put $m_j=t_j n_{vj}$ on the retained columns. At the two primes over $v^k\parallel e$ the valuations of each $W_j$ are $2k\pm2m_j$. Rationality of $T$ gives a lower bound at both primes by taking the larger of the two minima. Hence
```math
\prod_{v\mid e} v^{b_v}\lt K_o,\qquad b_v=2\max(\min_j m_j,-\max_j m_j).
```
There is one improvement. If $o$ is an exceptional corner in this row, $\ell=k-|n_{vo}|>0$, and the three $m_j$ are equal extremes, add $4\ell$ to $b_v$. Indeed the retained signed offsets can be put in arithmetic progression with differences $\pm D_o$, divisible by $v^{2\ell}$. Use signs on $W_j$ to match this progression and write $\Delta W=W_-+W_+-2W_0=2T$. At the Gaussian prime where all three $W_j$ are units, their conjugates vanish to order $4k$. Since $\Delta W$ is real, it vanishes to that same order. Since $W_j-\bar W_j$ is twice $i$ times the offset, the three units agree modulo the prime to order $2\ell$. Expanding the inverse of each about $W_0$ gives $\Delta(1/W)\equiv-\Delta W/W_0^2\equiv0$ to order $4\ell$. Finally $\Delta\bar W=e^4\Delta(1/W)=2T$, giving order at least $4k+4\ell$. This also handles $n_{vo}=0$.

For a second bound at an exceptional column $o$, select any two ordinary columns $i,j$. With $\sigma=n_{vi}/n_{vj}=\pm1$, put
```math
M=\prod_{w\ne v}w^{|n_{wi}-\sigma n_{wj}|}.
```
At $v$ both ordinary phases can be oriented to make $W_i,W_j$ units at the same Gaussian prime, where the conjugates vanish to order $4k$. Their ratio modulo the prime to order $2\ell$ therefore agrees with the ratio of their signed imaginary parts up to sign. In the following table the entries are the multipliers of a common unit offset modulo $v^{2\ell}$. The signs can be absorbed.

| $o$ | $a$ | $b$ | $a+b$ | $a-b$ |
|:---:|---:|---:|---:|---:|
| $a$ | 0 | 1 | 1 | −1 |
| $b$ | 1 | 0 | 1 | 1 |
| $a+b$ | 1 | −1 | 0 | 2 |
| $a-b$ | 1 | 1 | 2 | 0 |

The ratio of phases, up to sign and inversion, is $(\rho/\bar\rho)^2$, where $\rho=u+it$ has norm $M$ and is coprime to its conjugate. The ordinary columns differ up to sign, so $M>1$. Both coordinates of $\rho^2$ are nonzero, since a real or imaginary $\rho^2$ would make $\rho/\bar\rho$ a root of unity. Equal absolute multipliers give $v^{2\ell}$ dividing one coordinate of $\rho^2$, whence $v^{2\ell}<M$. That coordinate is either $2ut$ or $(u-t)(u+t)$. Since $v$ is odd and $u,t$ are coprime, its entire power divides one linear factor. This gives in addition $v^{4\ell}\le2M$. Unequal absolute multipliers give divisibility at one Gaussian prime of $\rho^2\pm2\bar\rho^2$ or its conjugate. Its nonzero norm is bounded by $9M^2$, giving $v^{2\ell}\le9M^2$.

Each center prime is at least 5. A prime with an edge exception is at least 17, since the ordinary offsets and their doubles are squares modulo $v$ up to sign, forcing $2$ to be a quadratic residue and $v\equiv1\pmod8$. See the [local calculation](rank-three-local.md#1-a-power-test-with-unequal-valuations).

For 274 matrices the [certificate file](../code/p2qrs_certificates.json) specifies products of these inequalities. Each uses positive integer powers, cancels all four prime exponents, and has rational right-hand side strictly below one. The checker computes these bounds from the rows using weak inequalities throughout. It verifies each contradiction by exact rational arithmetic.

## 3. The three-dimensional torus with four prime directions

Forty-seven of the remaining matrices have three distinct directions. Merge the two equal simple rows by multiplying their phases. This leaves three norm-one squares $X,Y,Z$ supported on disjoint, nonempty groups. The 47 matrices merge to 28 distinct canonical signatures. Ten signatures cover 20 matrices by the [grouped three-prime theorem](rank-three-intermediate.md). The remaining 18 cover 27 matrices.

For the other four matrices, let $R_1,R_2,R_3$ be the three simple rows. They are independent. The unique vector $\alpha$ with $R_p=\sum\alpha_j R_j$ is integral in all four cases. The checker calculates it exactly. For example, the rows
```math
(-2,-2,-2,-1),\quad(-1,-1,0,-1),\quad(-1,1,-1,0),\quad(-1,1,1,-1)
```
give $\alpha=(2,1,-1)$. With the simple primes in row order $v_1,v_2,v_3$, set $X_j=V_{v_j} V_p^{\alpha_j}$. All the column phases are now monomials in the $X_j$, with exponent vectors supplied by the columns of the simple-row matrix. The individual primes $v_j$ still prove multiplicative independence. There is one additional pole direction from $p$.

More precisely, if $S$ is an integral Laurent polynomial and, modulo the magic equations, admits representatives on both closed half-spaces perpendicular to each of
```math
(1,0,0),\quad(0,1,0),\quad(0,0,1),\quad\alpha,
```
then $S(X_1,X_2,X_3)$ is a Gaussian integer. Coefficients in $\mathbb Z[1/2]$ suffice for the representatives. At each center prime choose the half-space giving nonnegative valuations at the chosen Gaussian prime. All other primes see unit variables, including the prime above 2, where the original integral polynomial applies. For the three-group case only the three coordinate directions are needed. This formulation avoids any assumptions on how two primes in a merged group divide the offsets.

Use the two signed magic equations and their sum and difference as in the [three-group calculation](rank-three-intermediate.md#3-finding-additional-gaussian-integers). For each of eight relative sign choices the data give up to four polynomials $S$, each with $S(1,1,1)=0$. The checker forms every allowed monomial translate of these equations in a symmetric box. For three groups the first three widths are $(4,3,3)$. For four directions the widths in the four displayed directions are $(4,4,4,9)$. A linear solve verifies that subtracting a rational combination of the translates with power-of-two denominator removes every monomial on the forbidden side. All required rewrites are checked.

The bound $|S|\le\sum |c_m|$, the congruences $`\mathop{\mathrm{Re}}\nolimits S\equiv0\pmod{32}`$ and $`\mathop{\mathrm{Im}}\nolimits S\equiv0\pmod{24}`$ and the finite-field sieve from [the earlier computation](rank-three-intermediate.md#4-bounding-and-sieving-the-integer-values) apply unchanged. Products and inverses of norm-one square phases preserve these congruences and the square condition at the inert auxiliary primes. Thus correlations between the four prime directions can only reduce the list of possible values.

For example, take the three rows $(-2,-2,-2,-1),(-1,-1,0,-1),(-1,1,-1,1)$ and all positive offset signs. The first two certificates, writing $X=X_1,Y=X_2$, are
```math
S_1=(1-X)((2X+1)Y-X-1),\qquad S_2=X(2X+1)Y-X^2-X-1.
```
Both have coefficient one-norm six, so integrality and the congruences give $S_1=S_2=0$. If $X\ne1$, the first equation gives $(2X+1)Y=X+1$ and substitution into the second gives $S_2=-1$. This sign choice is therefore impossible.

The 18 merged signatures give 144 sign choices and 150 systems of possible values. The four remaining signatures give 32 sign choices and 58 systems. In 207 of the 208 systems a Gröbner basis forces $X_1^2=1$. In the remaining system the eliminant is $(X_1-1)^2(X_1+1)^2$. Thus every system requires $X_1=\pm1$, contradicting the valuation of $X_1$ at its own simple prime or nonempty group. This completes the rank-three exclusion.

The last stage also excludes all 22 listed signatures if each row represents an arbitrary nonempty group of primes with positive integral multiples of that row and the groups have disjoint supports. Take the product of the corresponding positive powers of $V_v$ within each group. In the four-direction case each prime in the first group still supplies the same half-space normal $\alpha$, and each of the three other groups ensures independence. The reduction to these 22 signatures in Sections 1 and 2 uses the individual prime hypotheses.

## Four prime powers with the same normalized indices

The full rank-three exclusion also applies with $e=P^2QRS$, where $P=p^a,Q=q^b,R=r^c,S=s^d$ are powers of four distinct primes, **if the respective valuation rows are $a,b,c,d$ times the rows in the census**. Rank, the signed offsets and the short-relation tests use these same normalized indices. In the four-prime inequalities a scale factor multiplies every exponent belonging to that prime, so the products take the identical form in the bases $P,Q,R,S$. In the equal-multiplier comparison the entire power of the divisor still divides a single linear factor because the base has one underlying odd prime. The other norm comparisons and prime floors also carry over. Finally the Laurent calculations use the corresponding powers of the four phases. This proves the transfer for the prescribed indices.

## Reproduction

From the repository root run

~~~sh
sage -python code/check_rank_p2qrs.py
~~~

The [checker](../code/check_rank_p2qrs.py) regenerates the 446 physical classes and verifies both stages against the [data](../code/p2qrs_certificates.json). Its imported [Laurent routines](../code/check_rank_intermediate.py) perform the finite-field enumeration and elimination over the rationals. The prior angular, endpoint and grouped results in Sections 1 and 3 are separate dependencies and have their own proofs and checks in the linked notes.
