# A prime sieve for rank-three dependence

**Research note · 8 December 2026.** A finite test on a prime eliminates it from every fully extreme row of three relation types. The set of excluded primes has positive density. If the center root is squarefree and all its prime factors fail this test, then **any solution must have valuation rank four**. The same conclusion applies to arbitrary exponents when every normalized row has entries in $`\{0,1,-1\}`$. This leaves the existence problem open.

We also exclude the relation types 1112 and 1123 in that setting, using a short comparison of two columns and, for one placement, a [separate elimination](rank-three-blocks.md). The tests use no conjectures on rational points.

## 1. What an endpoint row means

Write $e^2$ for the center, $D=(a,b,a+b,a-b)$ for the signed offsets in the [Gaussian setup](gaussian-descent.md), and $N=(n_{pj})$ for its [valuation matrix](valuation-rank.md). For $p^k\parallel e$ the normalized row is $(n_{pj}/k)_j$. At least three coordinates are $\pm1$. We call the row **full** when all four are $\pm1$. Throughout the classification we allow only full rows or rows with three signs and a zero. This last condition on the exceptional entry is automatic for a squarefree center root.

Assume the rank is three and let $h$ be the coprime integer vector spanning the kernel, determined up to overall sign. Label its type by the sorted absolute values of its coordinates. Row signs are arbitrary choices of primes over $p$. Reversing a column sign conjugates its unit vector, changing at most the sign of its imaginary part. For classifying directions we can therefore sort $h$ and make it nonnegative, recording which two positions are the corners.

There are $8+16=24$ row directions up to sign. Choose three independent rows and compute their four signed maximal minors, dividing by the gcd. A zero column or two columns equal up to sign on the basis would give the same defect on every row, contradicting nonzero distinct absolute offsets. The [exhaustive integer check](../code/check_rank_primes.py) tests all $\binom{24}{3}=2024$ unordered triples. The second column counts independent triples after the column test. The last two columns count directions orthogonal to the displayed vector.

| Type | Bases | Full | With one zero |
|---|---:|---:|---:|
| 0111 | 320 | 0 | 6 |
| 0112 | 432 | 2 | 3 |
| 1111 | 8 | 3 | 0 |
| 1112 | 32 | 0 | 3 |
| 1122 | 192 | 2 | 2 |
| 1123 | 96 | 0 | 3 |
| 1223 | 96 | 1 | 2 |
| 1234 | 192 | 1 | 2 |

The [angular argument](rank-three-characters.md) excludes 0111, 0112 and 1111. Combining just those exclusions with §2 leaves a superset of the possible types, namely 1122, 1223 and 1234. **All three require a full row**, since two directions cannot span a space of dimension three. We keep all three in the sieve even when other arguments rule out individual types or placements. For example, [the equal-pair argument](rank-three-characters.md#two-equal-pairs-of-coefficients) excludes 1122 when the equal coefficient pairs coincide with the two corners and the two edges.

## 2. A comparison that works for composite groups

Group primes with the same normalized row up to sign. Use $P$ for the product of their exact prime powers and orient the primes so their row directions agree. Suppose the row has a zero in position $z$. Then $P^2\mid D_z$ by the Gaussian factorization. If $z$ is a corner, the other three offsets are congruent to one another up to signs modulo $P^2$. If $z$ is an edge, the two corners are congruent up to sign. In each comparison the sign is fixed by the labels across the entire group.

Take any permitted pair $j,l$. Orient the two columns so their exponents in the $P$-row are both $+1$ after normalization. Use primes $\pi_p$ over $p$ and write

```math
U_j=\prod_{p\mid e}(\pi_p/\bar\pi_p)^{2n_{pj}},
\qquad e^2\mathop{\mathrm{Im}}\nolimits U_j=\pm D_j .
```

At $\bar\pi_p$ for $p^k\parallel P$, the conjugate term $e^2\bar U_j$ has valuation $4k$, and $e^2U_j$ is a unit. Reducing twice the imaginary part times $i$ therefore gives $U_j/U_l\equiv\pm1\pmod{\bar\pi_p^{2k}}$, with the same sign everywhere in $P$.

Write the ratio as $(\rho/\bar\rho)^2$ with $\rho$ formed by taking $\pi_q$ or its conjugate to exponent $|n_{qj}-n_{ql}|$ for each nonzero difference. Its norm is

$$
M=\prod_{q\nmid P,\ q\mid e} q^{|n_{qj}-n_{ql}|}.
$$

Thus either $`P^2\mid\mathop{\mathrm{Re}}\nolimits\rho^2`$ or $`P^2\mid\mathop{\mathrm{Im}}\nolimits\rho^2`$. Indeed $\rho^2\mp\bar\rho^2$ is a rational integer times $2$ or $2i$ up to sign, and $P$ is odd. Both coordinates of $\rho^2$ are nonzero, since a zero would give $U_j/U_l=\pm1$ and repeated absolute offsets. We obtain

```math
\boxed{P^2\lt M.}
```

This comparison avoids making independent square-root sign choices at different primes and treating them as a single global choice.

### Application to 1112 and 1123

In the following lists the letters denote the three group phases $\prod_{p\mid P}(\pi_p/\bar\pi_p)^{2k_p}$, and likewise for $Q,R$. In size inequalities they denote the integer products. Rank three requires all three groups. After a possible column inversion, the four phase monomials are

| Type | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| 1112 | $QR$ | $PR$ | $PQ$ | $PQR$ |
| 1123 | $QR$ | $PR$ | $PQ/R$ | $PQ$ |

For 1112, every group admits a comparison with exponent differences at most one in the other two groups. Hence $P^2<QR$, $Q^2<PR$, $R^2<PQ$. Multiplication gives a contradiction.

For 1123 the zero positions for $P,Q,R$ are $1,2,4$, respectively.

- If position 3 is an edge, the corners are two of $1,2,4$. For each group compare the two positions in $`\{1,2,4\}`$ other than its zero. They are permitted whether the zero is a corner or an edge, and all differences are at most one. The same product contradiction follows.
- If the corners are $3,4$, compare $3,4$ for $P$ and $Q$, and compare $1,2$ for $R$. This gives $P^2<R$, $Q^2<R$, $R^2<PQ$, again impossible.
- If the corners are $1,3$ or $2,3$, exchange positions 1 and 2 if necessary. This is exactly the [mixed 1123 case](rank-three-blocks.md), where the two edge congruences and an integral bound yield the additional equation used in the elimination.

These arguments allow arbitrary numbers of primes per group. Intermediate nonzero exceptional exponents can change the list of directions.

## 3. The odd-prime test

This step holds for any integer relation $Nh=0$ and any **full** prime $p^k\parallel e$, regardless of intermediate exponents at other primes. Write $`\sigma_j=n_{pj}/k\in\{1,-1\}`$. The phases above satisfy $\prod U_j^{h_j}=1$ exactly. Put $v_j=\sigma_j h_j$, so $\sum v_j=0$. The phases $U_j^{\sigma_j}$ all have valuation $-2k$ at $\bar\pi_p$. Each $e^2U_j^{\sigma_j}$ reduces to $\pm2iD_j$ modulo $\bar\pi_p^{4k}$, and all $D_j$ are units at $p$. Multiplying with exponents $v_j$ cancels both common factors. Thus

$$
\prod_j D_j^{v_j}\equiv\pm1\pmod{p^{4k}} .
$$

In particular put $t=b/a\bmod p$ and $d=(1,t,1+t,1-t)$. Every $d_j$ is a nonzero square because $D_j\equiv e^2+D_j\bmod p$. We require

$$
\prod_{v_j>0}d_j^{v_j}=\pm\prod_{v_j<0}d_j^{-v_j}\qquad\text{in }\mathbb F_p.
$$

We allow all permutations and both signs. The following three patterns, up to simultaneous negation, exhaust the zero-sum sign choices.

| Type | Exponents before permutation |
|---|---|
| 1122 | $(1,2,-1,-2)$ |
| 1223 | $(1,-2,-2,3)$ |
| 1234 | $(1,-2,-3,4)$ |

Call a prime $p\equiv1\bmod4$ **excluded for full rows** if no such $t$ and permutation work for any of these three patterns. The list includes $5,13,17,37,2269$. For 37 the elementary square tests alone allow $10,11,26,27$ as values of $t$. The multiplicative check eliminates all four.

For 1122 alone, the excluded primes through 500 are $5,13,17,37,41,73,97,113,353,433$. **This particular restriction requires no assumption on exponents.** For 1122 an exceptional entry in a coefficient-one position would have to cancel a signed sum of $1,2,2$ of absolute value strictly below 1, impossible by parity. A coefficient-two exception must cancel a signed sum of $1,1,2$ of absolute value strictly below 2, necessarily zero. Thus every 1122 matrix is already covered by the row classification.

## 4. Positive density and a generalization

The test excludes a positive-density set of primes even among primes $5\bmod8$. Here is a way to certify this without computing a large Galois group.

For each polynomial equation in §3 take all roots $t$ over $\overline{\mathbb Q}$ and all tuples

$$
(t,\sqrt t,\sqrt{1+t},\sqrt{1-t})
$$

with independent choices of signs. Take a finite Galois extension $L$ containing all their coordinates and an eighth root of unity of order eight. Each polynomial is nonzero because the two monomials have disjoint linear factors. Its leading coefficient is $\pm1$ since the degrees of the two terms differ by the nonzero magnitude attached to $d_1=1$. At $0,1,-1$ exactly one monomial vanishes, leaving a signed power of two. Consequently every root is integral and $t,1+t,1-t$ are units at every odd prime.

Fix a place above 37 and lift the residue-field map $x\mapsto x^{37}$ to an element $g$ of the decomposition group. If $g$ fixed a tuple, reduction would give a tuple over $\mathbb F_{37}$ satisfying the test, which the finite calculation forbids. No unramifiedness at 37 is needed for a lift. The action of $g$ on eighth roots of unity is raising to the fifth power, since they have distinct reductions.

By the [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6), the unramified primes with Frobenius conjugate to $g$ have positive density, and all are $5\bmod8$. Exclude finitely many more primes where distinct tuples coincide after reduction. For any remaining prime, every modular solution would lift **as a tuple over the algebraic closure** in the following sense. The polynomial splits into linear factors over $L$, so every reduced root is the reduction of a listed root. Both square-root choices reduce to the two possible signs. A tuple defined over the prime field would then force Frobenius to fix its unique preimage in the list, impossible. This uses only finite-set reduction and [decomposition-group theory](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/pages/lecture-notes/).

**Generalization.** For any prescribed finite list of relation vectors having four nonzero coordinates, one positive-density set of split primes simultaneously excludes full rows for all of them. Repeat the construction with all zero-sum sign choices and 13 in place of 37. The same unit argument works independently of the exponents. The nonzero squares modulo 13 are $1,3,4,9,10,12$, and none qualifies as $t$ with both $1+t$ and $1-t$ nonzero squares. A list with no zero-sum choices excludes full rows outright. The finite-list hypothesis matters because the field used in the proof depends on the list.

## What the test proves

Combining §§1–4 with [the lower rank bound](valuation-rank.md), an endpoint matrix whose center primes are all excluded for full rows must have rank four. The number of its prime factors need not be bounded. The positive density is a statement about **primes**, not about the proportion of all center roots or squares. A rank-four matrix has no nonzero kernel vector and is outside this test.

Run `python3 code/check_rank_primes.py` from the repository root. The standard-library checker enumerates the bases, tests all corner placements for the comparisons and constructs the residue polynomials directly from the exponents. The density argument is deductive.
