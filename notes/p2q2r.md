# Three-prime centers of shape $p^2q^2r$

**Proposed theorem · December 2026, unrefereed.** A primitive magic square of nine distinct positive squares cannot have center root $e=p^2q^2r$ for distinct primes $p,q,r$. The argument holds at every height. More generally, for $e=P^2QR$ with $P,Q,R$ powers of distinct primes, it excludes the scaled patterns in the first section. For $e=P^2Q^2R$ with the rows scaled by the exponents in the corresponding individual prime powers, it excludes every pattern with normalized widths $(2,2,1)$.

## Reduction when at most one repeated prime has an intermediate entry

Use the [Gaussian encoding](gaussian-descent.md) and order the columns by $a,b,c=a+b,d=a-b$. At a prime of exponent $k$, at most one index has magnitude less than $k$. An intermediate entry has magnitude strictly between zero and $k$. With three distinct primes the valuation rank is at most three and [at least three](valuation-rank.md). If there is no intermediate entry, the [endpoint theorem](rational-points.md) excludes the matrix.

Suppose exactly one repeated prime has an intermediate entry. Name it $p$ and write $e=P^2QR$ with $P=p$, $Q=q^2$, $R=r$. The $q$ row divided by two now has indices $0,\pm1$. The reduction in the [weighted audit](../audits/schwarz-p2qr.md) still gives the same sixteen matrices. Here are the details relevant to applying that reduction to prime powers.

More generally use $P=p^a,Q=q^b,R=r^c$ supported on three distinct primes, with all rows scaled by $a,b,c$, respectively. Relative exponents in the signed triples, the corner second difference and the two-corner comparison scale by the corresponding row multiplier. At divisor base $B=s^m$ this gives the modulus $s^{2m}=B^2$, and every size bound in the audit has the same form in $P,Q,R$. In coupled comparisons the remaining Gaussian base is a power of a single Gaussian prime, primitive and coprime to its conjugate. The entire divisor power lies in one of the mutually coprime factors away from 2. The skew quotient tests at 2 and 3 hold since $B$ is odd and prime to 3. The modular power test for the stated floors (17 or 73) holds at the underlying prime, hence also bounds $B$. Finally the audit's seventeenth class has $S^2\mid UV$, $T^2\mid(U-V)(U+V)$, with $U+iV$ the fourth power of the Gaussian base for $P$ and $S,T$ the other two base powers. The underlying primes again lie in single factors. The identical size argument forces $|U|=S^2$, leading to the same forbidden nonzero ordinate on $y^2=x^3-x$. This proves the 134-to-16 transfer for three single-prime powers. The [sixteen subsequent exclusions](rank-three-intermediate.md) already allow arbitrary disjoint supports with the indicated proportional rows. For scaled widths $(2,2,1)$ with only one intermediate row, take the other repeated base squared as the second base in this $(2,1,1)$ argument.

## Two intermediate entries

Both repeated-prime rows now have three entries of magnitude two and one of magnitude one. The remaining row has four signs, or three signs and one zero. Independent column switches make the first row negative, and independent row switches orient the remaining rows. Exchange the two corners, exchange the two edges, and exchange the two repeated primes, renormalizing after each permutation. Omit coincident columns and rank less than three. This gives **312** orbits. Two rows with identical relative signs on a common extreme triple can be put in one group. The remaining row has its own extreme triple. The [two-group theorem](rank-three-one-direction.md#1-two-groups-with-aligned-triples) excludes all 40 such matrices.

The [audit inequalities](../audits/schwarz-p2qr.md) have width vector $(2,2,1)$ in this case. Every exceptional gap $h=k-|n|$ is one, including a zero in the last row. The checker substitutes these widths in the triple divisibility, corner, edge, and coupled comparison bounds. This removes 231 of the remaining 272 matrices. The forty-one surviving matrices are lexicographically ordered, with indices beginning at zero. In thirteen of these the last row is full. Their 104 choices of column sign are excluded by the [projected phase certificates](projected-phases.md).

## Bounds at three exceptional rows

The signed local tests below treat the other 28 matrices. Denote the three rational primes by $p_i$, with widths $k_i$. Write $X_i=(\pi_i/\bar\pi_i)^2$ for chosen Gaussian primes $\pi_i$ above $p_i$. Each offset, divided by $e^2$, is the imaginary part of $s_j\prod_i X_i^{n_{ij}}$, where $s_j=\pm1$. Global negation allows $s_a=1$.

First apply the corner inverse argument at every aligned prime separately. For an omitted corner $o$ and any relative orientation of the other three encodings let $J_i$ be their three oriented indices. The ordinary strict triple bound has exponent $2\max(\min J_i,-\max J_i)$ at $p_i$ and right side 2. If $o$ is exceptional at $p_i$ and the three entries of $J_i$ agree at an extreme, **add $4h_i$ to that exponent**. To see this, factor off the common $\pi_i^{4k_i}$ from the triple. The residuals are units and agree modulo $\bar\pi_i^{2h_i}$ after their signs have been chosen for the arithmetic progression of the offsets. Their halved second difference is a multiple of $\bar\pi_i^{4k_i}$. Expanding their reciprocals about the middle term makes the reciprocal second difference zero modulo $\bar\pi_i^{4h_i}$. Since all residuals have the same norm, conjugating improves the other valuation by $4h_i$. Factors from different rational primes multiply.

For the further tests, let row $i$ omit $o$, write $p=p_i$, $k=k_i$, $h=k-|n_{io}|$, and take $\epsilon_j=n_{ij}/k$ on the other three columns. In their physical order let $t=(u,v,-u-v)$ be any integer triple. In the [four lists of local multipliers](rank-three-local.md#1-a-power-test-with-unequal-valuations) set $c_j$ equal to the corresponding signed multiplier times $s_j\epsilon_j$. Define
```math
d_l=\sum_{j\ne o}t_j\epsilon_jn_{lj},\quad
g=\gcd_l |d_l|,\quad
w=\left|\sum_{|c_j|=2}t_j\right|,\quad
S=\prod_{j\ne o}\mathop{\mathrm{sgn}}\nolimits(c_j)^{t_j}.
```
Thus $d_i=0$. Raise the three ordinary local congruences to the powers $t_j$ and multiply. Their common unit and pole order cancel since $\sum t_j=0$. Inverting if necessary gives
```math
(M/\bar M)^2\equiv S2^w \pmod {\bar\pi_i^{2h}},\qquad
N(M)=D=\prod_{l\ne i}p_l^{|d_l|}.
```
Here $M$ is a product of $|d_l|$ powers of $\pi_l$ or its conjugate, with only one choice from each conjugate pair. When $g=0$ this is simply $p^{2h}\mid S2^w-1$. Otherwise $M$ is a $`g`$ th power, so $S2^w$ is a $`2g`$ th power modulo $p$. The first eligible split prime satisfying this test gives a lower bound for $p$. At an edge also require $p\equiv1\pmod8$, as in the audit.

For $g>0$ the primitive Gaussian integer $M$ has nonzero, unequal absolute coordinates. The same holds for any Gaussian base obtained by taking a root of $M$ using its prime factorization. We use these bounds.

* If $w=0$, the image of $M/\bar M$ is one of $\pm1,\pm i$. Thus $p^{2h}$ divides one of $\Re M,\Im M,\Re M\pm\Im M$, giving $p^{4h}<2D$. For $S=1$ only the first two coordinates occur, giving $p^{4h}<D$. If additionally $2\mid g$, apply the four-root bound to the Gaussian square root of $M$ to get $p^{8h}<4D$.
* If $w=0$ and $3\mid g$, write $M=T^3$, $T^2=A+iB$, $C=N(T)$, with $A^2+B^2=C^2$. One of the coordinates of $(A+iB)^3=M^2$ vanishes modulo $p^{2h}$. The coordinates factor as $A(C-2B)(C+2B)$ and $B(2A-C)(2A+C)$. Common primes of two factors of either product divide $6C$, by the displayed norm identity and primitivity. As $p\nmid6C$, the entire power divides one factor, whose absolute value is less than $3C$. Consequently $p^{2h}<3D^{1/3}$.
* If $w=1$, the norm of $M^2-S2\bar M^2$ divided by $p^{2h}$ is a positive integer. Up to interchanging $U,V$ its numerator is $9U^2+V^2$, where $U+iV=M^2$. The [skew quotient argument](../audits/schwarz-p2qr.md#a-shorter-check-of-the-inequalities) gives $73p^{2h}<9D^2$. Indeed $U^2+V^2=D^2$, $p$ is odd and prime to 3, and $p^{2h}$ is a square.
* If $w>0$ is even, exactly one of $M-\zeta 2^{w/2}\bar M$ for the two square roots $\zeta$ of $S$ at $p$ vanishes modulo $\bar\pi_i^{2h}$. The roots are Gaussian units and are distinct modulo $p$. Taking norms gives $p^{2h}<(1+2^{w/2})^2D$.

The checker uses primitive $t$ with $\max |t_j|\le6$. Its rational certificates give 174 contradictions by multiplying inequalities and eight by the scalar congruence with $g=0$. In the two bounded cases, both from matrix 12, imposing any one of $p\ge41$, $q\ge13$, $r\ge323$ gives a contradiction. For the version with prime-power bases the same inequalities concern $P,Q,R$ instead of $p,q,r$. Indeed the row multipliers scale all divisor orders and give the square phases $(\pi_p/\bar\pi_p)^{2v_p(P)}$ and their analogues. Every choice of $M$ still factors into powers of primitive Gaussian integers with disjoint rational supports. The common-factor and coprimality bounds put the entire power supported on the divisor prime into the selected factor, and the prime floors hold for the underlying primes. The scalar contradiction $0<|S2^w-1|<5^{2h}$ remains valid since every base is at least five. The two-group theorem holds without any row-width restriction.

The finite boxes contain respectively 6, 1 and 35 split prime powers. For each triple with distinct underlying primes, and both conjugation choices for each Gaussian prime, evaluate the phases using the actual power of each prime. Every one violates at least one offset equation modulo 10007. This completes the bounded cases.

## The forty remaining systems

| Matrix index | 6 | 19 | 29 | 33 | 34 | 37 | 38 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Remaining signs | 4 | 8 | 4 | 4 | 4 | 8 | 8 |

Let $X,Y,Z$ be the three square phases, with pairwise disjoint nonempty Gaussian prime supports. For each sign choice the [certificate file](../code/p2q2r_laurent.json) gives a Laurent polynomial $f(X,Y,Z)$ with integer coefficients, $f(1,1,1)=0$ and sum of absolute coefficients at most 96. Apply the [six half-space rewrites](rank-three-intermediate.md) to prove that $f$ is a Gaussian integer. In detail, for each coordinate and each direction, solve an exact rational linear system representing the terms with positive pole order by translates of the four phase relations on that half-space. Verify that the denominators are powers of two. The resulting expression has no pole at the Gaussian prime under consideration. All three phase variables are units at 2. Thus this works equally for the scaled rows. The real and imaginary parts of $f$ are bounded by the coefficient norm, with the real part divisible by 32 and the imaginary part divisible by 24. The same finite-field square-circle tests as in the linked note give a finite list of real integer values $c$.

For the last row of each of these seven matrices, $`n_{rj}\in\{-1,0,1\}`$. After multiplying the two signed Laurent equations by $X^2Y^2Z$ they take the form
```math
AZ^2+BZ+C=0,\qquad DZ^2+EZ+F=0
```
with coefficients in $\mathbb Q[X,Y]$. Put $n=CD-AF$ and $d=AE-BD$. Subtraction gives $dZ=n$ and eliminating $Z$ gives $H=n^2-d(BF-CE)=0$. These equalities require no division. In the factorization of $H$ discard monomials and binomials proportional after normalization to a difference or sum of two monomials. The former cannot vanish in a torus. The latter would give a nontrivial relation $X^aY^b=\pm1$, impossible by the disjoint nonempty supports. In each of the forty systems exactly one candidate irreducible factor $H_0$ remains.

Before substituting $Z=n/d$, factor $\gcd(n,d)$ and check that all its irreducible factors are among the impossible ones just described. Divide out this gcd. The resultant of the two reduced polynomials in $Y$ has no admissible Gaussian unit-circle root for $X$, as certified by factoring over $\mathbb Q$ and testing all roots of factors of degree at most two in $\mathbb Q(i)$. A root is admissible here if $N(X)=1$ and $X^4\ne1$. Hence the reduced $n,d$ cannot vanish simultaneously. Since $dZ=n$ and $Z$ is nonzero, both are nonzero at any solution.

Finally substitute $n/d$ into $f-c$ and clear its powers and the coordinate monomials. Reduce the resulting polynomial modulo $H_0$. Its resultant with $H_0$ in $Y$ has no admissible $X$ by the same root test. The checks include every value $c$ in each signed system. The forty signed systems give 42 final resultants, the largest of degree 1246. This excludes all forty and proves the theorem.

## Reproduction

Run `python3 code/check_p2q2r.py` for the census, the exact inequality proofs and the finite check. Each inequality certificate is a short list of generated inequalities. The checker verifies membership and eliminates the logarithms by integer powers and rational comparisons. The finite check uses only the Gaussian phase formula, with no factorization or numerical optimization supplied as input. The thirteen full-row systems are verified separately by `sage -python code/check_projected_phases.py p2q2r`.

Run `sage -python code/check_p2q2r_laurent.py` to verify the final 40 signed systems, including poles, finite values, denominator loci and resultant roots. The JSON files supply candidate witnesses and all verifiers recompute their mathematical consequences.
