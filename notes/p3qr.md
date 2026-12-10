# Weighted classes for a center root $p^3qr$

**8 December 2026.** Section 1 reduces the center shape $p^3qr$ to ten matrices at unrestricted height. Each has eight possible sign choices. The [companion proof](projected-phases.md) and its [bivariate certificate checker](../code/check_projected_phases.py) exclude all 80 cases, completing the proposed proof for this center shape. Section 4 extends the reduction to prime powers with the stated scaled rows.

**Further signed reduction.** Let $p,q,r$ be distinct primes and let $e=p^3qr$ be the center root of a primitive magic square of nine distinct positive squares. Then the $p$-row has an exceptional entry of magnitude **two**, and its exceptional column is an edge. Up to the symmetries below the following six matrices and 36 sign choices pass the necessary conditions proved here. The table gives the two exponent-one rows in the order of the two corners $a,b$, then the edges $c=a+b,d=a-b$. In every row of the table the $p$-row is $(-3,-3,-3,-2)$.

| $q$-row | $r$-row | Required sign of $b$ after making the sign of $a$ positive | Sign choices |
|---|---|---:|---:|
| $(-1,-1,1,0)$ | $(-1,1,-1,1)$ | $-$ | 4 |
| $(-1,-1,1,1)$ | $(-1,1,-1,0)$ | $-$ | 4 |
| $(-1,-1,1,1)$ | $(-1,1,0,-1)$ | $-$ | 4 |
| $(-1,0,1,-1)$ | $(-1,1,-1,1)$ | either | 8 |
| $(-1,0,1,1)$ | $(-1,1,-1,1)$ | either | 8 |
| $(-1,1,-1,0)$ | $(-1,1,1,-1)$ | either | 8 |

Here “sign” means the factor $s_j$ in the identity $`D_j/e^2=s_j\mathop{\mathrm{Im}}\nolimits U_j`$ with $U_j$ the exact phase monomial in Section 2. This convention specifies the input to a further elimination using the signed magic equations.

## 1. Weights and the first inequalities

The Gaussian valuation matrix has rank three by [the lower bound](valuation-rank.md). The [three-block endpoint theorem](../audits/schwarz-p2qr.md) therefore leaves precisely one exceptional entry of magnitude $m=1$ or $2$ in the $p$-row. At least three entries of each row are extreme. Orient the first row negative by column switches, fix the first nonzero sign in each other row, and quotient by the corner swap, edge swap and interchange of the last two rows. The projective distinctness and orientation tests in [the weighted audit](../audits/schwarz-p2qr.md) give the same 134 combinatorial classes for each $m$. Indeed the distinguished magnitude differs from 3 and stays nonzero. A coherent triple makes the common-factor bound below at least $p^{2m}>3$.

The inequalities from the weighted audit extend to row exponents $(3,1,1)$. As there, nonvanishing of each projected triple sum and strictness in the triangle bound use the distinct absolute offsets. Write $t^k\parallel e$, $M=e/t^k$ and $h=k-|n|$ at an exceptional entry $n$. The exceptional offset is divisible by $t^{2h}$. At a corner, expanding inverses of the three aligned residual squares to first order modulo $\bar\pi^{2h}$ makes their signed second difference divisible by $\pi^{4h}$. The quotient height gives $t^{2k+4h}<2M^2$. At an edge the selected linear factor of the two residual corner roots is divisible by $t^{2h}$, giving $t^{4h}\delta<2M^2$, where $v_s(\delta)=2k_s-|n_{s,a}'-n_{s,b}'|$ in the corner orientations aligned at $t$. An edge-exceptional prime is $1\bmod8$.

For each omitted column take the three remaining indices with any relative choice of column signs. Let $j_i$ denote those three values in row $i$. The rational signed sum of the squared encodings is nonzero. Compare its common Gaussian divisors with its absolute value to get
```math
\prod_i p_i^{2\max(\min j_i,-\max j_i)}\lt K,\qquad
K=2\text{ for a corner omission and }3\text{ for an edge omission}.
```
For a coupled divisor comparison align one extreme triple. At another row $t$ its retained pair has equal extreme indices and its third term is exceptional. The common one-sided exponent in the residual sum is $2(k\pm n)$. Rationality of the quotient gives the same divisibility on the other side. Reducing at that other side to order $2h$ makes the exception vanish while the pair are units. After removing the pair's common factors the resulting two terms in the remaining prime $u=\gamma\bar\gamma$ have exponent $d=2|j_l-j_r|$. Their coefficients either have equal magnitudes or magnitudes $2,1$. The bounds in the audit now read
```math
t^{8h}<4u^d\quad\text{or}\quad 73t^{2h}<9u^d,
```
respectively. The second also forces $`t\ge17`$, and $`t\ge73`$ if $`4\mid d`$. For the skew bound let the coordinates of $`\gamma^d`$ be $`A,B`$. The norm of the two-term expression is $`9A^2+B^2`$ or $`A^2+9B^2`$, divisible by $`t^{2h}`$ and strictly below $`9u^d`$. The integer quotient is $`1\bmod8`$, and is either $`1\bmod3`$ or of 3-adic valuation two. Indeed $`d`$ is even, so one coordinate is odd and the other is divisible by four, while $`3`$ cannot divide both. The only positive integers below 73 that meet both conditions are $`1,9,25,49`$. A square would give rational squares $`1+v^2`$ and $`1+9v^2`$ for a nonzero quotient $`v`$ of the coordinates. This would give a positive square abscissa $`9v^2`$ on the [rank-zero curve <i>E</i><sub>+</sub>](rank-three-characters.md#elliptic-certificates), whose only positive abscissa is 3. For the prime floor the congruence makes $`\pm2`$ a $`d`$-th power modulo $`t`$. Since $`d`$ is even and $`t\equiv1\pmod4`$, this forces $`t\equiv1\pmod8`$. If $`4\mid d`$, direct fourth-power tests exclude both signs at 17 and 41.

Exact elimination of the three logarithms gives 5 classes for $m=1$ and 13 for $m=2$. Each branch includes four matrices where only the $p$-row is nonfull. The [single nonfull direction theorem](rank-three-one-direction.md) requires the larger primitive kernel magnitude to be at least 23. Direct cofactors give $2,2,3,3$ for $m=1$ and $5,5,6,6$ for $m=2$. This leaves one and nine classes respectively. These ten matrices, with eight signs each, are the entire input needed for the companion bivariate exclusion. The congruences in Sections 2 and 3 give a separate reduction from 80 sign cases to 36.

## 2. Congruences retaining the signs

For $p_i=\pi_i\bar\pi_i$ write $X_i=\pi_i^4/p_i^2$. Then $U_j=\prod_i X_i^{n_{ij}}$, with the signs $s_j$ defined above. Suppose $p_i=t$ has exception $o$. The three other columns have orientations $`\epsilon_j=\mathop{\mathrm{sgn}}\nolimits(n_{ij})`$. Orient all three to have a pole at $\bar\pi_i$. Then
```math
2i\epsilon_j s_jD_j
=e^2(U_j^{\epsilon_j}-U_j^{-\epsilon_j})
\equiv e^2 U_j^{\epsilon_j}\pmod{\bar\pi_i^{2h}}.
```
In fact the inverse term has valuation $4k$. The common leading factor from $t$ cancels in every ratio. Modulo $t^{2h}$ the three offsets equal a common unit times the corresponding entries of one row in the following table.

| Exception | $a$ | $b$ | $c$ | $d$ |
|---|---:|---:|---:|---:|
| $a$ | – | 1 | 1 | $-1$ |
| $b$ | 1 | – | 1 | 1 |
| $c$ | 1 | $-1$ | – | 2 |
| $d$ | 1 | 1 | 2 | – |

Write $b_j$ for the three multipliers in that row. For integers $l_j$ summing to zero, take the product of the three congruences to these powers. Choose $l_j$ to cancel a second row $v$, so that $\sum l_j\epsilon_j n_{vj}=0$. For entries $u,v,w$ of that oriented row the primitive weights are proportional to $(v-w,w-u,u-v)$. When the row is constant, all pair differences are available. In the one remaining phase $X$ this gives $X^E\equiv\sigma 2^B$, where the signed exponent $E$ is the corresponding weighted sum and $\sigma 2^B=\prod_j(\epsilon_j s_j b_j)^{l_j}$. Inversion can be used to take absolute exponents in the bounds below.

Write $X=(\gamma/\bar\gamma)^2$, $u=\gamma\bar\gamma$ and $f=|E|>0$. For $|B|=1$ the same skew norm bound gives $73t^{2h}<9u^{2f}$. For $B=0$, $t^{2h}$ divides the imaginary coordinate of $\gamma^{2f}$ if $\sigma=1$, or the real coordinate if $\sigma=-1$. The conjugate congruence supplies the conjugate prime. All coordinates and factors used below are nonzero by Gaussian unique factorization.

* In both cases the axis bound gives $t^{4h}<2u^f$ by factoring the corresponding coordinate of $(\gamma^f)^2$.
* If $f$ is even and $\sigma=1$, write $A+iB'=\gamma^{f/2}$. Then $t^{2h}$ divides one of $A,B',A-B',A+B'$ since the imaginary coordinate of its fourth power is $4AB'(A-B')(A+B')$ and no two factors share an odd prime away from $u$. Hence $t^{8h}<4u^f$.
* If $3\mid f$, put $A+iB'=\gamma^{2f/3}$, $C=u^{f/3}$. The two coordinates of its cube factor as $A(C-2B')(C+2B')$ and $B'(2A-C)(2A+C)$. In either product a common prime of two factors must divide $2\cdot3u$, by $A^2+B'^2=C^2$. Since $t\ge5$ and $t\ne u$, the entire $t^{2h}$ divides a single factor. Each has absolute value below $3C$, giving $t^{2h}<3u^{f/3}$.

## 3. Exact enumeration

The [checker](../code/check_p3qr.py) uses integer Fourier–Motzkin elimination on logarithms as in the weighted audit. It applies the signed bounds to each of the eight choices with $s_a=1$. For $m=1$ all eight choices in the last class give contradictions. For $m=2$ there are four additional finite sign cases with first row $(-3,-2,-3,-3)$ and other rows $(-1,-1,0,1),(-1,1,1,-1)$. Adding $p\ge16$ or $q\ge182$ separately gives a contradiction in each. Setting $p=5$ or $13$ and fixing each possible prime $q\equiv1\pmod8$ through 181 also gives a contradiction, even allowing real $r$. The surviving classes and signs are those in the table.

## 4. Three prime powers with scaled rows

The same table holds with $e=P^3QR$ for $P=p^a,Q=q^b,R=r^c$ with distinct underlying primes and positive integers $a,b,c$, provided each Gaussian row is an integer multiple by $a,b,c$, respectively, of a row with the indices allowed above. In particular the two exponent-one rows after scaling must each be full or have a balanced exception. If all rows are balanced or extreme the endpoint theorem applies directly. In the two intermediate cases rank and kernel coefficients are unchanged by row scaling, so the cofactor checks above still exclude the four full/full matrices in each branch.

To see the transfer, replace every phase base by $X_P=(\pi_p/\bar\pi_p)^{2a}$ and likewise for $Q,R$. Pole orders, common exponents, and orders of the vanishing offsets at $p$ are all multiplied by $a$, and similarly at the other primes. Thus a bound with divisor $t$ and modulus $t^{2h}$ has exactly the same form for $t=P,Q$ or $R$. In the one-variable comparisons $\gamma$ is now a power of a Gaussian prime with norm the corresponding base $u$. It remains primitive and both coordinates cannot vanish modulo any distinct divisor prime. Every axis factorization uses that the divisor is a power of **one** prime, and the coprimality arguments therefore put its full power in the selected factor. The skew quotient still divides by the square $t^{2h}$ and has the same local tests at 2 and 3. The prime floors apply to the underlying prime and hence to the base. Finally $P\le15$ implies $P=5$ or $13$, and an edge-exceptional $Q\le181$ has underlying prime at least 17 and must itself be prime. The finite check is unchanged. These hypotheses specify a local-index pattern when the exponents exceed $(3,1,1)$.

Run `python3 code/check_p3qr.py`. The function `unsigned_survivors(m)` returns the one or nine matrices input to the 80 bivariate systems, and `survivors(m)` returns the six matrices with 36 signs from the separate reduction.
