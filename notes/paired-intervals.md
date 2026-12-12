# A uniform restriction on paired valuation weights

**12 December 2026 · Proposed proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Checker](../code/check_paired_intervals.py) · [Integer coefficients](../code/paired_intervals.json)

**Theorem.** Suppose a primitive square has a Gaussian valuation relation with coprime absolute weights $M,M,N,N$ where $0<M<N$, and every nonextreme entry occurs in the same column. Put $g=N-M$. Then

```math
N\ge101g,\qquad g^2<4N.
```

In particular, if the Gaussian valuation matrix has rank three with just [one nonfull direction](rank-three-one-direction.md#2-rank-three-forces-paired-coefficients), **every prime with that direction occurs to exponent at least 51 in the center root**. Indeed the cited argument gives paired weights, forces $N\mid 2k$ at each such prime $p^k\parallel e$, and gives exceptional magnitude $k(1-2g/N)\ge99k/101$. With $N$ odd one even has $k\ge101$.

The [Wronskian argument](paired-wronskian.md) uses this estimate to bound the weights and center even near equality. Both arguments require that the exceptions occur in just one heavy column.

## 1. The square root to approximate

We use the [two determinant tests](rank-three-pairs.md#1-two-determinant-tests), their [common choice of sign](rank-three-pairs.md#7-an-effective-procedure-for-a-single-exceptional-column) and the [earlier gap through 6/5](rank-three-gap-extension.md). Thus $N/g\ge6$. Write $q$ for the rational circle square in those tests, $z=\mathrm{Re}(q)$ and $D$ for the positive reduced denominator of $z$. We have $0<|z|<1$, and $D\ge25$ is an odd square supported on primes congruent to 1 modulo 4. In particular $q$ has infinite order.

Order the pair cosines with the lighter pair first. Put $X=\sigma q^N$, $s=\rho q^{-g}$ with signs $\sigma,\rho$, and $2x=X+X^{-1}$, $2y=Xs+(Xs)^{-1}$. In the two aligned cases both signs can be taken positive. For the mixed case allow all four choices. There must be a rational $W$ with $|W|\le10$ satisfying the corresponding equation below. It is twice the signed square root in the determinant test.

**Mixed pair.** Here $F(s)^2=1-6s+s^2$ and $G(s)=6(1-s)/F(s)$.

```math
W^2=4(x^2-6xy+y^2+6x-6y+5).
```

**Light edges.** Here $F(s)^2=1+4s^2$ and $G(s)=0$.

```math
W^2=4(x^2+4y^2-1).
```

**Light corners.** Here $F(s)^2=4+s^2$ and $G(s)=0$.

```math
W^2=4(4x^2+y^2-1).
```

Use $F(0)>0$. For each $p^d\parallel D$, take the Gaussian place at which $q$ has valuation $-d$. The common-sign result allows **one global choice** of $W$ such that $W/X$ reduces to $F(0)$ at every such place. This step uses the single exceptional column. All other finite primes outside $D$ see integral $W$ by its square equation.

At the chosen place write $O_p(j)$ for a term of valuation at least $jd$. Then

```math
W=XF(s)+G(s)+O_p(N-g).
```

Indeed the series coefficients are dyadic by recursion, so both series converge at $s$ here. In the square the $X^2$ and $X$ terms match exactly. What remains has valuation at least $-gd$, since the constant part in $X$ uses at worst $s^{-1}$ and $N\ge6g$. The sum of the two square roots being compared, $W+XF+G$, has valuation $-Nd$. Factoring the difference of squares gives the claim.

## 2. One certificate for an interval of ratios

Fix $h=\lfloor N/g\rfloor$. We use a symmetric Laurent polynomial $A(s)=\sum_{i=-r}^r a_{|i|}s^i$ with integral coefficients, and an integer $k\ge1$ with $r\le h-k-2$. Here $k$ measures precision, independently of any center exponent. The [data](../code/paired_intervals.json) store only $k$ and the list of coefficients starting at $a_0$. Write $[j]$ for extraction of the coefficient of $s^j$.

Require the following cancellations.

```math
[j](AF)=0 \qquad (h-k\lt j\le h+k),
```

```math
[j](AG)=[-j](AG) \qquad (1\le j\lt k).
```

Keep the terms of $AF$ through exponent $h-k$ as $P$. Form $R$ from the nonpositive powers of $AG$ by reflecting its strictly negative powers to positive powers as well. Check that $P,R$ have integral coefficients. Set

```math
B=XP(s)+X^{-1}P(s^{-1})+R(s).
```

Then $AW-B$ is rational by conjugation. At a chosen place above $D$, the omitted terms of $XAF$ start at valuation at least $((h+k+1)g-N)d\ge kgd$. The reflected term $X^{-1}P(s^{-1})$ has valuation at least $(N-(h-k)g)d\ge kgd$. The second cancellation gives the same bound for $AG-R$. Also $N-g-rg\ge kg$. Consequently

```math
AW-B\in D^{kg}\mathbf Z.
```

With $\lVert\cdot\rVert_1$ denoting the coefficient one-norm, the checker verifies

```math
10\lVert A\rVert_1+2\lVert P\rVert_1+\lVert R\rVert_1\lt C^k,
```

where $C=25^6$ for light corners and $C=25^4$ otherwise. Since $|X|=|s|=1$, if $D^g\ge C$ then $AW=B$ for every certified multiplier.

### Excluding equality

Compute $H=A^2W^2-B^2$ as a Laurent polynomial in $X,s$ using the formulas in Section 1. A term $X^i s^j$ becomes $\sigma^i\rho^j q^{iN-jg}$. If the resulting polynomial is nonzero and vanishes at $q$, its leading coefficient is divisible by $D$. Indeed at each chosen place all other powers are separated from the highest by at least $d$ in valuation.

Only $-2\le i\le2$ occurs. The ordering of the exponents can change only at fractions $N/g$ of reduced denominator at most four. The checker considers each such boundary in $[h,h+1)$ and a midpoint of each intervening interval. At a tie it combines coefficients before taking the leading term, using zero for an identically zero polynomial. For each placement and sign choice, the gcd across the certificates is nonzero and has no square divisor $p^2$ for any prime $p\equiv1\pmod4$. This contradicts divisibility by $D$.

### The remaining small denominators

For $D^g<C$ it suffices to take $1\le g\le5$. A rational square root of $q$ gives a primitive Pythagorean triple. Up to sign,

```math
D=(u^2+v^2)^2,\qquad z=(D-8u^2v^2)/D
```

with $u>v>0$ coprime of opposite parity. The numerator is coprime to $D$, and $u<125$. Both signs of $z$ are covered because negating $z$ multiplies each Chebyshev polynomial by its parity sign. For $6g\le N<101g$ with $\gcd(N,g)=1$ the integer recurrence for $D^jT_j(z)$ checks all three discriminants after clearing square denominators.

Run `python3 code/check_paired_intervals.py` with Python 3.10 or later. The 95 intervals from $h=6$ through $100$ use 537 multipliers. All 6,840 leading coefficient checks pass, and none of 287,850 small-denominator tests gives a square. This proves $N\ge101g$. Lattice reduction helped find the coefficients. Verification uses only integer and rational arithmetic in the standard library.

## 3. A bound that continues beyond the computed intervals

Here we use a short asymmetric truncation. In the mixed case take $L=g$, and in the aligned cases take $L=2g$, since only even powers occur in $F$. Set $j=\lfloor N/L\rfloor$, $\ell=N-jL$. The expansion in Section 1 becomes

```math
W=c_*+\sum_{i=0}^{j+1} c_i q^{N-iL}+O_p(L),
```

where $c_*=6$ in the mixed case and zero otherwise. The $c_i$ are the coefficients of $\sigma F(\rho t)$ in powers of $t$ or $t^2$ as appropriate. None vanishes. Indeed in the mixed case the coefficients of $\sqrt{1-6t+t^2}$ after the constant start with $-3,-4$ and stay negative by comparing the coefficients of the square. The aligned cases are binomial series.

If $\ell=0$ or $2\ell=L$, then $L\mid 2N$ and coprimality gives $g\le2$, so the claimed bound follows from $N\ge101g$. Otherwise put $u=\min(\ell,L-\ell)>0$ and

```math
E=W-c_*-\sum_{i=0}^{j}c_i(q^{N-iL}+q^{-N+iL}),
```

```math
E'=E+c_jq^{-\ell}-c_{j+1}q^{\ell-L}.
```

At the chosen places $E=O_p(u)$ and $E'=O_p(L)$. The second estimate follows because the next reflected term has exponent $-\ell-L$. The rational number $E$ and the Gaussian rational $E'$ cannot both vanish, since $q^{L-2\ell}$ is nonreal. Moreover $\overline{E'}=O_p(-(L-u))$. If $u\ge L/3$, take a nonzero member of $E,E'$. Its Gaussian norm has valuation at least $ud$.

If $u<L/3$, take $E+c_jq^{-\ell}$ when $\ell=u$, and $E-c_{j+1}q^{\ell-L}$ otherwise. This number is nonreal. Its valuation is at least $(L-u)d$ and the conjugate has valuation at least $-ud$. Its norm therefore has valuation at least $(L-2u)d$.

In all cases we have a nonzero number whose norm gains at least $Ld/3$. Clear the coefficient denominators by $b=16^{j+1}$ for light corners and $b=1$ otherwise. All terms are then integral away from $D$. For the selected number $Z$, its scaled norm is a positive rational integer and

```math
D^{L/3}\le |bZ|^2.
```

For mixed pairs $|bZ|\le 7^{j+2}$. In detail, for the unsigned argument the coefficients $f_i$ of $F$ satisfy $(i+1)f_{i+1}=(6i-3)f_i+(2-i)f_{i-1}$ for $i\ge1$ by differentiation. Hence $|f_i|\le7^i$, and $16+3\sum_{i=0}^{j+1}7^i\le7^{j+2}$. For the aligned pairs $|bZ|\le16^{j+2}$. Indeed $|W|\le4$, the coefficients of $\sqrt{1+4t}$ are integral of magnitude at most $4^i$, and those of $\sqrt{4+t}$ have magnitude at most $2/4^i$ and denominator dividing $16^i$. These binomial estimates follow from $\binom{1/2}{i}=(-1)^{i-1}2\binom{2i-2}{i-1}/(i4^i)$ for $i>0$.

Finally $D\ge25$. In the mixed case $7^8<25^5$ gives $g^2<(15/4)(N+2g)<4N$. In the aligned cases $16<25$ gives $4g^2<6(N+4g)<7N$. This proves the uniform bound.
