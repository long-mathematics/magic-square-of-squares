# A uniform gap for two pairs of weights

**Theorem.** Suppose a primitive rank-three relation has magnitudes $M,M,N,N$ with $N>M>0$. If all nonextreme entries of the Gaussian valuation matrix occur in one column, then
```math
\boxed{1\lt N/M<4/3.}
```
There is no restriction on the number of primes in this column or the size of their exponents. This strengthens the [effective per-ratio argument](rank-three-pairs.md#7-an-effective-procedure-for-a-single-exceptional-column) by giving an exclusion for an infinite range of ratios at once.

We use that note's notation for the circle coordinate $z$, Chebyshev polynomials $T_j=T_j(z)$ and discriminant $\Delta$. The letters $M,N$ here denote the **weights**, ordered independently of the placement of the pairs. They are coprime. The endpoint theorem excludes the case with no exception. The boundary ratios $4/3$ and $2$ are already excluded by [the pair argument](rank-three-pairs.md) and [the endpoint theorem](rational-points.md) respectively. In the latter case a weight-one exception is impossible and a weight-two exception can only be zero.

## A denominator test

Write $D$ for the denominator of $z$ in lowest terms. The phase with real part $z$ is a square on the rational circle. At every prime in its denominator the exponent of $D$ is the absolute Gaussian valuation of the phase and is even. Thus $D$ is an odd square supported on primes $1\bmod4$. It exceeds one since $0<|z|<1$, so $D\ge25$.

We will exhibit a polynomial $R$ with dyadic coefficients, of degree $N$, matching the leading square root of $\Delta$ and satisfying $\deg(\Delta-R^2)<N$. Its leading coefficient is a signed power of two. By [the common-sign computation](rank-three-pairs.md#7-an-effective-procedure-for-a-single-exceptional-column) we may choose a single square root $w$ of $\Delta$ so $w/R\equiv1$ at all primes of $D$. Consequently $v_p(w+R)=-Nv_p(D)$ there. Factoring $\Delta-R^2$ proves that $D$ divides $b(w-R)$ in the integers, where $b$ is a power of two clearing the coefficients of $R$. At other odd primes integrality is automatic, and $w$ is integral at two since $z$ is. We use $|T_j|\le1$ throughout.

## Aligned pairs

Write $\Delta=A T_N^2+B T_M^2-1$ with $(A,B)=(4,1)$ or $(1,4)$. Thus $|w|\le2$. For $N>2M$ put $R=\sqrt A T_N$. Then $|w-R|\le4<D$, forcing equality. But $B T_M^2=1$ is impossible, since $|T_M|<1$ and $T_M$ is odd at two.

For $4M/3<N<2M$ put $d=2M-N$ and
```math
R=\sqrt A T_N+\frac{B}{2\sqrt A}T_d.
```
Using $2T_iT_j=T_{i+j}+T_{|i-j|}$ gives
```math
\Delta-R^2=B/2-1-(B/2)T_{2(N-M)}-\frac{B^2}{4A}T_d^2.
```
Both positive degrees are below $N$. With $b=4$ we have $4|w-R|\le20<D$. Hence the remainder vanishes. Its leading coefficient has no odd prime square divisor after clearing powers of two. Indeed either a single term leads, or the degree tie gives Chebyshev coefficient $-B/2-B^2/(8A)$, equal to $-17/32$ or $-4$. The rational root theorem contradicts the form of $D$.

## Mixed pairs

Use $x=\sigma T_N$, $y=\tau T_M$ with $`\sigma,\tau\in\{1,-1\}`$. We have $|w|\le5$. Start with
```math
R_0=x-3y+3,\qquad \Delta-R_0^2=-4(2y-1)(y-1).
```
For $N>2M$ this suffices since $|w-R_0|\le12<D$ and neither factor can vanish.

Now $4M/3<N<2M$. Put $d=2M-N$ and $R_1=R_0-4\sigma T_d$. Direct multiplication gives
```math
\Delta-R_1^2=-8+12\tau T_M+4T_{2(N-M)}-24\sigma\tau T_dT_M+24\sigma T_d-16T_d^2.
```
* For $3M/2<N<2M$ take $R=R_1$. The highest degree is the larger of $2(N-M)$ and $3M-N$, both below $N$. The leading Chebyshev coefficient is $4$, $-12\sigma\tau$ or their sum in a tie.
* For $N/M=3/2$, necessarily $(N,M)=(3,2)$. Take $R=R_1-6\tau$. The remainder is quadratic with leading coefficient $-104$ for $\tau=-1$ and $-56$ for $\tau=1$.
* For $4M/3<N<3M/2$ put $e=3M-2N$ and $R=R_1-12\tau T_e$. The added cross term $24\tau xT_e$ cancels the term of degree $3M-N$. The new highest degree is the larger of $4M-2N$ and $3N-3M$, both below $N$. The first has Chebyshev coefficient $-44$ from $-16T_d^2-72T_MT_e$, and the second has $12\sigma\tau$ from $24\tau xT_e$. In a tie the sum is $-32$ or $-56$.

In each case $w$ and $R$ are odd at two, so $2D$ divides $w-R$. Yet $|w-R|\le5+7+4+12=28<2D$. The remainder must vanish. Every displayed leading coefficient has squarefree odd part, and $T_j$ has leading coefficient $2^{j-1}$ for $j>0$. This again contradicts the rational root theorem.

The [exact checker](../code/check_rank_gap.py) tests the displayed Chebyshev expansions, degrees and leading coefficients on coprime weights through 80. The degree comparisons above apply without this cutoff.
