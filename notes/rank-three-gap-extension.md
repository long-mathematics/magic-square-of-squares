# Equal pairs of weights and effective finiteness away from equality

**Theorem.** Let $M,M,N,N$ be the magnitudes in a primitive relation on the Gaussian valuation columns, with $N>M>0$. Suppose all nonextreme entries occur in a single column. Then
```math
1\lt N/M\le 6/5.
```
The [finite calculation through <i>N</i>=22](rank-three-one-direction.md#3-a-finite-calculation-valid-at-all-center-heights) independently excludes the boundary $`(N,M)=(6,5)`$. Hence the inequality is strict. Moreover, **for each fixed rational $`\epsilon>0`$ there is an effective finite list of primitive squares in this class with $`N/M\ge1+\epsilon`$**, even allowing both weights to vary.

The argument imposes no condition on the number of primes with a nonextreme entry or the sizes of their exponents. It does not cover two distinct exceptional columns.

## 1. A stronger denominator estimate

Use the [common sign for the square root](rank-three-pairs.md#7-an-effective-procedure-for-a-single-exceptional-column) and the [gap through 4/3](rank-three-gap.md). Write $`g=N-M`$, $`T_j=T_j(z)`$ and $`w^2=\Delta(z)`$, where $`z=(q+q^{-1})/2`$ for a square $`q`$ on the rational circle. Thus $`0<|z|<1`$. Put $`D=\mathop{\mathrm{den}}\nolimits(z)>0`$. This is an odd square supported on primes $`1\bmod4`$, so $`D\ge25`$.

At an exceptional prime $p^k\parallel e$, the two lighter columns are aligned after orienting the relation. Their normalized phases have absolute Gaussian valuations $2k$ and their product is $q^{\pm N}$. Since $2z=q+q^{-1}$, it follows that
```math
N v_p(D)=4k.
```
Thus **odd $N$ forces $D\ge625$**, since $D$ is then a fourth power.

Let $R$ be the polynomial part of a square root of $\Delta$ at infinity, of degree $N$. Let $b$ be a power of two clearing its coefficients. Write $H=\Delta-R^2$ and $h=\deg H<N$. The [odd zeros of the discriminant](rank-three-pairs.md#2-finiteness-for-the-aligned-case) ensure $H\ne0$. At $p^j\parallel D$, choose the common sign so $v_p(w+R)=-Nj$. Then $v_p(H(z))\ge-hj$. Factoring $H$ gives the integer divisibility
```math
D^{N-h}\mid b(w-R).
```
If $p$ also divides the leading coefficient of $H$, the lower bound on $v_p(H(z))$ improves by at least one. All these coefficients are dyadic, so divisibility at odd primes is unambiguous.

Below, once $w=R$ is forced, the rational root theorem excludes the possibility whenever no square of a prime $1\bmod4$ divides the leading coefficient of $H$. Clearing powers of two and converting the leading Chebyshev term to an ordinary monomial do not change this test.

## 2. The remaining interval above 6/5

By the preceding gap result we need only consider $6/5<N/M<4/3$, or equivalently $4g<N<6g$. In all computations use $2T_iT_j=T_{i+j}+T_{|i-j|}$.

### Aligned placements

Write $\Delta=a^2T_N^2+B T_M^2-1$ with $(a,B)=(1,4)$ or $(2,1)$. Put
```math
\beta=\frac{B}{2a},\qquad \gamma=-\frac{\beta^2}{2a},\qquad
R=aT_N+\beta T_{N-2g}+\gamma T_{N-4g}.
```
The last term cancels the contribution of degree $2N-4g$. The leading candidates for $H$ have degrees $2N-6g$ and $4g$ and Chebyshev coefficients $-\beta\gamma$ and $-a\gamma$, respectively. The remaining terms have degrees at most $\max(2g,2N-8g)$, strictly smaller than the largest candidate. Both candidates are below $N$ and even. The coefficients are $4,2$ or $1/256,1/32$, adding at a tie, so the leading coefficient passes the rational root test of Section 1.

When $N$ is even the gap $N-h$ is at least two, and when $N$ is odd we already have $D\ge625$. Thus $D^{N-h}\ge625$ in either case. Taking $b=64$ works for both placements, and
```math
64|w-R|\le64(2+a+|\beta|+|\gamma|)\le448<625.
```
This forces $w=R$, a contradiction.

### Mixed placements

Write $x=\sigma T_N$, $y=\tau T_M$ with signs $\sigma,\tau$, so $\Delta=(x-y+1)^2+4(1+x)(1-y)$. Use
```math
R_4=x-3y+3-4\sigma T_{N-2g}-12\tau T_{N-3g}-44\sigma T_{N-4g}.
```
The first four positive-frequency coefficients through $N-3g$ come from the earlier gap proof. The term $-44\sigma T_{N-4g}$ cancels the contribution at degree $2N-4g$. Use the following choices for $R$. The last two columns give the candidate leading terms of $H$, adding their coefficients in a tie.

| Range | $R$ | First term | Second term |
|---|---|---|---|
| $4g<N<5g$ | $R_4$ | $-180\sigma\tau T_{2N-5g}$ | $44T_{4g}$ |
| $5g<N<6g$ | $R_4-180\tau T_{N-5g}$ | $-788T_{2N-6g}$ | $180\sigma\tau T_{5g}$ |

To see the degree comparison, for $l=4$ or 5 the terms from sums of frequencies above $2N-(l+1)g$ cancel by construction. The first remaining sum has coefficient $-(3\cdot44+4\cdot12)\sigma\tau$ for $l=4$, or $-(3\cdot180+4\cdot44+12^2/2)$ for $l=5$. The largest difference is $lg$, from the first and last positive frequencies. The remaining terms involving the constant have degrees at most $N-g$ since the term of degree $N$ cancels. This is strictly below $2N-(l+1)g$ for $N>lg$.

The ties give $-136,224$ or $-608,-968$. The factor $11^2$ in $968$ is harmless since $11\equiv3\pmod4$. At $N=5g$ we have $(N,M)=(5,4)$ by coprimality. Take $R=R_4-90\tau$. Expansion gives degree 4 with Chebyshev coefficient $-744+12\tau$. All the indicated leading coefficients pass the rational root test.

In all rows $w,R$ are odd at 2, so $2D^{N-h}\mid w-R$. We claim $|w-R|<250$. Certainly $|w|<5$, as $|x|,|y|<1$. For the first row and the separate $5:4$ case the triangle inequality suffices. For the second row write $z=\cos\theta$, $u=\sigma\tau e^{-ig\theta}$. The first four positive-frequency terms form the real part of
```math
\sigma e^{iN\theta}(1-3u-4u^2-12u^3).
```
The cubic has modulus at most 18 since, with $`c=\mathop{\mathrm{Re}}\nolimits u`$,
```math
18^2-|1-3u-4u^2-12u^3|^2=2(1-c)(109+16c-48c^2)\ge0.
```
Hence $|R|\le18+44+180+3=245$.

The only possibility with $2D^{N-h}<250$ is $D=25$ and $N-h=1$, since the next possible denominator is at least $13^2$. Then $N$ is even, hence $h$ odd. In the first row this selects $2N-5g$, and in the second it selects $5g$. Both leading coefficients are divisible by 5. Thus the extra factor of 5 in Section 1 gives $250\mid w-R$. In every case $w=R$, again impossible.

The [exact checker](../code/check_rank_gap_extension.py) verifies the cubic modulus identity and the expansions, leading coefficients and exceptional divisibilities on all coprime pairs in this interval through $N=150$. The argument above holds without a cutoff.

## 3. Effective finiteness as the weights vary

Fix $\epsilon>0$ rational and suppose $N/M\ge1+\epsilon$. The ratio
```math
N/g=1+M/g\le 1+1/\epsilon
```
is bounded. By Section 2 we may assume $N/g\ge6$. If $g=1$ there are only finitely many weights and the [fixed-ratio algorithm](rank-three-pairs.md#7-an-effective-procedure-for-a-single-exceptional-column) applies. Otherwise $\gcd(N,g)=1$ implies that $k=\lfloor N/g\rfloor$ satisfies $kg<N<(k+1)g$. Only finitely many $k$ arise.

### Finitely many coefficient patterns

For a fixed $k$, compute the coefficients $c_j$ of the indicated formal square root through $j=k$. Choose $c_0=a$ for the aligned case and $c_0=\sigma$ for the mixed case.
```math
\begin{array}{c|c|c}
 & (\sum_{j\ge0} c_j s^j)^2 & R(z)\\ \hline
\text{aligned} & a^2+B s^2 & \sum_{j=0}^k c_j T_{N-jg}(z)\\[0pt]
\text{mixed} & 1-6\sigma\tau s+s^2 & 3+\sum_{j=0}^k c_j T_{N-jg}(z)
\end{array}
```
Indeed in $R^2$ the sums of positive frequencies give all terms of degree at least $N$ from the quadratic part of $\Delta$. Their coefficients at $2N-jg$, $0\le j\le k$, are half the corresponding series coefficients by the product formula. All differences have degree at most $kg<N$. The added constant in the mixed case matches the term $6x$ at degree $N$. Thus $R$ is the required polynomial part. The finitely many coefficients are dyadic and independent of $N,M$ within this range of $k$.

In particular $b$ and $|b(w-R)|$ are bounded effectively in terms of $k$ and the placement. Write $j_0=b(w-R)$. If $j_0\ne0$, Section 1 bounds $D$ by $|j_0|$. If $j_0=0$, expand $H$ in the Chebyshev basis. The coefficients before collecting equal frequencies come from a fixed finite list with bounded length, so all possible sums of them give a computable finite list. The polynomial $H$ is nonzero by the odd-zero argument. By the rational root theorem the odd denominator $D$ divides the odd part of the numerator of one of those nonzero sums, since the leading term of a Chebyshev polynomial changes it only by a power of two. This also applies if $H$ is constant, when a nonzero constant gives no root.

Consequently there are only finitely many triples $(j_0,z,q)$. They can be enumerated using $|z|<1$, the bound on $D$ and $q+q^{-1}=2z$, retaining only phases that are rational circle squares.

### Reducing the weights to finitely many lines

For a fixed triple expand
```math
\Delta(z)-(R(z)+j_0/b)^2=0
```
using $2T_i(z)=q^i+q^{-i}$. After combining equal linear forms and removing zeros this has the shape
```math
\sum_i d_i q^{a_i N+b_i M}=0
```
with fixed nonzero rational $d_i$ and distinct integer pairs $(a_i,b_i)$. If the formal expansion were empty it would give a square identity for the discriminant as a Laurent polynomial in $q$ for every pair in this range, contrary to the odd zeros in the [equal-pair proof](rank-three-pairs.md). A single term gives no solution.

Choose a Gaussian prime over a divisor of $D$ at which $q$ has negative valuation. In a vanishing sum the smallest valuation occurs at least twice. Thus for some pair $i\ne j$ we have
```math
(a_i-a_j)N+(b_i-b_j)M=\frac{v(d_j)-v(d_i)}{v(q)}.
```
This is a computable finite list of affine lines. A line with only a bounded intersection with the allowed cone can be handled immediately. Otherwise parametrize its integer points as
```math
(N,M)=(n t+c,m t+d)
```
with coprime positive integers $n>m$ pointing along the unbounded ray. The ratio $n/m$ belongs to $[1+\epsilon,6/5]$.

### No identity on an unbounded line

With $Q=q^t$, the two cosines now use $\lambda Q^n$ and $\mu Q^m$ with $\lambda=q^c$, $\mu=q^d$. We show that the shifted discriminant is not a square as a Laurent polynomial in $Q$. This ensures that the specialized equation is nonzero, regardless of the shift $j_0/b$.

For aligned pairs take $Q$ on the complex unit circle. The discriminant is positive at every maximum of the squared corner cosine and negative at some zero of the corner cosine. Indeed, for every such zero to be a zero of the edge sine, the corner frequency would have to divide the edge frequency by comparing successive zeros. This is impossible because $n,m$ are coprime and both exceed one. A sign change gives a zero of odd multiplicity.

For mixed pairs a large Fourier coefficient suffices. Write $l=n-m$, $U=\sigma\lambda$, $V=\tau\mu$, so $|U|=|V|=1$. If a Laurent polynomial $W$ squared to the shifted discriminant, its highest degree would be $n$. Choose its sign so its leading coefficient is $U/2$. Above degree $n$, the discriminant
```math
x^2-6xy+y^2+6x-6y+5
```
has exactly the terms of
```math
\frac{U^2Q^{2n}}4(1-6s+s^2),\qquad s=(V/U)Q^{-l},
```
since negative frequencies of either cosine can only produce lower degrees. As $3l<n$, comparison of coefficients at infinity forces
```math
W=\tfrac12 UQ^n\left(1-3s-4s^2-12s^3+O(Q^{-4l})\right)
```
through degree $n-3l$ (here $6l\le n$). In particular the Laurent coefficient of $Q^{n-3l}$ has magnitude **6**. On $|Q|=1$, the cosines are real with magnitude at most 1, so $0\le\Delta\le25$ and $|W|\le5$. Every Laurent coefficient is a Fourier average on this circle and has magnitude at most 5, a contradiction.

Finally, on each line the nonzero Laurent equation in $Q$ has finitely many roots. Clearing its Laurent denominator and factoring over $\mathbb Q(i)$ lists the possible nonzero roots in that field. Their valuations at the chosen Gaussian prime recover $t=v(Q)/v(q)$, which can be tested directly. The [two quadratic forms](rank-three-pairs.md#1-two-determinant-tests) then give finitely many candidates for the normalized offsets, allowing the original square conditions to be checked. This gives the asserted effective finiteness away from equal weights.

The [same checker](../code/check_rank_gap_extension.py) tests the polynomial-part construction for 168 additional choices of weights and placement, including all six discriminant forms. It also verifies the coefficient giving the Fourier contradiction. The general proof uses the series comparison, independently of that sample.
