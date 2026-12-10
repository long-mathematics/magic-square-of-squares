# Additional arithmetic restrictions on the mixed 1122 curves

**Research note · 8 December 2026.** This note strengthens the necessary conditions in [the finiteness theorem](rank-three-finiteness.md). Its arguments are supplementary. The later [rational-point calculations](rational-points.md) exclude all admissible lifts without requiring the height search.

Use the [normalized angles](rank-three-characters.md) and choose the corner and edge of weight one as $a,c=a+b$. Put $d=a-b$. In order $a,c,b,d$ the signed relation has weights $(1,\sigma,2r,2s)$ with $`\sigma,r,s\in\{\pm1\}`$. Let $R_j=\cos\theta_j$ for each offset $j$. Use $A=R_a,\ C=\sigma R_c,\ B=rR_b,\ D=sR_d$. Thus the four phases with these real parts and unchanged imaginary parts have all-positive relation magnitudes, since negating a real part sends a phase to its negative conjugate. The extra minus signs are allowed for valuation calculations.

By [row classification](rank-three-primes.md), 1122 never allows intermediate exponents. Write the four possible groups of prime powers as follows. A missing group has product 1.

| Product | $a$ | $c$ | $b$ | $d$ |
|---|---:|---:|---:|---:|
| $X$ | 1 | −1 | −1 | 1 |
| $Y$ | 1 | −1 | 1 | −1 |
| $P$ | 1 | 1 | −1 | 0 |
| $Q$ | 1 | 1 | 0 | −1 |

The rows are normalized and shown up to overall sign. Rank three needs at least three groups.

## Two products with controlled denominators

For $g=\pm1$ put
```math
J_g=(A+gB-gD)(C+2gB-gD).
```
The factors come from $a-b-d=0$ and $c-2b-d=0$, with real parts individually negated by replacing a phase by its negative conjugate. Neither factor can vanish by the [equal-length argument](gaussian-descent.md#3-obstruction-to-deleting-a-common-layer). We have $|J_g|<12$.

For $g=1$, the first factor uses orientations $(+,-,+)$ on $(a,b,d)$ in the first relation, and the second uses $(+,-,+)$ on $(c,b,d)$ in the second. At $X$ the first triple is aligned, at $Y$ the second is aligned. Hence the first factor has valuation at least $2k$ at each $p^k\parallel X$, the other at least $-2k$, and conversely at $Y$. Here we use that each sum is real and the aligned phases all have valuation $2k$ at the same Gaussian prime. At $P$ both triples use two aligned extremes and the zero coordinate, giving nonnegative valuations. There are no other denominator primes except those of $Q$. For $g=-1$ the roles of $X,Y$ and $P,Q$ interchange. Thus
```math
Q=1\Longrightarrow J_1\in\mathbb Z,\qquad
P=1\Longrightarrow J_{-1}\in\mathbb Z.
```

All $R_j\equiv1\bmod32$ because the sines are multiples of eight and $R_j\equiv1\bmod4$. In either integral case put $U=gr,\ V=gs$. Then
```math
J_g\equiv J_0^*=(1+U-V)(\sigma+2U-V)\pmod{32}.
```
Since $`|J_0^*|\le12`$ the congruence is an equality over the integers.

## The branch with $\sigma=-1$ needs all four groups

Suppose one of $P,Q$ is absent and take the corresponding $g$. Write $m=\min(v_2(a),v_2(b))\ge3$. Take imaginary parts in the exact normalized phase identity of weights $(1,-1,2r,2s)$, using conjugates for negative powers. Every term with at least three sines has valuation at least $3m$. Replacing a cosine by 1 in a one-sine term costs at least $3m-1$. This gives
```math
2s a+(-1+2r-2s)b\equiv0\pmod{2^{3m-1}}.
```
The coefficient of $b$ is odd. Thus $v_2(a)=m$ and $t=b/a\equiv t_0=2s/(1-2r+2s)\bmod 2^{2m-1}$.

Now $R_j=1-j^2/2$ modulo $2^{4m-3}$ by squaring $R_j-1$. Expanding the product gives
```math
J_g-J_0^*\equiv -a^2 K(t_0)/2\pmod{2^{4m-3}},
```
where
```math
\begin{aligned}
K(t)={}&(1+Ut^2-V(1-t)^2)(-1+2U-V)\\[0pt]
&+(1+U-V)(-(1+t)^2+2Ut^2-V(1-t)^2).
\end{aligned}
```
Substituting all eight signs $(r,s,g)$ gives $`v_2(K(t_0))\in\{1,2\}`$. The right side therefore has valuation at most $2m+1<4m-3$, contradicting equality. Hence $P,Q>1$.

The [two-column comparison](rank-three-primes.md#2-a-comparison-that-works-for-composite-groups) gives $P^2<Y^2Q$ from $a,b$ at $P$ and $Q^2<P X^2,\ Q^2<P Y^2$ from $a,d$ and $c,d$ at $Q$ (in either order). If $Y=1$ these are inconsistent. If $X=1$, the second factor of $J_1$ has valuation at least $2k$ at each $p^k\parallel Y$, no denominator from $P$ and denominator dividing $Q^2$. Its absolute value is below four. Thus $Y^2<4Q^2$, giving $Q^4<P^2<4Q^3$, impossible since $Q\ge5$. So **$X,Y,P,Q$ must all occur**.

## The branch with $\sigma=1$ needs one exceptional group

[The formula for <i>t</i>](rank-three-characters.md#what-happens-for-mixed-placements) forces $`Q=1`$. Hence $`X,Y,P>1`$. The integral product $`J_1`$ must equal $`(1+r-s)(1+2r-s)`$. For $`s=-1`$ this gives 12 or 0, both impossible. Hence $`s=1`$ and $`J_1=2`$. The valuation bounds on the two factors must be exact at $`X,Y`$. At all other odd primes the factors are integral, and their product is 2. The first factor is odd at 2. Consequently
```math
A+B-D=\pm(X/Y)^2.
```

Write $x=rs\cos(r\beta+s\delta)$ as in the mixed reduction, $L=\sin(r\beta+s\delta)$ and
```math
f=8x^3-12x^2+4x-1,\quad
g_1=16x^3-12x^2-4x-1,\quad H=8x^3-8x^2+1.
```
Then $L\ne0$ and $(a/L)^2=H^2/(f g_1)$. From $\alpha+\gamma=-2(r\beta+s\delta)$ one obtains $A=-(t+2x^2)a/(2rs xL)$. The addition formulas give $B-D=rs(1-2t)(1-x)a/L$. Substituting $t=4x^2(2x-3)/H$ gives
```math
(A+B-D)^2=\frac{g_1}{f}=(X/Y)^4.
```
Thus the quotient of the cubics is a **fourth power**.

In fact $-f$ and $-g_1$ must separately be rational squares. Write $x=M/N$ in lowest terms with $N>0$. The phase of real part $x$ is a rational unit vector squared, so $N$ is an odd square. Indeed squaring a primitive Pythagorean vector with denominator $n$ gives real numerator $u^2-v^2$ coprime to $n^2=(u^2+v^2)^2$, since $n$ is odd. The integers $N^3f,N^3g_1$ are odd and their product is a square. A common odd prime cannot divide $N$ by the leading coefficients. It must divide the numerator of $g_1-f=8x(x-1)(x+1)$. Since $f(0)=f(1)=-1,\ f(-1)=-25$, only 5 can occur. Each cubic therefore has squareclass in $`\{1,-1,5,-5\}`$. Both are $-1\bmod 8$ for odd $x$, leaving only $-1$.

[The exact checks](../code/check_rank_characters.py) cover the eight sign evaluations and polynomial substitution. None of these restrictions alone solves the rational-point problem on either curve.

## Effective bounds and how to reproduce them

In both branches let $W=PQ$. In the real part $x=rs\cos(r\beta+s\delta)$, the two doubled columns cancel at $X,Y$ and have combined exponent of absolute value $k$ at each $p^k\parallel W$, by the table. Their phases are squared encodings, so up to sign the phase with real part $x$ is a fourth power divided by $W^2$. Explicitly we have
```math
W=u^2+v^2,\qquad x=\pm\frac{u^4-6u^2v^2+v^4}{W^2},\qquad \gcd(u,v)=1,\qquad u>v>0.
```
Take the product of the chosen Gaussian primes to powers $k$, conjugating as dictated by the combined sign. Its two coordinates are coprime, since only one side of each split prime occurs. Units and conjugation give the stated order. They have opposite parity because $W$ is odd. Neither can vanish because $W>1$ and the product is primitive. No prime of $W$ cancels in $x$ because then the fourth power and its conjugate would have a common prime factor. Thus $N=W^2$ in lowest terms.

For $\sigma=1$ we have $W=P$. Put $F=-N^3f$ and $G=-N^3g_1$. From $G/F=(X/Y)^4$ and coprimality,
```math
F=\lambda Y^4,\qquad G=\lambda X^4,\qquad \lambda=\gcd(F,G)\in\{1,25\}.
```
Indeed both are squares and only 5 can divide their gcd. If $125$ divided both, their difference would force $x\equiv-1\bmod125$ by the three simple factors of $8x(x-1)(x+1)$ and the values of $f$ at their roots. But $f(-1)=-25$. More precisely $N=P^2\equiv1\bmod16$ by the edge condition and $x\equiv r\bmod16$ since $s=1$ and both cosines are $1\bmod32$. Thus reducing $F$ modulo 16 gives $\lambda=1$ for $r=1$ and $\lambda=25$ for $r=-1$.

Both $-f$ and $-g_1$ exceed $1/2$ for $-1\le x\le1$. This follows by checking the critical points and endpoints of $w^3-w+1$ for $w=1-2x\in[-1,3]$ and $(w^3-7w+10)/4$ for $w=1-4x\in[-3,5]$, respectively. Thus $X^4,Y^4>P^6/50$. For $\sigma=-1$ multiply $P^2<Y^2Q$ and $Q^2<PX^2$. These give bounds for the original center root $e=XYW$:
```math
e>W^4/\sqrt{50}\quad(\sigma=1),\qquad
e>W^{3/2}\quad(\sigma=-1).
```

The [standard-library search](../code/search_rank_mixed.py) enumerates the coprime, opposite-parity pairs above through the specified norm bound. It tests the two required squares $-N^3 f,-N^3g_1$ for the positive branch and $N^4(4x^4+12x^3-15x^2-12x+12)$ for the negative one. Negative and positive refer to $\sigma$, independently of the sign in $x$. These are necessary conditions only.

Run from the repository root with assertions enabled.

~~~sh
python3 code/search_rank_mixed.py 100000000000
~~~

For each fixed $u$, the bits of an integer represent possible $v$. At each odd prime through 151 the sieve keeps square residues including zero, without dividing by the norm. Homogeneity of even degree allows reuse of the masks for nonzero $u$ modulo that prime. The script independently checks the masks on all residue pairs, compares with direct enumeration through norm 10,000, and uses integer square roots on every surviving primitive pair.

**Run on 8 December 2026.** Through $W\le10^{11}$ the negative branch left 47 and 64 primitive pairs for the minus and plus choices of $x$, respectively. None passed the exact square test. Neither sign left any primitive pair in the positive branch. It follows within this classification that $W>10^{11}$ and therefore
```math
e>10^{44}/\sqrt{50}\quad(\sigma=1),\qquad
e>10^{16.5}\quad(\sigma=-1).
```
The computation covers all possible sizes of the two full groups $X,Y$ for each tested $W$. It does not search the intermediate-exponent or rank-four cases.
