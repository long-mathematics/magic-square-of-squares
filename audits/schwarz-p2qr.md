# Checking Schwarz’s reduction for a center root $p^2qr$

**8 December 2026.** I reproduced the reduction from 134 weighted classes to 16 for distinct primes $p,q,r$ in [Uwe Schwarz’s weighted note](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/prime-support/three-block-p2qr.md), commit `d35c18fd28ed6606e3d0c26c833c2fc2f8c73491`. The [independent checker](../code/audit_schwarz_p2qr.py) gets the same list with weaker inequalities. For the case with no intermediate index the [endpoint theorem](../notes/rational-points.md) suffices, since there are just three primes. The [follow-up](../notes/rank-three-intermediate.md) treats the final 16 classes.

## Conventions and enumeration

Write $e=p^2qr$. The [Gaussian valuation argument](../notes/gaussian-descent.md#2-the-gaussian-encoding) gives row maxima $(2,1,1)$, each attained in at least three columns. After the earlier exclusion the $p$ row has one entry of magnitude 1. In Schwarz’s encoding `I0` or `I2` marks its column, `0` means negative, `1` positive and `*` means a balanced zero. Columns 0 and 1 are corners and 2 and 3 edges. A row switch changes the choice of Gaussian prime. A column switch can be realized by $z\mapsto i\bar z$, which reverses the indices and preserves $`\mathop{\mathrm{Im}}\nolimits(z^2)`$. Arbitrary signs of the individual squared encodings must still be allowed when recovering signed equations from a matrix. Exchanging the corners or exchanging the edges preserves the absolute-offset problem. Only the last two prime rows can be exchanged.

The independent enumeration switches the entire $p$ row negative by column switches, then makes the first nonzero entry of each other row negative by row switches. This fixes the switching freedom. The simultaneous switch of all rows and columns acts trivially. It rejects equal columns, sorts the last two rows and minimizes over the four physical column permutations. Opposite columns are already impossible in this gauge.

For any retained triple, its signed combination of squared encodings is a nonzero rational integer. Nonvanishing follows from [the equal-length argument](../notes/gaussian-descent.md#3-obstruction-to-deleting-a-common-layer). Halve this combination when a corner is omitted, since the coefficients then have magnitudes $2,1,1$ and all squares are $1\bmod2$. Its absolute value is strictly below $K_o e^2$, with $K_o=2$ for a corner omission and 3 for an edge omission. For a prime $s$ of exponent $k$ the two common Gaussian valuations are $2k+2\min j$ and $2k-2\max j$ on the retained indices. Rationality forces the **larger** at both primes. Thus
```math
\prod_s s^{2\max(\min j,-\max j)}\lt K_o.
```
This holds for all four relative column switches. In the chosen gauge, a triple with constant nonzero sign in each row, ignoring zeros, would give at least $p^2$ on the left. This justifies the orientation test without any assumption on the intermediate magnitude beyond its being nonzero.

## A shorter check of the inequalities

There is a qualification in [Schwarz’s block-balance note, §9, just after (17)](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/prime-support/block-balance.md). The strict comparison $2h+4|j|>2h$ fails for $j=0$. The asserted exact valuation does not follow for balanced exceptions from this step. The following lower bounds suffice.

At any exception in row $s$, the offset is divisible by $s^2$. Put $M=e/s^k$ and align the three remaining squares as $\pi^{4k}W_i$, with $\pi\bar\pi=s$ and $|W_i|=M^2$.

* For a corner exception take the three remaining offsets in arithmetic progression. The halved second difference of the $W_i$ equals $h\bar\pi^{4k}$ for a nonzero integer $h$. All three $W_i$ agree modulo $\bar\pi^2$ by the offset differences, and are units there. Expanding inverses to first order gives second difference zero modulo $\bar\pi^4$ for $1/W_i=\bar W_i/M^4$. Conjugation gives $s^4\mid h$. Thus $s^{2k+4}<2M^2$.
* For an edge exception the residual corners $x,y$ satisfy $\bar\pi^2\mid x^2\pm y^2$. Exactly one linear factor $L=x+\zeta y$, $`\zeta\in\{\pm1,\pm i\}`$, takes this divisibility since both roots are units there. As $\bar L=\bar\zeta M^2L/(xy)$, also $s^2\mid L$. Put $`\delta=\gcd(\mathop{\mathrm{Re}}\nolimits(x\bar y),\mathop{\mathrm{Im}}\nolimits(x\bar y))`$. Then $2\delta\mid N(L)$ by expansion and $s\nmid2\delta$, giving $s^4\delta<2M^2$. At any other row of exponent $l$ the exponent in $\delta$ is $2l-|j_0-j_1|$ after alignment. Also $s\equiv1\pmod8$ since a nonzero offset and twice it are squares modulo $s$, up to signs.

For the coupled comparisons of Schwarz’s §8, align a constant extreme row and take a second row with one exception and two equal extremes. At the Gaussian prime where those two terms are units, the third term vanishes modulo the prime squared. Cancel the aligned factor and the common factors of the remaining pair. With divisor base $b$, remaining base $c=\gamma\bar\gamma$ and $d=2|j_l-j_r|>0$ from the remaining pair, this gives divisibility by a Gaussian prime square over $b$ of
```math
\bar\gamma^d\pm\gamma^d\quad\text{or}\quad 2\bar\gamma^d\pm\gamma^d.
```
The second case occurs precisely when the pair contains the doubled corner. These congruences also follow directly from the imaginary part of the signed relation, since the conjugate terms of the aligned pair vanish at the tested prime of the divisor row.

In the first case $`b^2`$ divides one of $`X,Y,X+Y,X-Y`$ with $`X+iY=\gamma^{d/2}`$ by coprimality. This gives $`b^8<4c^d`$. In the second case put $`U+iV=\gamma^d`$, exchanging coordinates if needed. Then $`t=(9U^2+V^2)/b^2`$ is integral. It is $`1\bmod8`$, and either $`1\bmod3`$ or of 3-adic valuation two by primitivity. Below 73 this leaves only $`1,9,25,49`$. A square would make both $`1+(U/V)^2`$ and $`1+9(U/V)^2`$ squares and give a positive square abscissa $`9(U/V)^2`$ on [the curve <i>E</i><sub>+</sub>](../notes/rank-three-characters.md#elliptic-certificates). Thus $`73b^2<9c^d`$. Also $`\pm2`$ is a $`d`$-th power modulo $`b`$, forcing $`b\ge17`$ and, if $`4\mid d`$, $`b\ge73`$ by testing 17 and 41.

The checker eliminates three logarithmic variables by Fourier–Motzkin elimination. It multiplies inequalities to positive integer powers and compares rational constants exactly. It uses neither a dominant-block bound nor the stronger level-specific skew estimates. These tests eliminate **117 of 134**.

## The extra class and the final list

For `I2:0000/01*0/011*`, retaining either edge aligns the corresponding full triple in one of the last two rows by reversing the second corner relative to the first. Both comparisons therefore use the same relative corner switch. The sum and difference equations have opposite relative signs, so one tests the real coordinate of $\pi^8$ and the other the imaginary coordinate. With $A+iB=\pi^4$, for some ordering $s,t$ of $q,r$ this gives
```math
s^2\mid AB,\qquad t^2\mid (A-B)(A+B).
```
Coprimality gives $`t^2<\sqrt2p^2`$. The edge bound $`p^4<2s^2t^2`$ gives $`s^2>p^2/(2\sqrt2)`$. Thus $`s^2`$ divides one of $`A,B`$ with absolute quotient below 3. Since $`4\mid B`$ and $`A`$ is odd, $`|A|=s^2`$. Now $`B^2=p^4-s^4`$ gives the point $`((p/s)^2,pB/s^3)`$ with nonzero ordinate on [the rank-zero curve <i>E</i><sub>1</sub>](../notes/rank-three-characters.md#elliptic-certificates), impossible.

The remaining counts by row roles are CFF 2, ECE 4, EEE 2, EFC 2, EFE 4 and EFF 2. Here C and E mark a corner or edge exception, and F means all four entries are extreme. In particular **both CFF classes survive**, namely `I0:0000/0011/0101` and `I0:0000/0101/0110`. The weighted $p$ row in both is $(-1,-2,-2,-2)$. The checker lists all 16 and compares every matrix with the [upstream header](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/coupled-p2qr-scan/class_table.h).

## Reproduction

In the pinned checkout under `research/prime-support` I ran

~~~sh
python3 three_block_p2qr_signatures.py
python3 p2qr_monomial_filter.py
python3 -m unittest -v test_three_block_p2qr_signatures.py test_p2qr_monomial_filter.py
~~~

All 14 upstream tests passed. The classifier reported 22 incidence patterns, 14,848 surviving assignments across those representatives and 134 switching classes. The cumulative exclusions were 58, 85, 95, 104, 110, 113, 116, 117 and 118. The independent check runs from this repository with `python3 code/audit_schwarz_p2qr.py`. Optionally pass the path to the pinned `class_table.h` as its only argument to verify the matrix and label correspondence.
