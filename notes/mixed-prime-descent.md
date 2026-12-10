# A finite sieve for mixed Gaussian-prime descent

**Research note · 8 December 2026**

Suppose a primitive magic square of nine distinct positive squares could be reduced to another such square by dividing its four Gaussian representatives by factors of common norm $P^2$. Keep the four pair labels, but allow independent exchanges within pairs. If $P>1$ has at most two distinct prime factors, the smaller center root $m$ must satisfy

$$m\le 4P^5.$$

Thus **each such fixed deletion factor can be tested at all starting centers by finite arithmetic**. The sharper divisor test below excludes all 15 products of two distinct primes drawn from $5,13,17,29,37,41$. This allows partial removal of prime powers and arbitrarily unbalanced divisions on an exceptional pair. The result obstructs a proposed descent. It does not disprove existence of a magic square.

## 1. Setup and scope

We use the [Gaussian representation and common-rotation obstruction](gaussian-descent.md). Prime support and alignment techniques also appear in [Schwarz, *Block balance*](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/block-balance.md). The additional argument here couples the two squares through eight determinants. We make no priority claim.

Write $e=Pm$ for the original center root. Put $L_1=(1,0)$, $L_2=(0,1)$, $L_3=(1,1)$, $L_4=(1,-1)$. Let

```math
D_j=L_j(a,b)^t=\mathop{\mathrm{Im}}\nolimits(z_j^2),\qquad
D'_j=L_j(a',b')^t=\mathop{\mathrm{Im}}\nolimits(w_j^2),\qquad
z_j=\delta_j w_j,
```

where the Gaussian integers $z_j,w_j,\delta_j$ have respective norms $e^2,m^2,P^2$. All four absolute offsets of each square are nonzero and distinct. We can exchange the two entries within an output pair by multiplying $w_j$ by $i$ and dividing $\delta_j$ by $i$. No extra sign hypothesis is imposed.

Every prime $r\mid e$ splits in $\mathbb Z[i]$. At least three $z_j$ have all their $r$-part on a single side of the splitting. Indeed, two offsets divisible by $r$ would force $r\mid a,b$ and then divisibility of every root by $r$. If $z_j$ has both conjugate factors then $r\mid D_j$. Each of those three one-sided factorizations remains one-sided in both $\delta_j$ and $w_j$. This also ensures the output is primitive.

For each row we may independently replace $(z_j,w_j,\delta_j)$ by $(i\bar z_j,i\bar w_j,\bar\delta_j)$. Both signed offsets are preserved. This flexibility is used locally at each prime.

## 2. The determinant

For each of the eight choices of conjugations up to simultaneous conjugation form

```math
N=-\det\big[\,\bar\delta_j L_j\mid \delta_j L_j\,\big]_{j=1}^4
=\left(\prod_j\delta_j\right) F(\lambda_1,\lambda_2,\lambda_3,\lambda_4),
\qquad \lambda_j=\bar\delta_j/\delta_j,
```

$$F(x,y,z,w)=2xy+2zw-(x+y)(z+w).$$

Conjugation interchanges the two column blocks, an even permutation. Hence $N$ is a rational integer, the same for complementary choices. There is also a real-coordinate formula. For Gaussian integers $u,v$ put $`[u,v]=\mathop{\mathrm{Im}}\nolimits(\bar u v)`$. Factoring $F=(x-z)(y-w)+(x-w)(y-z)$ gives

$$
N=-4\big([\delta_1,\delta_3][\delta_2,\delta_4]+[\delta_1,\delta_4][\delta_2,\delta_3]\big).
$$

Thus $4\mid N$ and $|N|\le8P^4$.

### Nonvanishing for one or two removed primes

Suppose $F=0$. At a prime $r^h\parallel P$, fix one Gaussian prime above it. The four valuations of the $\lambda_j$ lie in $[-2h,2h]$, at least three being endpoints. The middle two sorted valuations must coincide. Otherwise the product of the two smallest supplies a unique term of least valuation among the six terms of $F$, since the coefficients are units at $r$. Thus at least three valuations equal the same endpoint.

For at most two removed primes, the sets of three indices have at least two indices in common. The corresponding $\lambda$'s agree up to sign, by unique factorization and $\lambda_j=(\bar\delta_j/P)^2$ (a quotient of such squares which is a Gaussian unit is $\pm1$). Their valuations are extremal at every removed prime.

- If two arguments of $F$ agree, substitution forces a third to agree. This applies to a pair within one block $(x,y)$ or $(z,w)$ and also to a pair across blocks.
- If the two extremal arguments are opposite within a block, say $y=-x$, then $zw=x^2$. At every removed prime the two valuations on the left must both attain the endpoint of $x$. Thus $`z,w\in\{x,-x\}`$ and $z=w$. Again three arguments agree.
- For opposite arguments across blocks, divide through by their common scale so the list is $(1,t,-1,u)$. Then $u=(1+3t)/(3+t)$. Both $t,u$ are squares of rational norm-one Gaussian numbers. The lemma below forces $t=\pm1$, again giving three equal arguments.

A triple of equal ratios is impossible. The common multiplier cannot be real, since at least two of the three indices have nonzero extremal valuation at a removed prime. It rotates $z_j^2/e^2$ to $w_j^2/m^2$. The linear relation among the three signed offsets holds before and after rotation, so it also holds between the full rational unit vectors. For coefficient magnitudes $1,1,1$ this would require an equilateral triangle with unit sides and rational vertices. For $2,1,1$ equality in the triangle inequality forces repeated absolute offsets. This proves $N\ne0$ for every orientation.

**Extension to more primes.** The argument only needs two indices common to all the endpoint triples, for every orientation in which $F=0$ is assumed. In particular, suppose *every* removed prime divides both conjugate sides of exactly one $\delta_j$, and all those exceptional indices belong to a fixed set of at most two labels. At each prime, the three remaining indices must form the identical-endpoint triple if $F=0$. Their intersection contains at least two indices regardless of how many primes divide $P$. The nonvanishing proof, the divisor test and the size bound therefore hold in this case too.

**Lemma for the cross-block case.** If $t\ne-1$, put $v=(t-1)/(i(t+1))$. This is rational and $1+v^2$ is a rational square, because $t$ is the square of a rational unit vector and $v$ is its slope. The same parameter for $u$ is $v/2$. Thus $s=v/2$ satisfies that $1+s^2$ and $1+4s^2$ are squares. For nonzero $s$ this yields a point of positive square abscissa $X=4s^2$ on

$$Y^2=X(X+1)(X+4).$$

Here is a short verification that there is no such point. Use the [standard 2-isogeny rank formula and descent maps](https://www.math.kent.edu/~yu/research/comp.pdf#page=3). The two curves have coefficients $(a,b)=(5,4)$ and $(-10,9)$ in $Y^2=X(X^2+aX+b)$. The first square-class image has size at most four, from $`\{1,-1,2,-2\}`$. On the second curve $X(X-1)(X-9)$ forces $X\ge0$, leaving classes $1,3$. Class 3 would give $n^2=3u^4-10u^2v^2+3v^4$ with coprime integers $u,v$. Modulo three one must be divisible by three, and then the right side has valuation one. Hence the product of image sizes is at most four, so the rank is zero. Good reduction at five injects rational torsion into a group of order eight. The eight points are infinity, the three points with $Y=0$, $(2,\pm6)$ and $(-2,\pm2)$. None has positive square abscissa. Thus $s=0$ and $t=1$. The omitted case $t=-1$ gives $u=-1$ directly. $\square$

## 3. The divisor test

For the eight integers above we claim

$$
4^8P^{12}m^4\ \mid\ \prod_{\text{eight orientations}} N .
$$

Fix an odd prime $r\mid e$, let $h=v_r(P)$ and $k=v_r(m)$, and use the valuation at one Gaussian prime above $r$. The case $h=0$ is included. Select three one-sided rows for $r$ and denote the other row by $*$.

First orient the three rows so that their $z_j$, hence also $\delta_j,w_j$, are units. Write $`j_*=v(\delta_*)`$ and $`b_*=v(w_*)`$. Their respective ranges are $[0,2h]$ and $[0,2k]$. Among the six terms of $N$ the least possible valuation is $4h-j_*$, obtained by using the conjugate factor from the exceptional row and one of the three others.

We improve this by $2(2k-b_*)$. In the determinant replace one of the first two columns by the matrix times $(a,b,-P^2a',-P^2b')^t$, choosing a column with unit coefficient. Such a coefficient exists by primitivity. The determinant changes by a unit. The new column at row $l$ is

$$
\bar\delta_l D_l-\delta_l P^2D'_l
=\frac{\bar\delta_l(\delta_l^2-\bar\delta_l^2)\bar w_l^2}{2i}.
$$

On the three unit rows its valuation is at least $2h+4k$. The corresponding minor uses one conjugated factor, so has valuation at least $`2h-j_*`$. On the exceptional row the entry has valuation at least $`2h-j_*+2(2k-b_*)`$ and the minor has valuation at least $2h$. Expansion proves the improvement.

Flip only the exceptional row. This replaces $`j_*,b_*`$ by $`2h-j_*,2k-b_*`$. These two orientations together contribute at least $`6h+4k`$. For the other six, orient so two of the three chosen rows are units and one is conjugated. There are three choices for that single row, each with both orientations of $`*`$. In the two-unit orientation the product of two conjugated and two unconjugated factors has valuation at least $`2h-j_*`$: using the conjugated one-sided row in a conjugated column costs zero, and the second conjugated column costs at least $`2h-j_*`$. Flipping $`*`$ gives the complementary bound $`j_*`$. Thus these six orientations contribute at least $`6h`$ in total.

This proves the required odd-prime divisibility. Together with $4\mid N$ and nonvanishing it gives $m^4\le 2^8P^{20}$. The divisibility argument works for **any number of removed primes**. The finite bound needs all eight determinants nonzero, as proved in the cases above.

## 4. An exhaustive application

Run [the Python checker](../code/check_mixed_descent.py) with Python 3. It uses exact integers and the standard library.

```sh
python code/check_mixed_descent.py
```

For each squarefree $P=pq$ in the stated list, a prime supplies four exponents in $`\{-1,0,1\}`$ with at most one zero. There are 48 patterns per prime. Unit choices up to simultaneous sign give eight sign patterns for the offsets. The checker discards a triple of rotations identical up to inversion with the same sign by the unit-vector argument. It evaluates the remaining 17,376 patterns for each $P$.

For each pattern let $T=|\prod N|/(4^8 P^{12})$. Then $m$ divides $\prod_{r\equiv1\bmod4}r^{\lfloor v_r(T)/4\rfloor}$. The script enumerates all divisors of this last number. For every candidate it generates all Gaussian integers of norm $m^2$ up to units, retaining absolute imaginary parts of their squares. A solution requires two distinct positive values $a,b$ whose sum and absolute difference are in the set, with all four values distinct.

For $P=65$ only $m=1,5,17,89$ survive the divisor test. Across all 15 factors there are 355 distinct candidate center roots, the largest 70,996,988,725. None passes the offset test. These exclusions concern **deleting the specified factor from a hypothetical solution**, even when the original center is unbounded. They say nothing about a solution that admits no such deletion. Arbitrary relabeling, changing the retained Gaussian factors or producing new unrelated pairs remain outside this argument.
