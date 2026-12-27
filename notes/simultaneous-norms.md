# Simultaneous square norms for four Gaussian triples

26 December 2026 · AI-assisted research note · Unrefereed

**Status.** We obtain exclusions, a gap for approximate solutions and upper bounds on the number of surviving configurations. We do not establish incompatibility at arbitrary size. These tests are imposed on four opposite pairs **before** either addition equation is assumed. A finiteness theorem for magic squares does not count this larger set.

## 1. The tests

Write $K=\mathbf Q(\mathrm i)$, $E=e^2$, and $R_j+\mathrm i t_j=E W_j$ for the four slots in [the moving-prime convention](moving-primes.md). We assume an ordinary center, meaning $\gcd(e,\prod_j t_j)=1$. There are nine distinct positive squares $E,E\pm t_j$, with $0<t_2<t_1$ and all $t_j>0$. The signed square roots are $1\bmod4$ and $R_j$ is the product of the roots at $E\pm t_j$. Then $R_j^2+t_j^2=E^2$. Set $\rho(z)=z/\bar z$. We have

$$
 W_j=Z_j^2,\qquad Z_j=\prod_{p^k\parallel e}\rho(\pi_p)^{k s_{pj}},\qquad s_{pj}=\pm1
$$

for Gaussian primes $\pi_p$ over $p$. Each row is defined up to simultaneous negation. A block collects prime powers of the same projective row. The eight-prime case means one distinct prime to exponent one in **each** block.

Use the four rows

$$
 \lambda_+=(-1,-1,1,0),\quad \lambda_-=(-1,1,0,1),\quad
 \lambda_u=(2,0,-1,-1),\quad \lambda_v=(0,2,-1,1).
$$

For each row put $D_\lambda=\lambda\cdot t$. For the four sign triples $\sigma$ on its support up to common negation set

$$
 F_{\lambda,\sigma}=\sum_j\lambda_j\sigma_jR_j,\qquad
 \boxed{F_{\lambda,\sigma}^2+D_\lambda^2=G_{\lambda,\sigma}^2,\qquad G_{\lambda,\sigma}\in\mathbf Z.} \tag{1}
$$

Indeed $F_{\lambda,\sigma}+\mathrm iD_\lambda=E\sum_j\lambda_j\sigma_j W_j^{\sigma_j}$. Project the eight rows to these three slots. The pair projecting to $\sigma$ is the omitted pair. After flipping columns by $\sigma$, orient its rows as $(+++)$ and every other pair with exactly one minus. Write $\beta_0$ for the Gaussian product of the omitted pair and $\beta_1,\beta_2,\beta_3$ for the remaining products, indexed by the minus slot in local order. With $c_j=\lambda_j\sigma_j$ in that order we get

$$
 F_{\lambda,\sigma}+\mathrm iD_\lambda=\beta_0^4 H,\qquad
 H=\sum_{j=1}^3 c_j\bar\beta_j^4\prod_{h\ne j,\ 1\le h\le3}\beta_h^4 .
$$

Thus (1) is equivalent to the projected Gaussian norm being square, since a rational square root of an integer is integral. Equivalently the squared absolute value of $\sum_{j=1}^3 c_j\rho(\beta_j)^4$ is a rational square. The two unit triples have $|c_j|=1$.

A magic square forces (1) because $D_+=D_-=0$ implies $D_u=D_v=0$. We do **not** require the additional divisibility of $\bar H$ by $\beta_0^4$ from the real-sum argument. That argument uses an exact addition equation.

## 2. Direct finite exclusions

**Computer-assisted theorem.** Suppose there are eight prime blocks and 2 is a fourth power at every prime. In each row of the table the sixteen norm tests are incompatible. No test of the local ratio of the two steps is imposed.

| Prime restriction | Largest / smallest at most | Largest at most |
|---|---:|---:|
| $1\bmod16$ | $5/4$ | 100,000 |
| $1\bmod16$ | $2$ | 32,000 |
| $1\bmod8$ | $5/4$ | 40,000 |

In fact for either unit triple one may take $\sigma_j=\lambda_j$ on its support. This gives $c=(1,1,1)$. Only the six primes in $\beta_1,\beta_2,\beta_3$ need obey the stated bounds and fourth-power restriction. The omitted pair may have arbitrary products. For example the first unit triple omits the two rows $(1,1,-1,\pm1)$, and the second omits $(1,-1,\pm1,-1)$. Since those pairs are disjoint, if all primes meet the residue and ratio conditions then **at least two** must exceed the indicated cutoff.

For every set of six eligible primes there are 15 partitions into pairs and $2^5$ orientations after simultaneous conjugation. Gaussian units disappear in the fourth powers. Reduce the norm of the three-term sum at the 55 inert primes $11\le q<600$. Denominators are invertible. Any rational square integral at $q$ must reduce to a square, allowing zero. No orientation survives all reductions in any window. The first row alone covers 4,805,487,021,600 possibilities. See the [enumeration, second implementation and audit](../audits/simultaneous-norms.md).

## 3. A gap for both addition errors

This argument uses all four signs of **each weighted triple**. It has no upper bound on the primes. Let $M=\max(|D_+|,|D_-|)$ and suppose $t_2\ge\delta E$ for $0<\delta<1$. If (1) holds, then

$$
 M=0\quad\text{or}\quad
 M\ \ge\ \min\left\{\frac{\delta^2 E}{8},\
 \frac{32^{1/8}}{2}\delta^{1/2} E^{5/8}\right\}. \tag{2}
$$

Suppose $0<M\le\delta^2 E/8$. Take $(a,b)=(t_1,t_2)$ or $(t_2,t_1)$. Put $A=\sqrt{E^2-a^2}$, $Y=|R_3|$, $Z=|R_4|$. The sum of the errors in $Y^2,Z^2$ in absolute value from the ideal values $E^2-(a+b)^2,E^2-(a-b)^2$ is at most $4EM+2M^2\le (17/32)\delta^2 E^2$. This uses $a+b+|a-b|=2t_1$.

Therefore $Y^2+Z^2<2A^2$ and the four real parts, choosing the representative with positive first term at weight 2, are $F_i=2A\pm Y\pm Z>0$. Their product is
$$
 P=(4A^2-Y^2-Z^2)^2-4Y^2Z^2\ \ge\ 4\delta^2 E^4.
$$
Indeed the ideal product is $16E^2 b^2$ by expansion. Along the segment from the ideal to the actual squared values the absolute partial derivatives in those two variables are at most $16E^2$ each. To see this, each derivative has the form $-8A^2\pm2(Y^2-Z^2)$ and the difference of the ideal values is at most $4E^2$ in absolute value.

Choose a nonzero weighted defect $D$ since $D_u=-D_+-D_-$ and $D_v=-D_++D_-$. Use the corresponding choice of $a$. Set $r(x)=\sqrt{x^2+D^2}-x$. The $r_i=r(F_i)$ are positive integers and $r_i\le D^2/(2F_i)$. Write $L$ for the alternating rectangle sum with signs $(+,-,-,+)$ in lexicographic order. Since $2F_i=D^2/r_i-r_i$ we have
$$
 D^2 L(1/r)=L(r)>0 .
$$
Indeed $L(r)$ integrates $r''(2A+s+t)$ over $[-Y,Y]\times[-Z,Z]$. Since $0<r''(x)\le D^2/x^3$ there,
$$
 \frac{16P}{D^6}\ \le\ \frac{D^2}{\prod r_i}
 \ \le\ L(r)\ \le\ \frac{D^2}{2}L(1/x)=\frac{8D^2 A Y Z}{P}.
$$
The middle inequality clears the nonzero rational sum of reciprocals. Consequently $|D|^8\ge 2P^2/(AYZ)\ge32\delta^4 E^5$. Now $|D|\le2M$, proving (2).

For fixed $\delta$ this excludes nonzero errors $o(E^{5/8})$. The [earlier approximation theorem](balanced-approximation.md) has much larger errors. This gap gives no contradiction when both equations already hold.

## 4. An unconditional count via two elliptic curves

Let $X$ bound each of the eight primes. The number of labelled, oriented configurations passing (1) is at most
$$
 X^4\exp\!\left(O\!\left(\frac{\log X}{\log\log X}\right)\right). \tag{3}
$$
No comparability or quartic restriction is needed. In fact fix two projected pairs, comprising four primes, in a unit triple. There are only $\exp(O(\log X/\log\log X))$ completions.

Label the fixed pairs 2 and 3. Omitting pair 0 gives
$$
 H=A z^4+B\bar z^4,\qquad z=\beta_1,\qquad
 A=c_2\bar\beta_2^4\beta_3^4+c_3\beta_2^4\bar\beta_3^4,\qquad
 B=c_1\beta_2^4\beta_3^4 .
$$
Omitting pair 1 instead flips column 1, taking the four products to $(\beta_1,\beta_0,\bar\beta_3,\bar\beta_2)$ and $c_1$ to $-c_1$. Thus the same formula applies to $z=\beta_0$ with $B$ replaced by $-\bar B$ and $A$ unchanged. We have $AB\ne0$ by disjoint prime supports. Also $D=\mathrm N(A)-\mathrm N(B)\ne0$. Otherwise two elements of $K$ of equal nonzero absolute value would have sum of that same absolute value, requiring a primitive cube root in $K$.

If $\mathrm N(H)$ is a square, every Gaussian prime of odd order in $H$ divides $\bar H$ as well. This follows from $H\bar H$ being a square in $\mathbf Z[\mathrm i]$. Taking the two linear combinations of $H,\bar H$ with determinant $D$ shows that such a prime divides $Dz^4$ and $D\bar z^4$. The factors $z,\bar z$ are coprime. Hence
$$
 H=\eta w^2,\quad \eta\text{ squarefree up to a unit, supported on }D .
$$
The number of choices is bounded by $4\cdot 2^{2\omega(|D|)}$ and $|D|\le X^{O(1)}$. With $t=z/\bar z$, $v=\eta w/\bar z^2$, $a=\eta A$, $b=\eta B$ we have
$$
 v^2=a t^4+b,\qquad (x,y)=(a t^2,a t v),\qquad y^2=x^3+abx.
$$
This elliptic curve over $K$ has the rational point $(0,0)$ of order two. Both its coefficient height and the height of $x$ are $O(\log X)$ by the formulas and the bounded norm of $\eta$. Apply [Dujella, Corollary 1.3](https://arxiv.org/pdf/2312.03655) with exponential height bound a sufficiently large fixed power of $X$. Its uniform subpower bound applies to each $\eta$. Each point determines at most two $t$ and the reduced Gaussian fraction $t$ determines $z$ up to sign. Factorization recovers the two constituent primes and orientations up to bounded choices. Multiplying the bounds for the two missing pairs and summing over the fixed four primes proves (3).

## 5. Further reduction

The [geometric analysis](norm-curves.md) proves finiteness on each fixed level of a phase invariant and, assuming surface Bombieri–Lang, reduces simultaneous survivors to finitely many curves. It gives a stronger count and a restriction on their boundary points. It leaves possible isolated configurations and moving families.
