# Four factors of an axial step and reciprocity between sign blocks

26 December 2026 · AI-generated research note · Unrefereed

A primitive grid consists of nine distinct positive squares

$$
 X_{ij}^2=E+iu+jv,\qquad E=e^2,\quad 0<v<u,\quad u+v<E,
 \qquad -1\le i,j\le1 .
$$

We use the [Gaussian encoding](gaussian-descent.md) with a fixed sign convention. Call the center **ordinary** if $\gcd(e,uv(u^2-v^2))=1$. In this case each prime power $p^k\parallel e$ belongs to one of eight projective sign classes. A block is the product of the prime powers in one class, possibly 1.

## Results

1. At **every height**, with an ordinary center, the eight blocks obey a matching rule. Label them by signs $(s_u,s_v,s_+,s_-)$ up to simultaneous negation, in the convention below.
   * In the four classes with $s_+=s_-$, pair classes differing only in $s_v$.
   * In the four with $s_+=-s_-$, pair classes differing only in $s_u$.

   **The two block products in each pair must be congruent modulo 8.** Equivalently each pair carries even total exponent of primes $5\bmod8$. In particular if only four same-parity classes occur, each of their products is $1\bmod8$. With just one prime of exponent one in each occupied class, all four primes must be $1\bmod8$ in that case.
2. For each axial step $b=u,v$, let $L_b$ be the product of the two root gcds on the **outer** progressions of step $b$. For ordinary centers,
   $$
   \boxed{\quad L_b\equiv\pm(e^2+b)\pmod {32}.\quad} \tag{1}
   $$
   Every prime of $L_b$ is $1$ or $-1$ modulo 16. If all center primes are $1\bmod8$ but $e\equiv9\bmod16$, each axis needs a prime congruent to $15$ or $17$ modulo 32 in its outer gcds, to odd total exponent among such primes. The two primes are distinct. This excludes that center class when the outer gcds are squares.
3. There is a quantitative obstruction to near balance. Put $H=\log e$ and let $P$ be the largest absolute pair moment in [the sign note](fourfold.md#1-the-eighth-sign-statistic). For a positive integer $n$ write $n_{\rm sp}$ for its part on primes $q\equiv\pm1\bmod8$, with multiplicities. With an ordinary center,
   $$
   \boxed{\quad (uv)_{\rm sp}\ \ge\ \frac{3e^2}{64}\exp(-6P).\quad} \tag{2}
   $$
   This is an elementary bound. It also holds when all four central pair gcds are squares. Section 5 gives a separate radical bound counting each such prime once.
4. The underlying four-factor identity in §2 allows **nonordinary** centers and arbitrary intermediate Gaussian exponents. Section 3 describes the extra characters that arise there.

The conditions are necessary. They leave balanced full-rank data, including eight blocks all $1\bmod8$. We have not proved that such data are incompatible with the progression equations.

## 1. Conventions and the three signs seen from one step

Take $(a,b)=(u,v)$ or $(v,u)$ and put $c=a+b$, $d=a-b$, allowing $d<0$. For offset $j$ use the signed roots $x_j,y_j$ of $E+j,E-j$ fixed to be $1\bmod4$, and set

$$
 R_j=x_jy_j,\quad Z_j=(x_j+y_j+\mathrm i(x_j-y_j))/2,\quad
 W_j=Z_j^2/E=(R_j+\mathrm i j)/E,\quad g_j=\gcd(x_j,y_j)>0 .
$$

In particular $R_{-j}=R_j$ and $W_{-j}=W_j^{-1}$. The central root is odd and all roots are units at 2 and 3, so $24\mid u,v$. Each center prime splits in the Gaussian integers. At most one of the four steps vanishes modulo that prime, by primitivity and the determinants of the step vectors. The other opposite pairs exhibit a square root of $-1$ modulo the prime. These facts also follow from the [joint radical calculation](joint-radical.md#1-the-four-term-tuples).

At $p^k\parallel e$ choose a Gaussian prime over $p$ and let $s_j=\operatorname{ord}(W_j)/(2k)$. Reversing the prime reverses all signs. Here $s_j$ can be interior to $[-1,1]$ only when $p\mid j$, and $k(1-|s_j|)=v_p(g_j)$. The moments use the weights $k\log p$, so $P=\max_{i\ne j}|\sum_{p^k\parallel e} k s_i s_j\log p|$ on the four slots. Replacing a positive root convention by ours may negate whole columns and does not change $P$. The matching rule does require our convention.

Project to $(a,c,d)$. At an interior coordinate split the weight between its two completions by the affine proportions $(1\pm s_j)/2$. Number the four projective triples by the signs of $c,d$ relative to $a$.

| Index $i$ | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| $(\epsilon_i,\delta_i)$ | $(+,+)$ | $(-,+)$ | $(+,-)$ | $(-,-)$ |
| $m_i$ | 1 | 2 | 2 | 4 |

Let $w_{pi}$ be the resulting proportions at this prime and $B_i=\prod_{p^k\parallel e}p^{2kw_{pi}}$. These exponents are integers by the formula for $s_j$. At an ordinary center $B_i=N_i^2$, where $N_i$ is the product of the prime powers in triple class $i$. In general

$$
 \prod_i B_i=e^2,\qquad
 \frac{H-3P}{2}\le\log B_i\le\frac{H+3P}{2}. \tag{3}
$$

Indeed $4w_{pi}=1+\epsilon_i s_a s_c+\delta_i s_a s_d+\epsilon_i\delta_i s_c s_d$. This is exact on vertices and affine along each edge.

## 2. The four-factor identity

Set $F_i=2R_a-\epsilon_i R_c-\delta_i R_d$. Then for some common sign $\xi$ and pairwise coprime positive integers $f_0,f_1,f_2,f_3$,

$$
 \boxed{\quad F_i=\xi m_i L_b B_i^2 f_i^2,\qquad
 b=L_b^2 f_0 f_1 f_2 f_3 .\quad} \tag{4}
$$

The outer progressions here have midpoints $E+a,E-a$ and common step $b$. A prime of $L_b$ can divide one $f_i$, so the assertion of coprimality only concerns the four $f_i$.

**Product and sign.** Multiplying the four linear forms gives

$$
 \prod_i F_i=(4R_a^2-R_c^2-R_d^2)^2-4R_c^2R_d^2=16E^2 b^2.
$$

Since $R_c^2+R_d^2=2R_a^2-2b^2$, one has $|R_c|+|R_d|<2|R_a|$. Thus all signs equal $\xi=\operatorname{sgn}(R_a)$.

**Center primes.** For the sign triple $\sigma=(1,\epsilon_i,\delta_i)$ let $\lambda=(2,-1,-1)$ on $(a,c,d)$. The equation $2a=c+d$ gives

$$
 F_i/E=\sum_j \lambda_j\sigma_j W_j^{\sigma_j}
       =\sum_j \lambda_j\sigma_j W_j^{-\sigma_j}.
$$

At the chosen split prime, orient the representative to the matching vertex when $w_{pi}>0$. Each summand of one expression has order at least $2k(2w_{pi}-1)$, by interpolation from that vertex. Hence $v_p(F_i)\ge4kw_{pi}$, also true at weight zero. The product leaves exactly $2v_p(b)$ unassigned. When $p\mid b$ the triple is ordinary. Modulo $p$, all three offsets agree and are units, and each $R_j$ is $\pm\mathrm i a$. Exactly one form can vanish, the aligned one, since $p\ge5$. It gets the entire remainder.

**Other odd primes.** Only $q\mid b$ need be considered. Put $h=v_q(L_b)$ and $r=v_q(b)$. At most one of $E\pm a$ is divisible by $q$, and $2h\le r$ by subtraction. In fact $2h$ is the minimum of $r$ and the valuation of the affected midpoint, or zero if neither is affected. This follows by taking the gcd of the three square entries. Every $R_j$ on the triple is divisible by $q^h$. If $2h=r$, the product formula exhausts the orders. Otherwise the three $R_j/q^h$ are units with equal squares modulo $q$, since their squares differ by multiples of $q^{r-2h}$. Exactly one form after division vanishes modulo $q$, and receives the remaining $2(r-2h)$ powers.

**At 2.** Since $R_j\equiv E\bmod4$ and $64\mid j^2$, one has $R_j\equiv E\bmod32$. The last three forms have orders $1,1,2$, leaving $2v_2(b)$ in $F_0$. These calculations prove (4).

## 3. The odd primes of the four factors

Write $Z_j/g_j=\pm\alpha_j^2$ with $\alpha_j\in\mathbf Z[\mathrm i]$ of norm $e/g_j$. Indeed the primitive Gaussian integer has square norm and odd real part, so the unit multiplying its square is $\pm1$. Put $\rho(\alpha)=\alpha/\bar\alpha$. Then $W_j=\rho(\alpha_j)^2$.

For any odd $q\nmid e$ use the norm-one group in $\mathbf F_q[\mathrm i]$, including the split algebra. Its order is $n=q-\chi_q(-1)$, where $\chi_q$ is the quadratic character. By Frobenius or the two split coordinates,

$$
 \rho(\alpha)^{n/2}=\chi_q(\alpha\bar\alpha),\qquad
 W_j^{n/4}=\chi_q(e/g_j). \tag{5}
$$

Suppose $q\equiv\pm3\bmod8$ divides $b$ and $q\nmid e$. It cannot divide $L_b$, since a zero midpoint would make $2E$ a square modulo $q$. The three offsets agree modulo $q$. Relative to $W_a$, each of $W_c,W_d$ equals either $W_a$ or $-1/W_a$ according as the real numerator agrees or is negated. The choices are distinct since $R_a$ is a unit. Now $n/4$ is odd. Thus $q$ contributes its entire $b$-part to the unique $f_i$ with

$$
 (\epsilon_i,\delta_i)=(\chi_q(g_a g_c),\chi_q(g_a g_d)). \tag{6}
$$

This also holds if $q\mid e$ and $q\mid b$ in these residue classes. Then $q\equiv5\bmod8$ and the three slots are ordinary there. Choose $I^2=-1$ with $R_a\equiv Ia$. For $R_j\equiv s I j$ the nonzero one of $R_j\pm Ij$ is $2s I j$, a fourth power times $g_j^2$ by the Gaussian square above. Divide by the corresponding expression for $a$ and raise to $(q-1)/4$ to obtain the signs in (6).

In particular if every $g_j$ is a square, including the ordinary case, all odd primes in $f_1 f_2 f_3$ are $\pm1\bmod8$. The even part is entirely in $f_0$. We use this conclusion with both choices of the axis.

## 4. Reciprocity and the matching rule

Assume the center is ordinary for the rest of the proof. Write $\eta(q)=(-1)^{(q-\chi_q(-1))/8}$ for a prime $q\equiv\pm1\bmod8$. Extend multiplicatively, so $\eta(m)=1$ means $m\equiv\pm1\bmod16$ on this support.

**At the step.** For $j=c,d$, let $N_{aj}^-$ be the product of prime powers of $e$ where $a,j$ have opposite signs, and $N_{aj}^+=e/N_{aj}^-$. Then

$$
 W_a/W_j=\rho(\beta_-)^4,\qquad W_aW_j=\rho(\beta_+)^4,\qquad
 \mathrm N(\beta_\pm)=N_{aj}^\pm .
$$

Indeed in $\alpha_a,\alpha_j$ each power of a chosen Gaussian prime occurs either on the same side or on opposite sides. The unit in $\alpha_j$ disappears after squaring $\rho$. For $q\mid b$ with $q\equiv\pm1\bmod8$, $W_b=\pm1$ modulo $q$, whence $\chi_q(e)=1$ by (5). If $q\mid f_i$, the sign of $j$ in class $i$ gives respectively $W_a/W_j=1$ or $W_aW_j=-1$ modulo $q$. When $q\mid L_b$ both equalities hold since all three real numerators vanish. Raising the fourth powers to $n/8$ gives

$$
 \chi_q(N_{aj}^-)=
 \begin{cases}1&\text{for agreement},\\ \eta(q)&\text{for disagreement}.\end{cases} \tag{7}
$$

In the second case we used $\chi_q(N_{aj}^+)=\chi_q(N_{aj}^-)$. This also shows $\eta(q)=1$ for every $q\mid L_b$, including primes in no $f_i$.

**At the center.** For each $p\mid e$ the following two tests hold, with $i$ the aligned triple class at $p$.

$$
 \chi_p(f_1 f_2)=1,\qquad
 \chi_p(f_2 f_3)=\begin{cases}
 1&i=0,3,\\ \chi_p(2)&i=1,2 .
 \end{cases} \tag{8}
$$

Here is a direct verification. Choose $I$ so $R_a\equiv I a\pmod p$. Then $2Ia,2I\epsilon_i c,2I\delta_i d$ are nonzero fourth powers modulo $p$. Flipping the $c$ sign from the aligned form gives a form congruent to $2I\epsilon_i c$. Flipping the $d$ sign gives $2I\delta_i d$. Flipping both gives $4Ia$. Divide each by its own $m_j$. The following entries are the resulting classes modulo fourth powers, with the vanishing form left blank.

| Aligned $i$ | $F_0$ | $F_1/2$ | $F_2/2$ | $F_3/4$ |
|---|---:|---:|---:|---:|
| 0 | — | $1/2$ | $1/2$ | $1/2$ |
| 1 | $1$ | — | $1$ | $1/4$ |
| 2 | $1$ | $1$ | — | $1/4$ |
| 3 | $2$ | $1/2$ | $1/2$ | — |

For nonblank entries the ratios are squares of the corresponding $f_j$ ratios modulo fourth powers by (4), since the $B_j$ are squares. Equal classes therefore give equal quadratic characters of the $f_j$ as $-1$ is a square. A ratio 4 changes the character by $\chi_p(2)$. The missing character follows from $\chi_p(\prod f_j)=\chi_p(b)=1$, using $E+b$ square and $p\nmid b$. This proves (8).

**Reciprocity.** All primes of $e$ are $1\bmod4$. Compare (7) on $f_1,f_2$ for $j=c$ by quadratic reciprocity and the first part of (8), with $N_{ac}^-=N_1N_3$. The agreement on $f_2$ gives $\eta(f_1)=1$. Taking $j=d$ gives $\eta(f_2)=1$. Now compare $f_2,f_3$ for $j=c$. Only block 1 in $N_1 N_3$ can contribute a negative sign in the second test of (8). Therefore

$$
 \eta(f_1)=\eta(f_2)=1,\qquad \eta(f_3)=\left(\frac2{N_1}\right). \tag{9}
$$

**At 2.** Each $\rho(\beta)^4$ with odd norm is $1\bmod16$ componentwise. In fact, writing $\beta=x+\mathrm i y$ with $x$ odd after a unit rotation, its imaginary part is $8xy(x^2-y^2)(x^4-6x^2y^2+y^4)/(x^2+y^2)^4$. The real part follows by squaring the real and imaginary parts of $\rho(\beta)^2$. The quotient formula for any two slots shows all four offsets agree modulo 16, and $c=a+b$ forces each to be zero modulo 16. Consequently $R_j\equiv E\bmod128$.

We also have $e\equiv1\bmod8$. Indeed the imaginary part of $W_j=\rho(\alpha_j)^2$ is $4xy(x^2-y^2)/e^2$ with $x$ odd, so $4\mid y$. Comparing (4) for $i=1,2,3$ modulo 32 after division by $m_i$ yields

$$
 E\equiv \xi L_b N_1^4\equiv \xi L_b N_2^4
 \equiv \xi L_b N_3^4 N_1^4\pmod {32}.
$$

Here $f_1^2,f_2^2\equiv1$ by (9), while $f_3^2\equiv N_1^4$ since both residues are 1 or 17 according to $(2/N_1)$. Thus $N_3^4\equiv1$, so $N_3\equiv1\bmod8$ since all center primes are $1\bmod4$. Also $N_1\equiv N_2\bmod8$ and $N_0\equiv1\bmod8$ by multiplication. Classes 0 and 3 have $s_c=s_d$. On interchanging the axes, $c$ stays fixed and $d$ changes sign, giving the other half of the matching.

Finally the displayed imaginary-part formula modulo 32 gives $\operatorname{Im}\rho(\beta)^4\equiv\mathrm N(\beta)^4-1$ for odd norm. For $W_a/W_c$ it gives $-b\equiv(N_1 N_3)^4-1\pmod {32}$, because $E\equiv1\bmod8$ and $16\mid b$. Hence $\xi L_b\equiv E+b\pmod {32}$, proving (1). When all center primes are $1\bmod8$, both axial steps are multiples of 32. If $e\equiv9\bmod16$ then $E\equiv17\bmod32$, so $L_b\equiv\pm17\bmod32$. The individual restriction $q\equiv\pm1\bmod16$ now gives the two-prime assertion. The two outer gcd products are coprime since a prime killing two different outer lines would kill noncollinear cells.

## 5. Size and radical consequences for balanced ordinary blocks

For (10)–(11) and (2) we only need the four central gcds to be squares. Under this assumption let $b_{\rm ns}=b/b_{\rm sp}$, including the full 2-part. By (6) it divides $f_0$. Put $A_0=|R_a|=\sqrt{E^2-a^2}$. Since $|F_i|<4A_0$, equations (3)–(4) give

$$
 b_{\rm ns}\le \frac{2\sqrt{A_0}}{B_0\sqrt{L_b}}\le
 2\sqrt{e/L_b}\exp(3P/2). \tag{10}
$$

In the product of the forms the smallest absolute value is $2A_0-|R_c|-|R_d|$. The largest is at least $2A_0$, and the other two have product $4A_0^2-(|R_c|-|R_d|)^2\ge2A_0^2$. Thus the minimum is at most $4E^2 b^2/A_0^3$. It is at least $L_b\min_i B_i^2$ by (4). Dividing the resulting lower bound for $b$ by the first bound in (10) gives

$$
 b_{\rm sp}\ge\frac{L_b B_0\min_i B_i}{4}\frac{A_0}{E}
 \ge \frac{eL_b}{4}\exp(-3P)\sqrt{1-(a/E)^2}. \tag{11}
$$

If $u\le E/2$, apply (11) twice to obtain $(uv)_{\rm sp}\ge(3/64)e^2\exp(-6P)$. Otherwise (10) gives $u_{\rm sp}\ge e^{3/2}\exp(-3P/2)/4$. As $E-u>v$ and $v\ge2e-1$ by subtraction of two squares, (11) gives $v_{\rm sp}\ge\sqrt e\exp(-3P)/4$. This proves (2).

In terms of the [interpolated weights](fourfold.md#1-the-eighth-sign-statistic), $P/H\le\sum_\sigma|q_\sigma-1/8|$. Thus near-uniform ordinary blocks require a large part of the axial product on the two indicated residue classes. For instance if $P\le H/24$, the part is at least $(3/64)e^{7/4}$. A family supported on the other prime classes up to a factor $e^{o(1)}$ is impossible in this regime.

### Counting primes only once

Use $D,J,d=D-\log4$, $B=\log(u/g)$ for $g=\gcd(u,v)$ and the log weights $A,C$ of the [joint radical proof](joint-radical.md). Here $A=\log\operatorname{rad}(L_uL_v)$, and $C$ counts the diagonal double primes. Write $g_{\rm ns}=g/g_{\rm sp}$. For ordinary centers we obtain an every-height inequality.

$$
 \boxed{\displaystyle
 \log\operatorname{rad}((uv)_{\rm sp})+9D+\tfrac27 J\ \ge \tfrac{10}{7}H+\tfrac27 C+\log g_{\rm ns}.} \tag{12}
$$

Indeed (5) in the joint proof gives $P_b\ge2H-d-\log24$ for each axial step since the center is ordinary. Subtract its extra copies $\log\operatorname{rad} L_b$ and at most $\log b_{\rm ns}$ for all remaining primes outside the two classes. Using (10) twice, removing the duplicate split radical of $g$ at cost at most $\log g_{\rm sp}\le2H-B-\log g_{\rm ns}$, and using $\log(L_uL_v)\ge A$, gives

$$
 \log\operatorname{rad}((uv)_{\rm sp})\ge
 H+B-A/2+\log g_{\rm ns}-2d-3P-2\log24-\log4 .
$$

The first and last inequalities of (12) in the joint proof, with weights $1/4,1/28$, give $B-A/2\ge3H/7+2C/7-2(6d+7+J)/7$. Apply $P\le D/2$ from the pair bounds. The total error is at most $9D+2J/7$ since $D\ge\log4$. This proves (12).

With the [sharp four-term and marked-line inputs](joint-radical.md#6-arithmetic-inputs-and-exceptional-equations), for every $\epsilon>0$, above a cutoff and outside one fixed proper equation depending on the tolerance, (12) implies

$$
 \operatorname{rad}((uv)_{\rm sp})\ge e^{10/7-\epsilon}\,g_{\rm ns}\,\exp(2C/7).
$$

This last statement retains the same exceptional-equation and effectiveness issues as the joint test. Neither sharp input is needed for the matching rule, the factorizations, (1), (2) or (12).

## 6. What remains

Literal equality of all eight interpolated weights cannot occur at finite height. For a fixed class, $2H q_\sigma$ is the log of an integer with prime exponents $2k$ times the assigned fractions. If every weight were $1/8$, unique factorization after taking fourth powers would require each prime to contribute to all eight classes. Each contributes to at most two. This observation gives no uniform gap for growing centers.

The arithmetic target is to exclude near balance. The matching rule, congruence and size bounds eliminate some such patterns. For example one prime $5\bmod8$ to odd exponent in each of two different matched pairs and no others is impossible, even if all eight blocks have nearly equal logarithms. But eight large blocks with every prime $1\bmod16$ pass the matching rule and permit $L_u=L_v=1$ in (1). The size estimates allow large axial steps rich in primes $\pm1\bmod8$. These are tests on proposed data, not constructions. In addition, when center primes fall on steps the character in (6) can distribute the other primes over more than one factor. The argument does not prove nonexistence in the remaining cases.

The [approximation theorem](balanced-approximation.md) shows that even eight distinct, nearly equal prime blocks can satisfy the four opposite-square conditions exactly and both addition equations to growing real and auxiliary prime precision. It leaves two nonzero integer defects.

[Audit and priority comparisons](../audits/block-factors.md) · [Exact checks](../code/check_block_factors.py)
