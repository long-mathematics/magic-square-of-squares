# Fourfold sign bias and the primes shared by the four steps

26 December 2026 · AI-generated working proof · Unrefereed

Use the primitive grid of distinct positive squares $X_{ij}^2=E+iu+jv$, $E=e^2$, $0<v<u$, $u+v<E$. The indices run from $-1$ to $1$. Set

$$
 H=\log e,\quad (t_1,t_2,t_3,t_4)=(u,v,u+v,u-v),\quad
 N=\prod_j t_j,\quad \Lambda=\log\operatorname{rad} N,\quad
 r=\#\{p:p^2\mid N\}.
$$

In particular $r$ counts a prime just once, even if it divides every step. We use the [fourteen tuples and five lists](joint-radical.md), with their height excesses $D,J$. Put

$$
 \mathcal R=\frac{\Lambda+19D+(17/21)J}{H}.
$$

Here are three consequences of the calculations below.

* **At every height**, a sign statistic $T$ defined in §1 gives $\mathcal R\ge64/21+|T|/(3H)$, with a stronger piecewise linear estimate in (4).
* **Outside one proper equation and bounded height**, for each $\epsilon>0$,
  $$
  \boxed{\displaystyle
   \mathcal R\ \ge\ \frac{64}{21}+
   \frac{1}{28}\left(\frac{268+20\sqrt2}{21}
          -\sqrt{r\left(1-\frac{T^2}{3H^2}\right)}\right)_+-\epsilon .}
   \tag{1}
  $$
  No sharp Diophantine height estimate is needed with the excesses retained. The equation is a nonzero polynomial in $u/E,v/E$, fixed for the tolerance. It comes from surface Riemann–Roch. We do not compute it or the cutoff.
* **With the two sharp height inputs** in [§6 of the joint test](joint-radical.md#6-arithmetic-inputs-and-exceptional-equations), replace $\mathcal R$ by $\Lambda/H$ in (1) and (4) with arbitrarily small error, outside a possibly enlarged equation and height bound. Thus approaching $64/21$ requires at least **200 distinct primes** whose squares divide $N$. More precisely, for $r\le199$ the gain before the tolerance is at least $((268+20\sqrt2)/21-\sqrt{199})/28>0$. With just the sharp four-term input, a center root with at most five prime divisors must concentrate on four orthogonal sign classes as in §6. This forces $\mathcal R\ge7/2-\epsilon$ there.

The estimates apply at full Gaussian and elliptic rank. They also give a distribution law in mixed elliptic rank without either sharp input. **We do not prove nonexistence.** The integer 200 is a restriction near a lower bound. It is not a minimum for arbitrary grids.

## 1. The eighth sign statistic

Use $x_j^2=E+t_j$, $y_j^2=E-t_j$ and $W_j=(x_j y_j+\mathrm i t_j)/E$. At $p^k\parallel e$ choose a prime of $\mathbf Q(\mathrm i)$ over $p$, and put $b_j=\operatorname{ord}(W_j)/(2k)$ there, suppressing $p$ in the notation. As in the [local calculation](joint-radical.md#1-the-four-term-tuples), each such prime splits, $|b_j|\le1$ and at most one coordinate can be interior to $[-1,1]$. Also

$$
 k(1-|b_j|)=\min(v_p(x_j),v_p(y_j)).
$$

This follows by taking orders of the two conjugate linear factors of $e^2$ in the [Gaussian parametrization](gaussian-section.md#3-a-divisor-limit). If $k=1$, an interior coordinate is zero. Give each row weight $k\log p$. Write

$$
 P_{ij}=\sum_{p^k\parallel e} k b_i b_j\log p\quad(i<j),\qquad
 T=\sum_{p^k\parallel e} k b_1b_2b_3b_4\log p,\qquad t=|T|/H .
$$

Changing the chosen prime negates all four signs and leaves these quantities unchanged.

There are eight vertices $\sigma\in\{\pm1\}^4$ modulo overall sign. At an interior coordinate $b_j$, split the row weight between its two endpoints in proportions $(1+b_j)/2,(1-b_j)/2$, for signs $+,-$ respectively. Let $q_\sigma$ be the resulting vertex weights divided by $H$. Write $\chi(\sigma)=\prod_j\sigma_j$. Then

$$
 8H q_\sigma=H+\sum_{i<j}\sigma_i\sigma_j P_{ij}+\chi(\sigma)T . \tag{2}
$$

Indeed all eight even sign characters are affine in the one free coordinate. Their values on the split rows are preserved, and the character table has orthogonal columns. The eighth statistic has an independent height interpretation. For $\eta\in\{\pm1\}^4$,

$$
 h\left(\prod W_j^{\eta_j}\right)=
 \frac32 H+\frac12\sum_{i<j}\eta_i\eta_j P_{ij}-\frac12\chi(\eta)T . \tag{3}
$$

The two conjugate places contribute $k|\eta\cdot b|\log p$ in total. The absolute value is affine along each edge since the sum of the other three signed endpoints is odd. At a vertex the three possible absolute values $0,2,4$ give the displayed polynomial. In particular pairwise balance alone permits any $t\in[0,1]$.

## 2. A finite radical bound

Keep $g=\gcd(u,v)$, $B=\log(u/g)$ and the nonnegative log weights $A,C,W_A,W_C$ of [§3 of the joint test](joint-radical.md#3-shared-primes-and-double-counting). In brief, $A$ counts primes away from $6eg$ with a zero outer line, $C$ those with the indicated pair of zero axial cells. The weights $W_A,W_C$ count simple primes of $e$ dividing an axial or diagonal step. Each contributes $\log p$ to its weight. At these last primes the sign product vanishes. Therefore

$$
 W_A+W_C\le H-|T|,\qquad A+W_A\le B .
$$

The second inequality follows since the squares of those distinct primes divide $(u/g)(v/g)\le\exp(2B)$. In particular a simple center prime with $v_p(t_j)=2$ stays in the count.

We obtain at every height

$$
 \boxed{\displaystyle \mathcal R\ \ge\
 \max\left\{\frac{64}{21}+\frac t3,\quad
             \frac{124+17t}{41},\quad\frac{11+3t}{4}\right\}.} \tag{4}
$$

For reproducibility set $d=D-\log4\ge0$, $L_0=6d+7+J$ and $x=(B,A,C,W_A,W_C)^{\mathsf T}$. Equations (8) and (12) of the earlier proof give

$$
 \Lambda\ge2H+jx-8d-4\log24,\qquad j=(3,-1,-1,-1,-1),
$$

$$
 Ux\ge H(1,1,3,5)^{\mathsf T}-L_0\mathbf1,\qquad
 U=\begin{pmatrix}3&-2&-1&0&-2\\3&-1&-1&-2&0\\5&-1/2&-2&-1&0\\7&0&-1&0&0\end{pmatrix}.
$$

Append rows $s=(0,0,0,-1,-1)$ and $a=(1,-1,0,-1,0)$ with lower bounds $-(1-t)H$ and zero. The first two combinations give $j$ exactly. The last gives $j$ minus $10/16$ in the final coordinate, so add back the nonnegative $(10/16)W_C$ before weakening.

| Denominator | Four multipliers on $U$ before division | On $s$ | On $a$ |
|---:|---:|---:|---:|
| 21 | 7, 5, 4, 1 | 7 | 0 |
| 41 | 12, 0, 14, 1 | 17 | 10 |
| 16 | 7, 0, 4, 1 | 12 | 0 |

The first four multipliers after division sum to at most $17/21$. Thus the error is covered by $19D+(17/21)J$ as in the joint test. The breakpoints are $2/7$ and $9/11$.

## 3. Counting the separate points above a collision

Use the [resolved signed surface](gaussian-section.md#2-the-boundary-on-the-signed-surface) $Y$ with root hyperplane $L$, $L^2=64$. The eight three-cell progressions are the three horizontal lines, three vertical lines and two diagonals of the coefficient grid. Each has one base point in the parameter plane where its three entries vanish. Above it are 32 nodes on the signed surface, each resolved by one conic of square $-2$. There are six nonzero roots, with signs modulo overall negation. Group the conics into Galois orbits $o$. Let $B_o$ be the sum in an orbit, $I$ a progression, and $n_I$ its number of orbits.

| Progression | Nonzero squared values up to scaling | Field of the signed ratios | $n_I$ |
|---|---|---|---:|
| Central axis | $1,1,1,-1,-1,-1$ | $\mathbf Q(\mathrm i)$ | 16 |
| Outer axis | $1,1,1,2,2,2$ | $\mathbf Q(\sqrt2)$ | 16 |
| Central diagonal | $1,1,-1,-1,2,-2$ | $\mathbf Q(\mathrm i,\sqrt2)$ | 8 |

The values follow by setting the three forms to zero. Each field acts freely through its sign changes on the projective choices since one nonzero coordinate can be fixed to 1. Thus $-B_o^2/64=1/n_I$. Distinct orbit sums are orthogonal.

Blow up in addition the 256 smooth points above $[E:u:v]=[1:0:0]$. Denote their disjoint exceptional curves by $F_\rho$. Each point is rational, with eight independent signs after fixing the central root. The map to the parameter plane is étale there. Each $F_\rho$ has square $-1$ and is orthogonal to all $B_o$ and $L$, using pullbacks throughout.

For each orbit above $I$ let $l_o$ be the sum of $\min_{c\in I}v_p(X_c)\log p$ for primes where this minimum is positive and the reduction selects that orbit. The selected node is read from the six unit roots modulo $p$ up to overall scaling. The table remains valid modulo odd primes greater than 3 since all ratios are units and the square roots separate. The root grid has no zero at 2 or 3. Thus a prime selects exactly one orbit. Let $l_\rho$ be the share of $\log g$ assigned to the signed point $\rho$ by reducing $X_c/e$ to signs at $p\mid g$. At odd primes use signs modulo $p^{v_p(g)}$. At 2 use signs modulo $2^{v_2(g)-1}$, possible since one of the two even neighbors of an odd unit has order one and $8\mid g$.

For absolute logarithmic divisor heights one has

$$
 h_{B_o}\ge l_o-O(1),\qquad h_{F_\rho}\ge l_\rho-O(1). \tag{5}
$$

At a node the blowup ideal is generated locally by the three zero roots, giving exactly their minimum order. At a signed smooth point use the eight differences $X_c/e-\rho_c$ as generators. They vanish to at least the assigned order, with at most one power lost at 2. Equivalently, near these points the pullback of the point ideal defines the exceptional divisor. The local formulas from integral models hold outside finitely many primes. At the remaining places any fixed generators on a compact neighborhood give the same proximity up to a bounded term, and the local heights of effective divisors are bounded below on the complement of such neighborhoods. This proves (5). For a central progression $h_{B_o}=l_o+O(1)$ by the boundary calculation, since the roots divided by $e$ stay bounded at infinity and $e$ is odd.

## 4. Orthogonality and the height inequality

Write $C_\sigma$ for the 16 oriented strict boundary curves over $e=0$. Each has $L\cdot C_\sigma=4$, meets 16 exceptional conics once each and is disjoint from the other strict branches. Since $e=0$ pulls back with every boundary component of multiplicity one, $C_\sigma^2=-12$. For a nonempty even set $S\subseteq\{1,2,3,4\}$ put $\chi_S(\sigma)=\prod_{j\in S}\sigma_j$. Define $V_S$ by giving each $C_\sigma$ coefficient $\chi_S(\sigma)$ and each boundary conic the average of the two incident coefficients. Other conics have coefficient zero. Then

$$
 V_S\cdot L=V_S\cdot B_o=V_S\cdot F_\rho=0,\qquad
 V_S\cdot V_{S'}=-64(|S|-1)\,\mathbf1_{S=S'} .
$$

Indeed a conic has square $-2$, so its average coefficient makes its intersection zero. Each vertex has four conics in each of the four coordinate directions. Thus $V_S\cdot C_\sigma=(-12+4(4-|S|))\chi_S(\sigma)$. Sum over signs. In particular the fourfold character has square $-192$.

The height of $V_S$ is $P_{ij}+O(1)$ for $S=\{i,j\}$ and $T+O(1)$ for the full set. To see this, at an interior slot $j$ the conic receives the minimum root order $k(1-|b_j|)$, and the incident strict curve receives the remaining $k|b_j|$ on the side of the sign of $b_j$. The average on the conic gives precisely the interpolation of §1. At an ordinary prime only the strict curve occurs. The conjugate place has all signs reversed. Both give the same even character with the absolute height normalization. See also [the local charts](gaussian-section.md#4-recovering-the-measure-from-the-divisors).

For every $\epsilon>0$, outside a fixed proper equation and bounded height,

$$
 \boxed{\displaystyle
 \sum_{i<j} P_{ij}^2+T^2/3+
 \sum_I n_I\sum_{o\mid I} l_o^2+
 64\sum_\rho l_\rho^2\ \le\ (1+\epsilon)H^2 .} \tag{6}
$$

Here and below the sum on $i<j$ in the Gaussian terms ranges over four slots. To prove (6), divide the negative intersection form on the listed classes by 64. Its diagonal entries are $1,3,1/n_I,1/64$ respectively. For any rational linear combination $A'$ of the classes, with nonnegative coefficients on the effective classes in (5), take rational $q>\sqrt{-(A')^2/64}$. A positive multiple of $qL-A'$ has a section. Indeed its square and its intersection with the nef class $L$ are positive, so surface Riemann–Roch gives positive Euler characteristic for large multiples and the Serre-dual class has negative intersection with $L$. Off the support of a fixed section, $h_{A'}\le qH+O(1)$ since $h_L=H+O(1)$. Divide by $H$ and use (5). Duality gives (6) with the **reciprocals** of the diagonal entries. For uniformity, the normalized vector of moments and log weights is bounded by the elementary size estimates. Its compact part violating the desired inequality is covered by finitely many strict separating inequalities with rational coefficients, using nonnegative coefficients for nonnegative weights. Their exceptional divisors project into a proper equation in $u/E,v/E$ by generic finiteness. Take conjugates and products if necessary.

### Adding the elliptic marks

One can add $2\sum_{a<b} M_{ab}^2$ to the left of (6), where $M$ is the canonical-height Gram matrix of the eight elliptic marks with $\widehat h=\tfrac12 h(x)+O(1)$. In this version use $h_{B_o}$ in place of $l_o$ up to bounded errors. More precisely, with $d_o=h_{B_o}$ and $\bar d_I=(\sum_{o\mid I}d_o)/n_I$, one can replace the entire node term by

$$
 \|HI_8-M\|_F^2+\sum_I n_I\sum_{o\mid I}(d_o-\bar d_I)^2 . \tag{7}
$$

This replacement includes the off-diagonal term just mentioned. On the [cover for the eight marks](eight-marks.md#proof), divide intersection numbers by its degree. The pairing classes $K_{ab}$ there are mutually orthogonal of normalized square $-1/2$ after also dividing by 64. They are orthogonal to each individual conic since only the mark of the corresponding progression can be nonconstant on it. They are orthogonal to the new exceptional curves for the same reason. For a strict boundary curve, marks of different steps have zero total pairing by the independent step-root involutions over the curve. Among marks of one step the middle mark is constant and the outer marks have opposite abscissas. On each component the latter differ by $[\mathrm i]$ or $[-\mathrm i]$, so their polarized degree is zero since $1\pm\mathrm i$ has degree two. Thus the pairing classes are orthogonal to each pulled-back $V_S$. These are intersection statements on total pullbacks, including all sheets. The [pencil calculation](gaussian-section.md#7-the-gram-matrix-of-eight-elliptic-marks) gives $\sum_{o\mid I}d_o=H-M_{II}+O(1)$. Apply the same argument to the enlarged orthogonal family and expand the sum of squares around each mean.

If the marks have a unit relation vector $c$, then $\|HI_8-M\|_F^2\ge H^2$, with the excess exactly $\|M-H(I_8-cc^{\mathsf T})\|_F^2$. Consequently $T,P_{ij},\log g=o(H)$ and the central node weights are $l_o/H=c_I^2/n_I+o(1)$. In mixed rank with a relation on one axial triple, let $c_0$ denote its middle coefficient after Euclidean normalization. Every one of the 16 orbits of that central line receives $c_0^2/16+o(1)$ of $H$. Equation (2) gives $q_\sigma=1/8+o(1)$ for every projective sign. Each of the four projective edges for that line comprises four orbits, and each vertex is incident to one such edge. Subtracting half its conic weight leaves $(1-c_0^2)/8+o(1)$ at each strict projective branch. This result uses no sharp height input. All little-oh statements here mean arbitrarily small fixed error above a cutoff and off a fixed proper equation depending on that error.

## 5. How many repeated primes must contribute?

A prime counted in $A$ hits an outer axial node. Those counted in $W_A,W_C$ hit central nodes. The primes of $g$ hit the signed smooth points. The four sets are disjoint and each prime has its square dividing $N$. Use (6) only on occupied classes in these four groups. Their total number is at most $r$, and at most $64+32+16+256=368$. By Cauchy–Schwarz,

$$
 4A+4W_A+2\sqrt2 W_C+8\log g
 \le H\sqrt{\min(r,368)(1-t^2/3+\epsilon)}. \tag{8}
$$

The coefficient is the square root of the coefficient on the square in (6). For instance each axial double prime contributes one log copy to $A$ and at least that much to its orbit. The conic term need only majorize the selected weights. For $g$ the assigned weights sum to $\log g$ even when two signs are close at 2.

Here is an explicit certificate for the combination. Put $f=(-8,4,0,4,2\sqrt2)$, so the left side of (8) is at least $16H+fx-8d$, using $\log u\ge2H-d$. The row $28j+f$ is the following positive combination of $U$ and $s$, in that order.

$$
 \left(\frac{26-\sqrt2}{3},\frac{52+16\sqrt2}{21},
 \frac{176-4\sqrt2}{21},\frac{2-\sqrt2}{21},
 \frac{32-4\sqrt2}{3}\right).
$$

Apply the bounds of §2, using just $sx\ge-H$ here. The right sides are all tight with errors set to zero at the abstract vector

$$
 x_*/H=(5/7,2/21,0,11/21,10/21)^{\mathsf T}.
$$

At this vector $2+jx_*/H=64/21$ and $16+fx_*/H=(268+20\sqrt2)/21$. The first four multipliers sum after division by 28 to $(103+\sqrt2)/147<17/21$. Thus the errors after division are at most

$$
 (8+8/28)d+4\log24+(17/21)L_0\le19D+(17/21)J .
$$

It follows that $28(\mathcal R-64/21)$ is at least $(268+20\sqrt2)/21$ minus the normalized right side of (8). The cap of 368 makes the tolerance uniform even for unbounded $r$. Use (4) to take the positive part and decrease the initial tolerance. This proves (1).

The square of the constant is strictly between 199 and 200. In particular if $r\le199$, the gain before errors is about $0.000073$ even at zero bias. Conversely to approach $64/21$ one needs $t\to0$ by (4). The positive multipliers in the first row of §2 force all four constraints and $W_A+W_C\le H$ to become tight. Solving gives precisely $x_*/H$ above. These are statements about equality in the estimates.

Two more counts follow in that regime with $D,J=o(H)$. If $m$ is the number of simple center primes dividing a step and $n=\omega(g)$, then

$$
 \frac{(44/21)^2}{\min(m_A,32)}+
 \frac{(20\sqrt2/21)^2}{\min(m_C,16)}+
 \frac{(72/7)^2}{\min(n,256)}+\frac{1}{441}\le1+o(1),
$$

where $m_A+m_C=m$ separates axes and diagonals. Indeed $\log g/H\to9/7$ when $D=o(H)$, and the 64 possible outer axial classes cost at least $(4A/H)^2/64$. Merge the first two fractions by Cauchy–Schwarz and use the cap of 256 for $n$ to obtain $m\ge21$. Using the two separate caps gives $n\ge142$. More formally there is a positive gap above $64/21$ when either count fails, with $D,J=o(H)$ in the stated sense. One may argue by contradiction taking errors tending to zero and passing to a subsequence with constant capped counts.

## 6. At most five prime divisors of the center

Here is an every-height alternative. Let $S_0$ be the left side of (6) divided by $H^2$, computed using the finite prime weights. Suppose $\omega(e)\le5$. At least one of the following holds.

1. $S_0>9/8$.
2. $D>H/40$. In this case one of the fourteen tuples has $h>(200/199)R$.
3. $t\ge1-8D/H$ and four distinct simple center primes ordinary in every slot occur at the four projective vertices of one parity.

For the quality claim use $h-R>H/80$ for a maximizing tuple and $h\le2H+\log2\le(5/2)H$ since $e\ge5$. We need only consider the case $S_0\le9/8$, $\delta=D/H\le1/40$. Write $z=(H-\log\operatorname{rad}e)/H\le\delta/2$. By the [pair bounds](joint-radical.md#2-why-the-signs-balance), $|P_{ij}|/H\le\delta/2-z$.

Delete the primes with $k\ge2$ from the split distribution (2), without renormalizing. Their total weight divided by $H$ is at most $2z$. For the remaining weights $q'_\sigma$, use the sign of $T$ to label the two parities $+$ and $-$, with either choice if $T=0$. We obtain

$$
 \frac{1\pm t-3\delta-10z}{8}\le q'_\sigma\le
 \frac{1\pm t+3\delta-6z}{8}.
$$

The simple primes occupy vertices or edge midpoints of the projective cube. Every midpoint joins a majority and a minority vertex. The graph is $K_{4,4}$ since opposite-parity classes have representatives differing in one coordinate. Let $a$ be the number of simple vertex primes, $b$ the number of simple midpoint primes and $w$ the total midpoint mass divided by $H$. We count primes because distinct conic orbits can give the same midpoint. Each midpoint prime hits one orbit and the smallest coefficient in (6) is 8. Thus $8w^2\le b S_0$ by Cauchy–Schwarz, including $b=0$.

* If $t\le4\delta$, then $w\ge1-\delta-a(1+7\delta)/8$. At $\delta=1/40$ this lower bound is positive and eight times its square exceeds $(5-a)9/8$ for every integer $0\le a\le5$. This contradicts $b\le5-a$.
* If $4\delta<t<1-8\delta$, every vertex has positive split weight and the least majority weight exceeds the greatest minority weight. Indeed the gap is at least $(2t-6\delta-4z)/8$. The four minority vertices require at least four primes, leaving at most one majority vertex with a prime of its own. Each of the other three needs at least two midpoint primes, since one contributes equal weights at both ends. This requires at least six primes.
* Thus $t\ge1-8\delta$. Every majority vertex has weight at least $(2-16\delta)/8$. All four minority weights together are at most $44\delta/8$, strictly smaller. Even all midpoint primes together cannot supply a single majority vertex. Each must have its own ordinary prime.

With the sharp four-term input alone we have $D=o(H)$ off the indicated exceptions, and (6) eliminates alternative 1 there. So $t=1-o(1)$. The ordinary primes of each majority class have combined log weight $H/4+o(H)$ by (2) and the negligible minority and nonsimple mass. A fifth prime can share a class. With exactly four primes the center root is squarefree and the sign rows form a Hadamard matrix, since two distinct same-parity classes differ in two coordinates. Equation (4) gives $\mathcal R\ge7/2-o(1)$. Neither test rules out four comparable blocks.

## 7. What still passes the tests

A balanced example at the level of the inequalities is a hypothetical distribution on eight ordinary projective vertices, all of mass $1/8$, with $B/H=2$, negligible collision weights, $M/H=I_8$, and $\Lambda/H=8$. Its fourfold moment vanishes. Even the uniform distribution on only the four vertices of one parity passes the quadratic test, costing $1/3$ there. These are formal data, not rational grids. We lack an arithmetic argument excluding them and a resolution of the exceptional equations and bounded range.

See the [audit and prior work](../audits/fourfold.md) and [exact checks](../code/check_fourfold.py).
