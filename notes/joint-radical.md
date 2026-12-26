# Four steps, one radical and a Gaussian rank test

26 December 2026 · AI-generated working proof · Unrefereed

Take a primitive coefficient grid of nine distinct positive integer squares

$$
 L_{ij}=X_{ij}^2=E+iu+jv,\qquad E=e^2,\quad 0<v<u,\quad u+v<E,\quad i,j\in\{-1,0,1\}.
$$

Primitivity means the roots have gcd one. Throughout, $e$ in powers such as $e^{64/21}$ is the central root. The physical magic square permutes the nine cells. Write $H=\log e$, let $p_+=u+v$, $p_-=u-v$, and put $\mathcal T=\{u,v,p_+,p_-\}$. All logarithms are natural. We study the ordinary rational radical

$$
 \Lambda=\log\operatorname{rad}\big(uv(u+v)(u-v)\big).
$$

Each rational prime counts **once**, even if it divides all four steps.

## Results and scope

1. **Finite inequality.** At every height, with no external Diophantine inequality, the two nonnegative quantities $D,J$ defined below satisfy

$$
 \boxed{\quad \Lambda+19D+\tfrac{17}{21}J\ \ge\ \tfrac{64}{21} H .\quad} \tag{1}
$$

Here $D$ is twice the largest positive excess of height over radical for fourteen explicit four-term tuples over $\mathbb Q(\mathrm i)$. The quantity $J$ is the largest positive excess of the height of differences over their radical in five lists of rational numbers. Both can be evaluated on an individual grid.

2. **Rank test at every height.** If the four Gaussian valuation columns are dependent, one of a specified subset of twelve tuples satisfies

$$
 h\ \ge\ \frac{10}{9}R+\frac{1}{27}\log 2. \tag{2}
$$

The height and radical here are those of **four** terms. The previous [mixed-rank test](gaussian-spacing.pdf) used three terms and a different, elliptic rank hypothesis.

3. **Consequence of sharp height estimates.** Assume sharp four-term $abc$ over $\mathbb Q(\mathrm i)$ and the genus-zero marked-line inequality for 5, 7 and 9 marks as specified in Section 6. For every $\epsilon>0$, above a cutoff and outside one fixed proper equation in $u/E,v/E$ depending on $\epsilon$,

$$
 \boxed{\quad \operatorname{rad}\big(uv(u+v)(u-v)\big)\ge e^{64/21-\epsilon}.\quad} \tag{3}
$$

The same hypotheses give $u/\gcd(u,v)\ge e^{5/7-\epsilon}$. The four-term input alone gives $\operatorname{rad}(e)\ge e^{1-\epsilon}$, logarithmic balance on the common ordinary primes of all six pairs of signs, and Gaussian rank four there. The four-term input also forces $t\ge e^{2-\epsilon}$ for each $t\in\mathcal T$ by (5). There is no assumption about elliptic rank. Neither the cutoff nor the equation is computed. **These results do not decide nonexistence.**

## 1. The four-term tuples

The roots are units at 2 and 3. If $e$ vanished modulo either prime the opposite square sums $2E$ modulo 4 or 3 would force all roots to vanish there. With $e$ a unit the same sums force the remaining roots to be units. Thus $24\mid u,v$. Also $\gcd(E,u,v)=1$. At $p\mid e$ at most one step vanishes modulo $p$, by the determinants of pairs of step vectors. An ordinary opposite pair then proves that $-1$ is a square modulo $p$, so $p$ splits in $K=\mathbb Q(\mathrm i)$.

For $r\in\mathcal T$ use positive roots $x_r^2=E+r$, $y_r^2=E-r$ and the squared Gaussian phase

$$
 W_r=\frac{x_ry_r+\mathrm i r}{E}
     =\left(\frac{x_r+y_r+\mathrm i(x_r-y_r)}{2e}\right)^2.
$$

Use $W_{-r}=W_r^{-1}$ for negative offsets. These numbers have modulus one and are units away from $e$. For $f(z)=z-z^{-1}$ we have $f(W_r)=2\mathrm i r/E$ and $f(-1/z)=f(z)$.

Use the following seven rows, each satisfying $r-s=mt$. The first six cover the six unordered pairs of slots. The last row supplies the other diagonal target.

| $r$ | $s$ | $t$ | $m$ |
|---|---|---|---|
| $u$ | $v$ | $p_-$ | 1 |
| $p_+$ | $u$ | $v$ | 1 |
| $u$ | $p_-$ | $v$ | 1 |
| $p_+$ | $v$ | $u$ | 1 |
| $p_-$ | $-v$ | $u$ | 1 |
| $p_+$ | $p_-$ | $v$ | 2 |
| $u$ | $-v$ | $p_+$ | 1 |

Put $a=W_r$, $b=W_t$, and take in turn $c=W_s$ and $c=-1/W_s$. The tuple

$$
 T(c)=(a-c,\ c^{-1}-a^{-1},\ -mb,\ m/b) \tag{4}
$$

has sum zero and all entries nonzero. The first two entries have ratio $ac$. For a tuple $T$ write $h(T)$ for its absolute projective logarithmic height. Let $R(T)$ sum $\tfrac12\log N\mathfrak p$ over finite primes where the four orders are not all equal. Set

$$
 D=2\max_T(h(T)-R(T))_+,\qquad Q=H-\log\operatorname{rad}e.
$$

### Local accounting for a row

Fix one prime above each $p^k\parallel e$. Write $b_{pr}=\operatorname{ord}(W_r)/(2k)$ at that prime, using signed offsets. Conjugation negates the entire row. At a slot prime to $p$, $|b_{pr}|=1$. In general

$$
 2k|b_{pr}|=2k-\min(v_p(r),2k).
$$

Indeed $W_r-W_r^{-1}=2\mathrm i r/E$ has negative order precisely when $W_r$ has nonzero order, and then the negative order is minus its absolute order.

For $\delta=v_p(t)$ put

$$
 C_t=\log\gcd(E,t).
$$

At each prime of $K$ over $p\mid e$ the negative minimum of the tuple orders is $2k$ if $\delta=0$, by the last two entries. If $\delta>0$, the $r,s$ slots are ordinary. When $a,c$ have opposite orders both differences have order $-2k$. When the orders agree, the two difference orders are $\delta-2k$ and $\delta+2k$ in some order. This follows by factoring

$$
 (a-c)(1+1/(ac))=2\mathrm i mt/E.
$$

Thus exactly one orientation loses $\min(\delta,2k)$ from the height contribution, and when $\delta=2k$ the two difference orders in that orientation are $0$ and $4k$. In particular the latter prime still counts in the radical. The two conjugate primes have identical minima. The two orientations together have center radical at most $2\log\operatorname{rad}e$.

At 2 the phases have odd real numerators and imaginary numerators divisible by 8, over odd denominators. Both differences are divisible by 2. For $m=2$ the projective height loses $\log 2$ at this prime, recovered by the archimedean maximum 2. For $m=1$ the archimedean maximum lies in $[1,2]$. At 3 the phases reduce to $\pm1$, and just one orientation has equal residues. Thus 2 and 3 together cost at most $\log 2+\log 3$ in the **sum** of the two radicals.

At $p\ge5$, $p\nmid e$, the first two entries are simultaneously nonunits precisely when $a=c$ in the residue field. This requires $p\mid t$. Conversely if $p\mid t$ then $a$ reduces to one of the two roots $W_s,-1/W_s$ of $Z^2-f(W_s)Z-1$. Both choices work exactly when $E\equiv\pm r\pmod p$. Conjugation preserves each equality. In the double case $E\pm r$ and $E\pm s$ vanish with the same choice of sign, hence $p^2\mid t$ by subtraction of two squares divisible by $p^2$.

Let $P_t$ be the sum over $p\ge5$, $p\nmid e$, $p\mid t$ of $\log p$ once, with one extra copy in the double case. For an axial target the double case means $p\mid t$ and $E$ is congruent to plus or minus the other axis. This is independent of the chosen row. Define

$$
 F_t=\log(t/24)-C_t-P_t\ge0.
$$

This nonnegative remainder includes all multiplicity in excess of the allowed copies, including any $v_p(t)-2k>0$ at center primes with the corresponding log weight.

The heights sum to at least $4H-C_t$ and each is at most $2H+\log2$. The radicals sum to at most $2\log\operatorname{rad}e+P_t+\log6$. Subtraction gives, simultaneously for every step,

$$
 \boxed{\quad 2Q+F_t+\log(E/t)\ \le\ d:=D-\log4.\quad} \tag{5}
$$

In particular $D\ge\log4$. Write $w_t=\sum_{p\mid t,\ v_p(e)=1}\log p$. Simple center primes dividing $t$ have $v_p(t)\ge2$ by the square entries $E\pm t$. Primes of exponent $k\ge2$ have total weight $\sum k\log p\le2Q$. Consequently $C_t\le2w_t+4Q$ and

$$
 2H-P_t=\log(E/t)+C_t+F_t+\log24\le 2w_t+2d+\log24. \tag{6}
$$

The weight $w_t$ must be retained. In particular, (5) bounds the cost of higher powers in $e$ but does not bound the share of its simple primes falling on a step.

## 2. Why the signs balance

Let $M_{rs}=\sum_{p^k\parallel e} k b_{pr}b_{ps}\log p$ on the four positive slots. Its rank is the Gaussian valuation rank, as squaring phases and rescaling rows preserve rank. Every row has at most one coordinate of magnitude less than one. Thus the nonnegative diagonal deficits $H-M_{rr}$ sum to at most $H$.

For a row of (4) put $z=a/c$. Since at least one of the two normalized orders is an endpoint, $|x-y|=1-xy$ for that pair. The two orientations therefore give the two ordinary number heights

$$
 h(z)=H\pm M_{|r|,|s|}.
$$

Here the height includes just the poles since $|z|=1$. We claim

$$
 h(T(c))-R(T(c))\ \ge\ 2H-\log\operatorname{rad}e-h(z). \tag{7}
$$

Write $L$ for the total center height loss in this orientation. Wherever it is positive the orders of $a,c$ agree and $1-z$ has order $\delta$ by the calculation in Section 1. Thus the positive orders of $1-z$ at the center pay at least $L$. Its total positive finite orders, with normalized log weights, sum to $h(z)+\log|1-z|$ by the product formula. Away from $2e$ these pay for all radical contributions, since $m$ is a unit there.

For detail at 2 put $q=v_{1+\mathrm i}(1-z)/2\ge1$. The radical charge $R_2$ there is at most $\tfrac12\log2$. For $m=2$ it is zero if $q=1$. The imaginary parts of $a,c$ are divisible by 8 over odd denominators, so either the real difference has 2-adic order one and $q=1$, or $a-c$ is divisible by 4 and $q\ge2$. Thus $q\log2-R_2\ge\log m$ in both cases. We have

$$
 \begin{aligned}
 R(T)&\le\log\operatorname{rad}e+h(z)+\log|1-z|-L-q\log2+R_2,\\
 h(T)&=2H-L+\log\max(m,|1-z|)-\log m .
 \end{aligned}
$$

This proves (7), with an extra $\tfrac12\log 2$ on its right when $m=1$.

Use just the first six rows of the table (twelve tuples) and let $D_6$ be their analogue of $D$. Put $P=D_6/2-Q$, $c_0=\tfrac12\log 2$. Equations (5) and (7) give

$$
 D_6\ge 2Q+\log4,\qquad |M_{rs}|\le P,\qquad
 |M_{rs}|\le P-c_0\ \text{except for the pair of diagonals}. \tag{7a}
$$

Only distinct indices are meant in the last two bounds. The extra saving comes from $q\log 2-R_2\ge c_0$ when $m=1$. The claim uses both orientations for each pair, regardless of the sign of $s$.

### The rank test

Suppose the rank is deficient. Change column signs and order so that $M n=0$ with $n_1=x\ge n_2\ge n_3\ge n_4\ge0$ and $\sum n_i=1$. All valuation rows annihilate $n$ since $M$ is a positively weighted Gram matrix. No column vanishes. Indeed an everywhere-unit $W_r$ would be a Gaussian unit and its imaginary part $r/E$ is strictly between zero and one for positive $r$. So $x<1$. We prove

$$
 H\le \tfrac52 D_6-\tfrac23\log 2. \tag{7b}
$$

**If $x\le1/3$**, put $s_2=\sum n_i^2$. By the diagonal deficit bound and $n^t M n=0$,

$$
 H(s_2-x^2)\le(1-s_2)P-c_0(1-s_2-2x^2).
$$

Now $s_2\le x$ and $s_2\ge x^2+(1-x)^2/3$. These give $1-2x^2/(1-s_2)\ge2/3$ and $(s_2-x^2)/(1-s_2)\ge1/5$, the latter by $3x^2-4x+1\ge0$. Thus $P\ge H/5+2c_0/3$, more than required.

**If $x\ge1/3$**, let $W$ be the log weight of simple center primes with first coordinate zero. At other simple primes this coordinate has absolute value one. Thus $W\ge H-M_{11}-2Q$. At primes counted by $W$, the three remaining signs annihilate the same nonzero vector $(n_2,n_3,n_4)$. If there is such a sign triple, some fixed pair of those signs is always opposite. Indeed two positive coefficients must be equal when the third is zero, and with three positive coefficients the largest must equal the sum of the others. A single positive coefficient allows no such row. It follows that $2W-H\le P$ by that pair's off-diagonal bound, also true if $W=0$.

By the first row of $M n=0$, at most one partner lacks the $c_0$ saving, and its weight is at most $x$. Hence

$$
 H\le P+2M_{11}+4Q\le(2/x-1)P+4Q-2c_0(1-2x)_+/x .
$$

If $1/3\le x\le3/8$, use $2/x-1\le5$ and $(1-2x)/x\ge2/3$. For $x\ge3/8$, the first coefficient is at most $13/3$, so the right side is at most $13D_6/6$. Now $D_6\ge\log4$ gives (7b). This argument requires no estimate for $w_{p_+}$ from the omitted seventh row. For a maximizing tuple $h\le2H+\log2\le5D_6-\tfrac13\log2$, proving (2).

**Balance.** On discarding the primes with $k\ge2$ we lose at most $2Q$ of weight. For each pair of slots, among simple center primes at which both slots are ordinary (their offsets are units), the log weights of agreement and disagreement differ by at most $P+2Q$. This is a difference bound. Some simple primes may have a zero in one of the slots. Neither their absence nor a uniform distribution on eight sign classes follows.

## 3. Shared primes and double counting

Put $g=\gcd(u,v)$, $a_0=u/g$, $b_0=v/g$, $B=\log a_0$. Write $A$ for the sum of the **extra** log copies in $P_u,P_v$ and $C$ for those in $P_{p_+},P_{p_-}$. All these extra primes are prime to $6eg$, and no prime receives two extra copies. In fact at such primes exactly one of the four steps vanishes modulo $p$. The zero cells occupy one of the following sets.

| Extra copy | Zero cells modulo $p$ |
|---|---|
| Axial, contributing to $A$ | One outer line of three cells, parallel to the step |
| Diagonal, contributing to $C$ | Two cells, one from each axis, among $(\pm1,0),(0,\pm1)$ |

This follows by substitution. In the second row $u,v$ are each $\pm E$ modulo $p$, so corner values are units for $p\ge5$. Every prime in $A$ or $C$ divides the corresponding reduced step to order at least two.

Write $W_A=w_u+w_v$, $W_C=w_{p_+}+w_{p_-}$ and $W=W_A+W_C\le H$. The primes in these weights are disjoint from the extra copies. Each such prime divides just one reduced step, to order at least two, and its zero cells are the center and the two cells of that step.

For odd primes, two distinct step vectors are independent modulo $p$. Hence a prime dividing two steps divides all four. At 2 all four are even. Summing the four ordinary step radicals thus counts $\log\operatorname{rad}g$ three extra times. Using (6), then $\log g\le2H-B$, gives

$$
 \begin{aligned}
 \Lambda&\ge \sum_t P_t+W-A-C-3\log\operatorname{rad}g\\
 &\ge 2H+3B-A-C-W-8d-4\log24 .
 \end{aligned}\tag{8}
$$

In particular, any bound on the four separate radicals must still account for the common factor $g$. To do this, we now use the reduced slope.

## 4. Five lists of reciprocal marks

Let $S$ range over the following five sets of coefficient cells. The center belongs to every set.

* $S_5$ consists of the center and the four axial neighbors.
* $S_{5,c}$ consists of the center and all four corners.
* $S_{7,u}$ and $S_{7,v}$ consist of the center, all four corners and the two neighbors on the indicated axis.
* $S_9$ consists of the entire grid.

For $S$ of size $l$ take the rational marks $1/L_i$ indexed by $i\in S$ (here $i$ is a cell). Write $L_i=E+g m_i$ with $m_{(x,y)}=xa_0+yb_0$. Their pairwise differences are represented projectively by

$$
 V_{ij}=(m_j-m_i)\prod_{k\in S\setminus\{i,j\}}L_k .
$$

Let $G_S$ be the gcd of all $V_{ij}$, $h_S=\log\max |V_{ij}|-\log G_S$, and $N_S$ the log radical of the product of all $V_{ij}/G_S$. The second excess in (1) is

$$
 J=\max_S(h_S-N_S)_+ .
$$

Let $F$ be the absolute product of the $m_j-m_i$ over the list. Up to signs and powers of two the four factors $a_0,b_0,a_0+b_0,a_0-b_0$ occur in every list. For $S_5,S_{5,c}$ there are no others. For $S_{7,u}$ add $2a_0\pm b_0$, for $S_{7,v}$ add $a_0\pm 2b_0$, and for $S_9$ add all four. These extra factors are nonzero by distinctness. With $q=0,2,4$ the number added, Section 3 gives

$$
 \log\operatorname{rad}F\le(4+q)B-A-C-W+\log2+q\log3 . \tag{9}
$$

Indeed the four basic factors have product at most $2a_0^4$, containing all the primes in $A,C,W$ to at least the second power. Their product is even.

### Archimedean estimate

Write $Y=\tfrac12\sum_{i\in S}\log L_i$ and sort these entries increasingly as $L_{(1)},\ldots,L_{(l)}$. Pair a smallest cell with a cell at distance at least $u$ in entry value, using either the two opposite $u$ cells or the two extreme corners. Then

$$
 \log\max|V_{ij}|\ge B+2Y-\log L_{(1)}-2H-\log2 .
$$

At most two grid entries are below $v$, since $E-u+v>v$ and $E-v>u$. Consequently $Y-\log L_{(1)}\ge(l-2)\log v/2$. From (5), $\log v\ge2H-d$, whence

$$
 \log\max|V_{ij}|\ge Y+(l-4)H+B-\tfrac72 d-\log2 . \tag{10}
$$

### Content versus radical

Put $Y_F=\tfrac12\sum_{p\mid F}\sum_{i\in S}v_p(L_i)\log p$. Since all $L_i$ are squares,

$$
 N_S\le Y-Y_F+\log\operatorname{rad} F . \tag{11}
$$

We now bound $\log G_S-Y_F$. If an odd prime $p$ divides no selected entry then it does not divide $G_S$, since the differences include $a_0,b_0$ up to factors of two. At the prime 2 the center-and-corners list may have even content, costing at most $\log2$ since the differences include $2a_0,2b_0$. If a selected entry vanishes modulo $p$, then $p\ge5$ and $p\nmid g$. At most three grid cells vanish, on one affine line. Indeed noncollinear index triples have nonzero determinant of magnitude at most four, and the longest grid lines have three cells. There is a selected unit. Pair it with a cell of largest valuation. Their difference coefficient is a unit, so $v_p(G_S)$ is at most the sum of all selected valuations except the largest.

* With one vanishing cell the content has order zero. If $p\mid F$ this saves at least $\log p$ against $Y_F$.
* With two vanishing cells $p\mid F$, and the smaller order is at most half their sum.
* With three vanishing cells $p\mid F$. The two smaller orders sum to at most half the total plus half the smallest order. The latter extra is the minimum root valuation on that line.

Through the center the first copies at simple center primes cost the weights $W_A,W_C$ when the whole line is present. At all other center primes the total cost of triples is at most $2Q\le d$ by the center root valuation and disjointness. On an outer line the common prime contributes to $A$. The minimum root order is at most $v_p(t)/2$ by subtraction, where $t$ is its parallel step. The first log copy costs $\log p$. Any excess is bounded by $\tfrac12(v_p(t)-2)\log p$, covered in total by $(F_u+F_v)/2\le d$.

Here is an upper bound for $\log G_S-Y_F$, **in addition to** $2d+\log2$ for these errors and the possible even content. The seven-cell row averages the two inequalities.

| List | First copies for triples | Guaranteed savings from singles |
|---|---:|---:|
| Five, axes | $W_A$ | $A+W_C$ |
| Five, corners | $W_C$ | $W_A$ |
| Seven, averaged | $A/2+W_A/2+W_C$ | $C+W_A/2$ |
| Nine | $A+W_A+W_C$ | $0$ |

Subtract the third column from the second. For example, an axial double prime has one vanishing axial neighbor and two vanishing corners. Exactly one seven-cell list contains all three. A diagonal double prime has one vanishing cell in each seven-cell list. A simple center prime in $W_A$ has three vanishing cells in one seven-cell list and only the center in the other. All these primes divide $F$ by the four basic factors.

## 5. Eliminating the losses

Use $h_S\le N_S+J$ with (9)–(11) and the table. With $L=6d+7+J$ we get

$$
 \begin{aligned}
 3B-2A-C-2W_C&\ge H-L,\\
 3B-A-C-2W_A&\ge H-L,\\
 5B-A/2-2C-W_A&\ge3H-L,\\
 7B-C&\ge5H-L .
 \end{aligned} \tag{12}
$$

The error uses $7/2+2\le6$ and $3\log2+4\log3<7$. Multiply the first three rows by $7,4,6$ respectively and divide by 21. This gives a coefficient $-23/21$ on $C$. Since $C\ge0$, we may weaken the bound to

$$
 3B-A-C-\tfrac23 W\ge\tfrac{29}{21}H-\tfrac{17}{21} L .
$$

Combine this with (8), using $W\le H$, to obtain

$$
 \Lambda\ge\tfrac{71}{21}H-\tfrac13 W-8d-4\log24-\tfrac{17}{21} L .
$$

This gives (1), since $(8+102/21)d+4\log24+119/21\le19D$. The last row of (12) gives the slope bound. If the center has asymptotically negligible simple-prime overlap with the four steps, the coefficient improves to $7/2$ by using weights $7,0,4,1$ divided by 16 in (12).

**Sharpness of this elimination.** In units of $H$, the abstract data $(B,A,C,W_A,W_C)=(5/7,2/21,0,11/21,10/21)$ satisfy all four zero-error constraints with equality and $W=1$. Thus no reweighting of (12) with $W\le H$ alone improves $64/21$. These numbers do not represent a constructed grid.

## 6. Arithmetic inputs and exceptional equations

For (3) use two external statements. Neither is used to prove (1) or (2).

* [Sharp higher $abc$, Theorem B](https://math.mit.edu/~drew/abc/index.html), specialized to four terms with both fields $K$ and ratio degree one. For each $\eta>0$ there is a nonzero homogeneous polynomial in the first three coordinates outside whose zero set $h(T)\le(1+\eta)R(T)+O_\eta(1)$. Relative ramification vanishes and the base field cost is constant.
* [Sharp Mordell](https://github.com/lsernau/abc-lean/blob/6b1a33c1a329/src/Theorems/SharpMordell.lean) on the projective line, with the distinguished point at infinity and the indicated rational marks. Use $h_S\le(1+\eta)N_S+O_\eta(1)$. In the [genus-zero description](https://github.com/lsernau/abc-lean/blob/6b1a33c1a329/src/New/Curves/SharpMordell/Main.lean) the disc height is the projective height of the differences. Outside $N_S$ translate one mark to zero and rescale locally by the common valuation of all differences. The marks are then integral with distinct reductions, disjoint from infinity. This bounds the conductor from above. There is no excluded equation for this input.

It is essential to check that the polynomial in the first input pulls back to a **proper** equation. On the normalized signed surface with coordinates $u/E,v/E$ the eight nonconstant linear radicands are independent modulo squares by their distinct zero lines. The resulting finite cover is integral and has dimension two. Each tuple gives a dominant map to the projective plane of four-term zero sums. Indeed its last ratio gives $-b^2$, so there are finitely many choices of $b$ and then of the common scale. The first ratio gives $ac$ and the scaled first term gives $a-c$, determining $a,c$ up to finitely many choices. Then $f(a), f(c)$ recover $r/E,s/E$ and hence the two parameters, because each displayed pair is independent. The remaining root choices are finite. Therefore no nonzero homogeneous polynomial on the plane vanishes identically after substitution. Taking norms to the rational parameter field and clearing denominators for all fourteen maps gives one nonzero polynomial. The construction below bounds its degree in terms of the input degree.

Since $h(T)\le2H+\log2$ and $h_S=O(H+1)$ by the formula for $V$, these inputs give arbitrarily small upper bounds on $D/H,J/H$ beyond cutoffs off that equation, by first choosing $\eta$ small. For example if $h>R$ then $h-R\le\eta h+O_\eta(1)$. This proves the stated consequences, with a fixed equation for each tolerance. If one additionally invokes [Carlson's classification](https://aixiv.online/abs/2612.02329v2) and Faltings, the exceptional curve contains only finitely many unknown proper primitive grids. This only changes the cutoff.

### Converting a four-term exceptional equation

The [minimal four-term exception theorem](https://math.mit.edu/~drew/abc/logs/MinimalFourTermException.lean) gives a stronger choice if assumed. At each rational slope $c>1$ it gives a computable rational equation for the exceptional locus in the chart $[1:Y:Z:-1-Y-Z]$, with the estimate $h\le cR+C_c$ on its complement over our fixed field. Its computability clause concerns the equation. It does not provide a numerical value of $C_c$ here.

Suppose the chart equation has total degree $N$. Homogenize it in the first three coordinates to $P$. For one row of the table put $R_0=r/E$, $S_0=s/E$, $T_0=t/E$ as linear forms in $u/E,v/E$, and take

$$
 X^2=1-R_0^2,\quad Y^2=1-S_0^2,\quad Z^2=1-T_0^2 .
$$

Here $X,Y,Z$ are auxiliary roots. Multiply

$$
 P\big(X-Y+\mathrm i(R_0-S_0),\ Y-X+\mathrm i(R_0-S_0),\ -m(Z+\mathrm i T_0)\big)
$$

over all eight sign choices. These arguments are the first three coordinates in (4). In particular flipping $Y$ covers the other orientation. The product is even in every root. Replacing squares leaves degree at most $8N$. Complex conjugation on coefficients negates the arguments after flipping all three signs, so homogeneity gives overall sign $(-1)^{8N}=1$. The product is rational and nonzero by dominance. The seven-row product therefore has degree at most $56N$, or $48N$ for the rank test alone. The [conversion code](../code/four_term_pullback.py) implements this operation given a polynomial. We have not computed the universal exceptional polynomial.

For instance use $c=21/20$ in the rank test. Off the six-row product, $h\le(21/20)R+C_c$ gives $21(h-R)\le h+20C_c$. For the maximizing tuple in (7b) this yields

$$
 H\le 5(h-R)-\tfrac23\log2
 \le\tfrac5{21}(2H+\log2+20C_c)-\tfrac23\log2,
 \qquad H\le\tfrac{100}{11}C_c .
$$

This gives a specific slope and an equation construction for the rank-deficient case. It leaves the constant and the rational points on that equation unresolved.

## 7. Remaining obstruction

A small mixed-rank or rank-deficient grid is not eliminated by a finiteness result. Even at the level of leading inequalities, a full-rank sign distribution with equal weights on the eight projective sign classes, $B/H=2$, $A/H=C/H=0$ and $\Lambda/H=8$ is compatible with (5), (7), (8) and (12) after ignoring bounded terms. No such grid is known. A contradiction will require extra arithmetic controlling such balanced configurations or an effective resolution of the remaining grids. In particular the lower bound in (3) is below the elementary upper scale $8H$ on $\Lambda$.

See the [audit and source comparisons](../audits/joint-radical.md) and the [exact checks](../code/check_joint_radical.py).
