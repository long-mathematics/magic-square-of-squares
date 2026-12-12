# A uniform effective bound for one exceptional direction

**12 December 2026 · Proposed proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Arithmetic checks](../code/check_paired_wronskian.py)

**Theorem.** Suppose a primitive magic square of nine distinct positive squares has a Gaussian valuation relation with coprime absolute weights $M,M,N,N$, where $0<M<N$, and all nonextreme entries occur in the same column. Let $e$ be the center root and $C$ the gcd of the two roots in the exceptional opposite pair. Then

```math
C<2^{300},\qquad N<\exp(64\,000\,000),\qquad e<\exp(\exp(65\,000\,000)).
```

In particular this holds whenever the Gaussian valuation matrix has rank three and just [one direction of nonfull rows](rank-three-one-direction.md#2-rank-three-forces-paired-coefficients). The estimate is uniform even as $M/N$ approaches one.

The first bound comes from approximation and a Wronskian. It reduces the problem in this family to finitely many explicit quartics. For the other two bounds we use a theorem on integral points over number fields. These bounds are too large for direct enumeration. The argument leaves open the case of two exceptional columns and does not apply to rank four.

## 1. Setup and the common sign

We use [the previous interval theorem and its notation](paired-intervals.md#1-the-square-root-to-approximate). Put

```math
g=N-M,\qquad h=\lfloor N/g\rfloor\ge101,\qquad X=\sigma q^N,\qquad s_0=\rho q^{-g}.
```

Here $q$ is a square on the rational unit circle, of infinite order, and $\sigma,\rho$ are signs. Write $D$ for the positive reduced denominator of $\mathrm{Re}(q)$. It is an odd square at least 25, supported on primes congruent to 1 modulo 4. Write $2x=X+X^{-1}$ and $2y=Xs_0+(Xs_0)^{-1}$. The two quantities $x,y$ are ordered by increasing weight. We need the following rational square, with $F(s)^2=f(s)$ and $F(0)>0$.

| Placement | $W^2/4$ | $f(s)$ | $G(s)$ |
| --- | --- | --- | --- |
| Mixed | $(x-y+1)^2+4(1+x)(1-y)$ | $1-6s+s^2$ | $6(1-s)/F(s)$ |
| Light edges | $x^2+4y^2-1$ | $1+4s^2$ | $0$ |
| Light corners | $4x^2+y^2-1$ | $4+s^2$ | $0$ |

In all cases $0<|W|\le10$. Indeed $|x|,|y|<1$, and the two aligned expressions are 4 modulo 8 in the 2-adic integers, since both cosines are odd there.

For each $p^d\parallel D$ choose the Gaussian place with $v(q)=-d$. Write $O_p(j)$ for valuation at least $jd$. Crucially, [one sign of the rational number](rank-three-pairs.md#7-an-effective-procedure-for-a-single-exceptional-column) $W$ works at every such place. By the [square-root expansion](paired-intervals.md#1-the-square-root-to-approximate),

```math
W=XF(s_0)+G(s_0)+O_p(N-g).
```

At the conjugate places use the same formula with $X,s_0$ replaced by $X^{-1},s_0^{-1}$. Away from $D$ the quantities $X^{\pm1},s_0^{\pm1},W$ are integral, as is clear on expanding $W^2$.

The denominator primes are exactly the exceptional primes. At each such $p$, writing $p^a\parallel e$, the two light columns contribute a combined pole order $4a=Nd$. The exceptional Gaussian exponent has magnitude $a(1-2g/N)$ by [the row equation](rank-three-one-direction.md#2-rank-three-forces-paired-coefficients). The [Gaussian factorization](gaussian-descent.md#2-the-gaussian-encoding) gives $v_p(C)=2ag/N=dg/2$, since an odd prime divides both roots to the same common power as the two coordinates of their Gaussian encoding. Thus

```math
C^2=D^g.
```

We prove $D^g<2^{600}$ without an upper bound on $h$.

## 2. A simultaneous approximation

Use $s$ as a variable and write $U^{\ast}(s)=U(1/s)$. Set

```math
\begin{array}{c|ccc}
 & d_0 & k & \ell\\ \hline
\text{mixed}&4&\lfloor h/7\rfloor&1\\[0pt]
\text{aligned}&3&\lfloor h/5\rfloor&2
\end{array}
\qquad r=h-k-1,\qquad H=h+k+r=2h-1.
```

We claim there exist integer Laurent polynomials $A,P,Q,T$ with exponents in $[-h,h]$, each of coefficient one-norm less than $2^{11h}$, satisfying

```math
\begin{gathered}
0\ne A=A^{\ast},\quad \mathrm{supp}(A)\subseteq[-r,r],\qquad
\mathrm{supp}(P)\subseteq[-r,h-k],\quad Q=P^{\ast},\\[0pt]
R=(1-s)T=R^{\ast},\qquad
AF-P=O(s^{h+k+1}),\qquad AG-R=O(s^k).
\end{gathered}
```

Take $T=R=0$ in the aligned cases. The orders here are at zero.

**Construction.** Before clearing denominators let $A$ have $n=r+1$ unknown integer coefficients, with opposite exponents using the same unknown. Denote coefficient extraction by $[i]$. Keep the terms of $AF$ through exponent $h-k$ as $P$. Require $`[i](AF)=0`$ for $h-k<i\le h+k$. In the mixed case form $R$ by reflecting the nonpositive terms of $AG$ to make a symmetric Laurent polynomial. Require $`[i](AG)=[-i](AG)`$ for $1\le i<k$ and impose the extra equation $R(1)=0$. This last condition allows division by $1-s$. The total number of equations is $m=3k$ in the mixed case and $m=2k$ otherwise. In both cases $n\ge2m$.

**Sizes.** Use $b=4^H$ for light corners and $b=1$ otherwise. Through degree $H$, the coefficients of $bF,bG$ are integers of absolute value at most $8\cdot6^H$. For the mixed case $1/F$ has integer coefficients by expansion of $((1-s)^2-4s)^{-1/2}$. Its coefficient of degree $i$ is at most $6^i$ by factoring the quadratic using $3\pm\sqrt8$ and bounding both factors coefficientwise by $(1-6s)^{-1/2}$. Multiply by $f$ or $6(1-s)$. The other bounds follow from the binomial series and $4^i\binom{\pm1/2}{i}\in\mathbf Z$.

Each equation multiplied by $b$ has coefficient one-norm at most $32h^2 6^H$. For the last equation this counts fewer than $2h$ coefficients of $AG$, each using fewer than $2h$ terms. Put $L=2^{\lfloor11h/2\rfloor}$. We have

```math
128h^3 6^{2h-1}\lt L\qquad(h\ge101).
```

It suffices to check $101,102$ and compare growth over two steps. Each row therefore takes fewer than $(L+1)^2$ values on the integer box $[0,L]^n$. Two box points have the same image. Use their difference and multiply each of $A,P,Q,R$ by $b$. These polynomials are integral, as is $T=R/(1-s)$. Each coefficient before division has size at most $16hL6^H$, including those of $A$. Division uses partial sums, so the one-norm of any of the required polynomials is at most $64h^3L6^H<2^{11h}$.

## 3. Transporting the approximation through differentiation

Use the following lists, omitting their fourth entries in the aligned cases.

```math
U=(A,P,Q,T),\qquad V=(1,F,F^{\ast},1/F).
```

Define $B=4f(s)/s$ in the mixed case and $B=4f(s)f(1/s)$ otherwise. It has poles of order $\ell$ at zero and infinity. For $j\ge0$ take the row with entries

```math
U_{i,j}(s)=B(s)^j[t^j]\left(
U_i(s(1+t))\,\frac{V_i(s)}{V_i(s(1+t))}\right).
```

The ratios use formal expansions at $t=0$ with constant term 1. Every entry is an integer Laurent polynomial and

```math
\lVert U_{i,j}\rVert_1\le2^{12h+24j}.
```

Here are details for both assertions. Each nonconstant ratio has the form $(1+\delta/f_0)^{\pm1/2}$ with $f_0=f$ or $f^{\ast}$ and $\delta=f_0(s(1+t))-f_0(s)$. The quotient $B/(4f_0)$ is integral Laurent, since $f^{\ast}=f/s^2$ in the mixed case. At most $j$ binomial factors are needed, so $B^j$ clears all denominators. For sizes, sum coefficient one-norms in $s$ with weights $2^{-a}$ for degree $a$ in $t$. This submultiplicative norm is at most $2^h\lVert U_i\rVert_1$ for $U_i(s(1+t))$, and at most $40$ for $\delta$ because $\lVert f_0\rVert_1\le8$ and its exponents have magnitude at most two. For each binomial term of index $a\le j$ we have $\lVert B^j/f_0^a\rVert_1\le4^j 8^{2j}$. The extraction costs at most $2^j$. Thus the remaining factor is at most $(j+1)2^j4^j8^{2j}40^j\le2^{24j}$.

Suppose now that $D^g\ge2^{600}$. Set

```math
J=\left\lceil(12d_0+2)h/600\right\rceil+d_0-2.
```

For $h\ge101$,

```math
600(k-\ell J)>12h+24J+5.
```

The difference increases by a fixed positive integer on adding 4,200 to $h$ for mixed pairs or 600 for aligned pairs. The [integer check](../code/check_paired_wronskian.py) verifies the first period, with minimum margins 175 and 811 respectively.

Evaluate the rows against the constant vector

```math
c=(W,-X,-X^{-1},-(1-s_0)).
```

Write $E_j=\sum_i c_iU_{i,j}(s_0)$. We claim

```math
E_j\in D^{g(k-\ell j)}\mathbf Z[i]\qquad (0\le j\le J).
```

At a chosen place, first remove the factor $B^j$ from the row. The first two entries retain the order $h+k+1$ of $AF-P$, since differentiation in this form acts on $P/F-A$ by substitution of $s(1+t)$ and coefficient extraction, then multiplication by $F(s)$. The order of a series in $s$ cannot decrease. Likewise $G A-(1-s)T$ keeps order at least $k$ by using $T/(1/F)-6A$ in the mixed case. The first entry has pole order at most $r$ and the third at most $h-k$ at zero. All formal expansions here have coefficients integral at the odd primes in question.

Consequently the four possible errors, in units of $d$, have valuations at least

```math
(h+k+1)g-N,\qquad kg,\qquad N-g-rg,\qquad N-(h-k)g.
```

Each is at least $kg$. At the conjugate place use the expansion at infinity and interchange $P,Q$. For the fourth entry the required approximating factor is $G(1/s)/(1-s)=-6/(sF^{\ast}(s))$. Its square is $36/f(s)$, so the formal ratio in the row is exactly the same as for $1/F$. Division of the error by $1-s$ gains one order at infinity, which is returned on multiplying back. The substitution sends $1/s$ to $(1/s)/(1+t)$ and again preserves orders. Restoring $B^j$ loses at most $\ell jg$ in units of $d$ at either place. This proves the claim, as all other finite places see integral terms.

At the complex place $|E_j|\le14\cdot2^{12h+24j}<D^{g(k-\ell j)}$. The quotient of $E_j$ by that power of $D$ is a Gaussian integer of modulus less than one. Thus **all the rows through $J$ annihilate $c$ at $s_0$**.

## 4. Why so many vanishing rows are impossible

Work with analytic germs near $s_0$, choosing local branches of the $V_i$. These are nonzero and regular there, and $B(s_0)\ne0$. In fact no root of $f$ lies on the unit circle. Consider the functions $Y_i=U_i/V_i$. The vanishing from Section 3 says that

```math
Y=\sum_i c_i V_i(s_0)Y_i
```

has order at least $J+1$ at $s_0$, by Taylor expansion. **This is a nonzero function.** The first summand is $WA$, nonzero and rational in $s$. Every other summand has trace zero to $\mathbf C(s)$ from the field generated by $F,F^{\ast}$. Indeed each is a rational multiple of a square root of a nonsquare, since the defining quadratics have simple roots. This works also when the two radicals generate the same quadratic extension.

Choose any basis among the $Y_i$ for their span over $\mathbf C$, of size $d_1\le d_0$. Take the determinant $\mathcal D(s)$ of the corresponding columns of the first $d_1$ rows, starting at $j=0$. It is a nonzero integer Laurent polynomial. To see this, factor $V_i(s)$ from each column and $B(s)^js^j/j!$ from row $j$. What remains is the Wronskian of the basis. Independent analytic germs have nonzero Wronskian, as is seen by taking constant linear combinations with distinct initial orders and using the Vandermonde determinant on those orders.

We may replace one column of this Wronskian by $Y$ and its derivatives, changing the determinant by a nonzero constant. Its order at $s_0$ is therefore at least $J+1-(d_1-1)$. None of the removed factors vanishes or has a pole there. Hence

```math
\mathrm{ord}_{s_0}\mathcal D\ge J+2-d_0.
```

The primitive integral minimal polynomial of $s_0$ has leading coefficient $D^g$. Indeed $s_0$ is nonreal, and $s_0+s_0^{-1}$ has reduced denominator exactly $D^g$ by the valuations at the primes over $D$. Clear a Laurent monomial and apply Gauss's lemma. The leading coefficient, hence the one-norm, must be at least $(D^g)^{J+2-d_0}$. On the other hand the row estimates give

```math
\lVert\mathcal D\rVert_1
\le d_0!\,2^{12d_0h+12d_0(d_0-1)}
<2^{(12d_0+2)h}
\le (D^g)^{J+2-d_0}.
```

This contradiction proves $C^2=D^g<2^{600}$.

## 5. From the gcd to the center

For fixed $s=s_0$ the equation $(XW)^2=P_s(X)$ is a quartic. In descending powers the coefficients are

```math
\begin{array}{c|ccccc}
\text{mixed} & f(s)&12(1-s)&24-6(s+s^{-1})&12(1-s^{-1})&f(1/s)\\[0pt]
\text{aligned} & f(s)&0&6&0&f(1/s).
\end{array}
```

A direct calculation gives the **same discriminant** in all three cases,

```math
\mathrm{disc}(P_s)=4096(s^2+1)^4(s^2+4)(4s^2+1)/s^6.
```

It is nonzero since $|s|=1$ and $s$ has infinite order. Work over $K=\mathbf Q(i)$ with $S$ consisting of the complex place and all places over $D$. The coefficients and both $X,XW$ are $S$-integral.

Use A. Bérczes, J.-H. Evertse and K. Győry, [*Effective results for hyper- and superelliptic equations over number fields*, Theorem 2.2](https://arxiv.org/pdf/1301.7168#page=4), [Publ. Math. Debrecen 82 (2013), 727–756](https://doi.org/10.5486/PMD.2013.5748). For degree $n=4$, field degree $d_K=2$, absolute discriminant 4 and $u=|S|$, their logarithmic height estimate gives

```math
h_{\rm abs}(X)\le
(4nu)^{212 n^4 u} 4^{8n^3} Q_S^{20n^3}
\exp(50n^4 d_K\widehat h).
```

Here $Q_S$ is the product of the finite prime norms, at most $D$ because $D$ is a square. Also $u\le95$, since the product of the first 48 positive integers bigger than one and congruent to one modulo four exceeds $2^{300}>\sqrt D$. The joint coefficient height including 1 satisfies $\widehat h\le\log64+2g\log D<845$ by the displayed coefficients. Thus $\log h_{\rm abs}(X)<64000000$. Since $h_{\rm abs}(X)=N\log(D)/2>N$, the bound on $N$ follows.

For an explicit center estimate write $L_0=D^N$. The reduced denominators of $x,y$ divide $L_0$. Use the [two quadratic forms](rank-three-pairs.md#1-two-determinant-tests) on the offsets normalized by $e^2$, interchanging $x,y$ if the light pair consists of the edges and restoring the original cosine signs for aligned pairs. Multiply the forms by $L_0^4(1-x^2)(1-y^2)$, obtaining integral forms with coefficients bounded by $8L_0^4$ in absolute value. Their difference is nonzero. Its rational zero direction has primitive integral coordinates $u_0,v_0$ of magnitude at most $16L_0^4$ by the rational root theorem, removing coordinate factors if necessary.

Writing the normalized offsets as $\lambda(u_0,v_0)$, one of the cleared forms gives $\lambda^2$ as a ratio of positive integers with denominator at most $2^{14}L_0^{12}$. In lowest terms $\lambda$ has denominator exactly $e^2$ by primitivity and coprimality of the direction. Thus $e^4\le2^{14}L_0^{12}$. This proves the stated center estimate.

The argument yields an enumeration procedure. List the square denominators $D$ and circle points $q$ with $D^g<2^{600}$. Test the allowed exponents and the two rational forms, recover the possible scales, and check the original nine entries. The large exponent bound is the main obstacle to running this procedure. A more direct approach would exclude the circle points at all exponents by congruences.

## Reproduction

Run the [interval checker](../code/check_paired_intervals.py) for the input $h\ge101$ and the [additional checks](../code/check_paired_wronskian.py) for Sections 2–5.

~~~sh
python3 code/check_paired_intervals.py
python3 code/check_paired_wronskian.py
~~~

The latter checks the integer margins over complete periods, the three quartic discriminants and the numerical estimates. It also tests the differentiation construction on exact rational functions in sample cases. The proof for arbitrary orders and weights is given above.
