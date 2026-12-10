# At most one nonzero scale under the abelian Chabauty rank condition

Let $C=C_{u,v}$ be the smooth curve of the nine square entries at an admissible reduced slope, and $`J=\mathop{\mathrm{Jac}}\nolimits(C)`$. Its genus is $321$. For each $`I\subset S=\{\pm u,\pm v,\pm(u+v),\pm(v-u)\}`$ of size at least three, write $D_I$ for the smooth model of $y^2=\prod_{c\in I}(1+cT)$ and $J_I$ for its Jacobian. The rational isogeny $J\sim\prod_I J_I$ and the common local parameter $t\in8\mathbf Z_2$ for any square are proved in the [slope calculation](slope-jacobian.md).

**Theorem.** If the $\mathbf Q_p$-span of $\log J(\mathbf Q)$ has dimension less than $321$ for $p=2$ or $p=3$, at most one positive rational scale $t$ can give a nondegenerate square on this slope. In particular,

```math
\mathop{\mathrm{rank}}\nolimits J(\mathbf Q)<321
\quad\Longrightarrow\quad
\#C(\mathbf Q)\in\{256,768\}.
```

Thus two distinct positive scales force the rational logarithms to span the full $321$-dimensional Lie algebra. For a single positive scale the previously established lower bound is $312$. The theorem also yields an explicit test that can eliminate the remaining scale using the *coefficients* of a global annihilating differential. All these implications are unconditional.

## Using the two signs of the same scale

Write $\ell_I$ for the dimension of the $\mathbf Q_2$-span of $\log J_I(\mathbf Q)$. These dimensions add under the isogeny. A square gives points at $T=t,-t$ with the sign of $y$ chosen independently on the branch through $(0,1)$. For genus one and two the corresponding logarithms already span the full Lie algebra, by the [two-logarithm determinant](slope-jacobian.md#two-independent-logarithms-on-the-hyperelliptic-quotients). Any deficiency in those factors therefore excludes the slope.

The remaining nine factors have genus three, coming from subsets of size seven or eight. On any one with $\ell_I<3$ choose a nonzero differential $(\alpha+\beta T+\gamma T^2)dT/y$ that annihilates the rational logarithms. Its local primitive based at $(0,1)$ must vanish at both signs of any solution. For the full eight-element subset symmetry already gives a [genus-two scale test](two-adic-scale.md). We allow an arbitrary omitted coefficient here.

Set $T=8X$. On the prescribed branch put

$$
h(X)=\prod_{c\in I}(1+8cX)^{-1/2}=\sum_{n\ge0} h_nX^n .
$$

We have $`h_0=1`$ and $`2^{n+1}\mid h_n`$ in $`\mathbf Z_2`$ for $`n\ge1`$. Indeed, the coefficient of $`X^n`$ in one factor is $`(-2c)^n\binom{2n}{n}`$, with the binomial coefficient even when $`n>0`$. Each nonconstant product contributing to $`h_n`$ retains the extra factor of two. On $`X\in\mathbf Z_2`$ integration agrees with the Jacobian logarithm, also at bad reduction, by the [smooth formal chart at <i>T</i>=0](slope-jacobian.md#two-independent-logarithms-on-the-hyperelliptic-quotients).

For $j=0,1,2$ let $`F_j(X)=\int_0^X w^j h(w)\,dw`$. For $X\ne0$ and $z=X^2$, take the two rows

```math
\begin{aligned}
O_j(z)&=\frac{F_j(X)-F_j(-X)}{2X}
=\sum_{\substack{n\ge0\\n+j\ {\rm even}}}
 \frac{h_n}{n+j+1}z^{(n+j)/2},\\[0pt]
E_j(z)&=\frac{F_j(X)+F_j(-X)}{X^2}
=\sum_{\substack{n\ge0\\n+j\ {\rm odd}}}
 \frac{2h_n}{n+j+1}z^{(n+j-1)/2}.
\end{aligned}
```

All six series lie in $R=\mathbf Z_2\langle z\rangle$, the ring of power series with integral coefficients tending to zero $2$-adically. The divisibility of $h_n$ absorbs the denominators. In particular the only terms with $n=0$ are $O_0=1+\cdots$, $E_1=1+\cdots$ and $O_2=z/3+\cdots$. Reducing coefficientwise modulo two gives

```math
\begin{pmatrix}O_0&O_1&O_2\\ E_0&E_1&E_2\end{pmatrix}
\equiv
\begin{pmatrix}1&0&z\\0&1&0\end{pmatrix}.
```

At a square these rows kill the column $(\alpha,8\beta,64\gamma)^{\mathsf T}$. The first two columns have determinant in $1+2R$, a unit in $R$. Thus $\gamma=0$ already excludes the slope. Otherwise Cramer's rule gives series $A_I,B_I\in R$, independent of the putative scale, with

$$
\frac{\alpha}{64\gamma}=A_I(z),\qquad
\frac{\beta}{8\gamma}=B_I(z),\qquad z=(t/8)^2.
$$

Here $A_I\equiv-z$ and $B_I\equiv0$ modulo two. Thus $-A_I$ is an isometry on $\mathbf Z_2$. The divided difference between distinct arguments equals one modulo two, since every divided difference of an integral power series in $R$ is integral. This proves that the differential permits at most one $z$, hence at most one positive $t$. If there is a deficiency anywhere on $J$ these arguments either exclude the slope or give uniqueness. The [exact sign-orbit count](nonabelian-slope-descent.md#an-exact-point-count-target) completes the proof.

## Tests for excluding the last orbit

Put $s=v_2(t)\ge3$. The same rows give the following necessary conditions on *every* nonzero annihilator of a deficient genus-three factor at a solution:

$$
\begin{gathered}
\alpha\gamma\ne0,\qquad v_2(\alpha/\gamma)=2s,\qquad
2^{-2s}\alpha/\gamma\equiv5\pmod8,\\
4\beta/\alpha+\sum_{c\in I}c\ \in\ 2^{2s-4}\mathbf Z_2 .
\end{gathered}
$$

For a seven-element subset omitting $d\in S$, the sum is $-d$. For the full set, evenness gives $\beta=0$ at a solution. If two deficient factors give different values of $v_2(\alpha/\gamma)$, this alone excludes a common scale. One can also invert $-A_I$ digit by digit in $\mathbf Z_2$ and test both the second equation and the agreement between factors to any desired precision. A discrepancy at finite precision certifies the exclusion.

For the congruences, both $A_I$ and $B_I$ have zero constant term. Dropping the terms that vanish modulo eight, the two rows become

$$
(1,\ h_1z/3,\ z/3),\qquad
(h_1,\ 1+h_2z/2,\ h_1z/2).
$$

The expansions of $O_2/z$ and $E_2/z$ have the same stated precision after dividing by $z$. Using $h_1=-4\sum c$ and $8\mid h_2$ in the two equations yields $A_I/z\equiv-1/3$ and $B_I/z\equiv-h_1/6$ modulo $8R$. Their constant terms are exactly $-1/3$ and $-h_1/6$. Thus $B_I/A_I-h_1/2\in8zR$, where the common $z$ is canceled and $A_I/z$ is invertible. Substitution of $z=(t/8)^2$ gives all the claims, using the fact that an odd square equals one modulo eight.

## A second prime at every slope

Every genuine scale is also in $3\mathbf Z_3$, as follows by reducing opposite pairs of squares modulo three. The smooth chart at $(0,1)$ and its logarithm on this disk are described in the [3-adic diagonal argument](ternary-scale.md). Set $T=3X$ and $z=X^2$. In this section let $h_n$ denote the coefficients of $\prod_{c\in I}(1+3cX)^{-1/2}$. Then $h_0=1$ and $3^n\mid h_n$, since the binomial coefficients of exponent $-1/2$ have denominators that are powers of two.

Form $O_j,E_j$ as above. For genus three multiply the third column by three, to absorb the leading denominator in $`\int X^2\,dX`$. In $\mathbf Z_3\langle z\rangle$ the result reduces modulo three to

```math
\begin{pmatrix}O_0&O_1&3O_2\\ E_0&E_1&3E_2\end{pmatrix}
\equiv
\begin{pmatrix}1&(h_1/3)z&z\\0&1&0\end{pmatrix}.
```

Indeed, for every $n\ge2$ and $0\le j\le2$ we have $n-v_3(n+j+1)\ge1$, and the surviving terms with $n=0,1$ are displayed. For a genus-one factor $O_0$ is a unit, so the two signed integrals cannot both vanish. For a genus-two factor the first two columns have unit determinant, so both logarithms together span its Lie algebra. These lower-genus arguments use only the columns present in that genus.

At genus three the scaled rows must kill $(\alpha,3\beta,3\gamma)^{\mathsf T}$. Thus a nonzero annihilator again requires $\gamma\ne0$ and fixes $-\alpha/(3\gamma)$ as a series in $z$ congruent coefficientwise to $z$ modulo three, with zero constant term. This series is an isometry on $\mathbf Z_3$. At a nonzero scale one must have

$$
v_3(\alpha/\gamma)=2v_3(t)-1\ge1,\qquad
3^{-v_3(\alpha/\gamma)}\alpha/\gamma\equiv-1\pmod3 .
$$

This proves the theorem when the deficient logarithms are at three. Here the coefficients of the annihilator are $3$-adic and must be computed at three.

## What remains for 767

The directions of the *global* logarithms carry arithmetic information here. For any admissible slope and any nonzero $X\in\mathbf Z_2$, the eight numbers $1+8cX$ have local square roots. At $z=X^2$ the displayed two-row matrix on every genus-three factor has a one-dimensional kernel. These locally constructed lines simultaneously admit the prescribed scale, including all the additive identities among the coefficients. More generally, at any admissible slope, infinitely many positive rational scales satisfy the square conditions over the reals and at every prime in any prescribed finite set $P$. Indeed, put
```math
M=8\prod_{\substack{\ell\in P\\ \ell\text{ odd}}}\ell,\qquad t_k=\frac{M}{1+kM}\quad(k=1,2,\ldots).
```
At two each $1+ct_k$ belongs to $1+8\mathbf Z_2$. At each odd $\ell\in P$ it belongs to $1+\ell\mathbf Z_\ell$. These groups consist of local squares. For large $k$ the entries are all positive, and the nine distinct coefficients give distinct entries. Consequently testing only the square conditions at a fixed finite set of primes always leaves infinitely many candidate scales. Mordell–Weil or Selmer restrictions can impose further conditions on those candidates.

A proof of $767$ could use an incompatibility among the actual global annihilators, or an additional higher-level Selmer equation. The isometry and the dimensions alone leave one possible nonzero orbit. We have established neither a uniform deficiency of the logarithm space nor such an incompatibility at every slope.
