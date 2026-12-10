# A simultaneous sieve on the two cubic elliptic covers

**Research note · 8 December 2026.** Put
```math
H(t)=t^3-t+1,\qquad G(t)=2t^3-3t^2-2t+4,\qquad C:\ w^2=H(t)G(t).
```

**Theorem.** Every rational point in the half-integral branch $v_2(t)=-1$ satisfies
```math
2t\equiv1\pmod{16},\qquad t\equiv10\pmod{19}.
```
In particular this excludes all the subdisks with odd $j\ge3$ in [the dyadic classification](genus-two-second-field.md#2-which-dyadic-disks-can-contain-points). Both this branch and the branch $t\equiv-2\pmod{16}$ satisfy $t\equiv22$ or $41\pmod{43}$. Further necessary residues appear below. The sieve leaves neighborhoods of $1/2$ and $-2$ and does not prove uniqueness in them.

## 1. Divide each lift by two after subtracting a known point

Let $\alpha$ be a root of $H$, $\beta$ a root of $G$, $K_1=\mathbb Q(\alpha)$, $K_2=\mathbb Q(\beta)$, and $L=K_1K_2$. The compositum has degree nine. Choose $t_0=1/2$ or $-2$ according to the branch. By the [first](genus-two-descent.md#4-a-direct-cubic-field-test-for-every-rational-point) and [second](genus-two-second-field.md) squareclass calculations, the ratios at $t$ and $t_0$ of $(t-\alpha)G(t)$ and $(t-\beta)H(t)$ are squares in the respective fields.

Use $(a,F)=(\alpha,G)$ on side one and $(\beta,H)$ on side two. Write $r$ for the root in the other field, $d=(t_0-a)F(t_0)$ and $c=dF(a)$. The lift and its Weierstrass model are
```math
V^2=d(t-a)F(t),\qquad X=\frac c{t-a},\qquad Y=\frac{cV}{(t-a)^2},
```
```math
E:\quad Y^2=B(X)=X^3+dF'(a)X^2+dc\frac{F''(a)}2X+dc^2 [t^3]F.
```
Here $[t^3]F$ denotes the leading coefficient. Denote the lift by $Q$ and the point with $t=t_0,V=d$ by $T$. In each case $\eta=c/(r-a)$ generates $L$ over the base field and is a root of $B$.

The elliptic Kummer map $P\mapsto X(P)-\eta$ modulo squares has kernel $2E(K_i)$, by [Stoll, §4](https://doi.org/10.4064/aa98-3-4) applied in genus one. Its value on $Q-T$ is represented by
```math
\frac{X(Q)-\eta}{X(T)-\eta}
=\frac{t-r}{t_0-r}\frac{t_0-a}{t-a}.
```
This is a square in $L$ by **both** cubic square tests, since $H/G$ is a square at both abscissas. Hence on each side
```math
Q_i=T_i+2R_i,\qquad R_i\in E_i(K_i).
```
There is no global rational 2-torsion over the respective fields since the cubics $B$ are irreducible. Changing the sign of the lift replaces $R_i$ by $-R_i-T_i$.

## 2. Finite candidate spaces for the halves

We bound the Kummer classes of $R_i$ as in the [rank calculation for the zero disk](genus-two-zero.md#2-a-certified-upper-bound-of-one-for-the-rank). The [PARI/GP certificate](../code/genus_two_joint_sieve.gp) verifies the following arithmetic separately for both $t_0$.

* The degree-nine field has signature $(1,4)$ and certified class number one. Its primes over 2 have residue degrees 3 and 6, and those over 5 have degrees $1,2,2,2,2$. All are unramified.
* The cubics $B$ are integral at odd places. Outside 2 and 5 their discriminants have valuation at most one, so every valuation of a Kummer image above those places is even. Indeed a negative abscissa valuation is even by the cubic equation. For an integral abscissa a simple root can contribute at only one degree-one prime. A double residual root at discriminant valuation one gives a ramified quadratic factor with residue degree one, separated from the simple root. The norm is square in either case. A triple residual root would give discriminant valuation at least two after translation.
* On side two each dyadic prime has a unique extension of residue degree three, so the norm also forces even valuations there.

Thus $-1$, four fundamental units and prime generators above 5 suffice on side two. On side one include the two prime generators above 2 as well. There are 10 and 12 generators respectively. We impose the local Kummer condition at all places above 2 and 5. If $B$ has $m$ local irreducible factors, the local dimension is $m-1$ plus the local degree over $\mathbb Q_2$ at dyadic places. This follows from the local 2-torsion and the formal group.

| Side | Dimensions at places over 2 | Dimensions at places over 5 | Rank of constraints | Remaining dimension |
|---|---|---|---:|---:|
| One | 4 | 1, 2 | 7 | 5 |
| Two | 1, 2 | 1, 2 | 7 | 3 |

For each place the routine `samples` supplies explicit abscissas. The checker verifies that $B$ there is a local square and that the Kummer columns span the stated dimension. It records valuations modulo two and unit classes modulo squares using residue rings modulo 8 or 5 respectively. These rings suffice by Hensel's lemma. The left kernel of the local sample columns gives the constraints on global generators. This supplies upper bounds without requiring the ranks of the elliptic curves or generators of their Mordell–Weil groups.

## 3. Joint reduction at odd primes

There are at most $32\cdot8=256$ pairs of classes. The sieve requires a **common** value of $t$ in $\mathbb P^1(\mathbb F_p)$ for the two sides and all tested places above each $p$.

First require that $HG$ be square modulo $p$. At each linear root $v$ of either cubic require that $(t-v)H(t)$ have the class of $(t_0-v)H(t_0)$, allowing zero in the test. We can use $G(t)$ instead of $H(t)$ if the latter vanishes, because the two values have square ratio over $\mathbb Q$. For $t$ reducing to infinity the leading coefficients of $HG$ and $(t-v)H(t)$ are 2 and 1, and their degrees are even. These tests are necessary also for rational parameters with denominators.

Next take every place of $K_i$ over $p$ of residue degree one or two for which $F$ has a root in the residue field $k$. At the selected primes the model has good reduction, $c$ is a unit and $T$ has integral coordinates. Enumerate $R\in E(k)$, including the origin. For each root $r'$ of $F$ in $k$, write $e=c/(r'-a)$. Evaluate the component of the Kummer map using
```math
1\text{ at the origin},\qquad B'(e)\text{ at }(e,0),\qquad X(R)-e\text{ otherwise}.
```
These are the specializations of the local unit squareclasses. At a simple root this follows by removing the square $Y^2$ from the cubic equation, and at infinity from the leading term of $X$ in the formal parameter. The global classes are evaluated in the tensor basis $a^i r^j$, $0\le i,j\le2$. The checker tests every linear component and may discard information from other factors, which only enlarges the surviving sets.

For a matching class reduce $T+2R$ and retain the resulting $a+c/X$ if rational over $\mathbb F_p$. The origin gives $a$, and $X=0$ gives infinity. Intersect these residue sets for each fixed pair of **global** classes. A pair with no common residue at even one prime is impossible.

| Prime just imposed | Pairs remaining for $1/2$ | Pairs remaining for $-2$ |
|---:|---:|---:|
| 19 | 96 | 256 |
| 43 | 48 | 128 |
| 79 | 48 | 64 |
| 97 | 36 | 64 |
| 101 | 28 | 48 |
| 107 | 8 | 48 |

The crucial extra output is that for **all eight pairs** in the first column, the second class localizes to zero at the linear dyadic place of $K_2$. This is the direct kernel check in `secondlocal` and `run`. By the Kummer map it gives $Q_2-T_2\in4E_2(\mathbb Q_2)$ at this place.

## 4. The half-integral branch has only one surviving dyadic disk

Write $s=2t$, $\lambda=2\beta$ at the linear place, and $j=v_2(s^3-3s^2-4s+16)$. The cubic has just one odd root $\lambda$ in $\mathbb Z_2$, simple modulo 2, so $v_2(s-\lambda)=j$. At $s=1$ this valuation is one. As in the dyadic classification $j$ is positive and odd.

On side two use the translated coordinates $X'=16(X+c/\beta)$ and $Y'=64Y$. The checker verifies $v_2(c)=-6$, $v_2(\beta)=-1$ and
```math
Y'^2=4096B(X'/16-c/\beta)\equiv X'^3+X'+1\pmod4.
```
Every integral point has even $X'$, since an odd input gives 3 modulo four. At such an integral point $Y'$ is odd and the tangent slope has valuation $-1$, so doubling gives a point in the formal subgroup. A nonintegral point is already in that subgroup. Write $\mathcal F_m$ for the formal points with $z=-X'/Y'\in2^m\mathbb Z_2$, including the origin. It follows that $2E_2(\mathbb Q_2)\subseteq\mathcal F_1$ and $4E_2(\mathbb Q_2)\subseteq\mathcal F_2$ by the formal doubling series.

On the other hand
```math
X'=\frac{16ct}{\beta(t-\beta)},\qquad v_2(X')=-1-j,\qquad v_2(z)=\frac{1+j}{2}.
```
Thus $T_2\in\mathcal F_1\setminus\mathcal F_2$ while $j\ge3$ would give $Q_2\in\mathcal F_2$. This contradicts $Q_2-T_2\in4E_2(\mathbb Q_2)$. Consequently $j=1$ and the square condition forces $s\equiv1\pmod{16}$.

## 5. A final local test on side one

For $t_0=1/2$ we now have $m=v_2(t-t_0)\ge3$, unless $t=t_0$ itself. At the inert dyadic prime of $K_1$ take $X'=4X$, $Y'=8Y$. This is an integral model since $v_2(c)=v_2(d)=-2$. Here $v_2(Y'(T_1))=1$ and
```math
v_2(X'(Q_1)-X'(T_1))=m+2.
```
The product of the difference and sum of the ordinates is divisible by $2^{m+2}$, and their difference from one another has valuation two. After a local sign choice the sum has valuation two. The chord through this lift and $-T_1$ has slope of valuation $-m$, so their sum belongs to $\mathcal F_m$ over the unramified cubic completion. In this model the formal doubling series has the form $2z+O(z^3)$ since inversion is $-z$. It maps $\mathcal F_k$ onto $\mathcal F_{k+1}$ for $k\ge1$ by Hensel's lemma after rescaling. In particular $\mathcal F_3\subseteq4E_1(K_{1,2})$.

Since changing the lift sign replaces $R_1$ by $-R_1-T_1$, the local class of $R_1$ must lie in the span of the classes of $T_1$ and the local 2-torsion. This also holds for $t=t_0$. There is one nonzero local 2-torsion point, with abscissa $c/(\lambda/2-\alpha)$. It suffices to test its Kummer component at the degree-six prime of $L$, where $\beta$ has valuation one. The approximation $\lambda\equiv303\pmod{1024}$ follows from the simple root test. Replacing $\lambda$ by 303 changes the abscissa by a quantity of valuation at least nine, while the difference from $\eta$ has valuation $-2$. This gives the same squareclass.

The test reduces eight pairs to four. The four sign choices of the two known lifts account for all four classes. The following are projections of the final sets onto individual primes, with no additional compatibility asserted between entries of different rows.

| $p$ | Half-integral $t$ | $t\equiv-2\pmod{16}$ |
|---:|---|---|
| 19 | 10 | 2, 14, 15, 17 |
| 43 | 22, 41 | 22, 41 |
| 79 | 31, 34, 40, 41, 70 | 7, 18, 28, 53, 55, 57, 77 |
| 97 | 49, 76 | 14, 32, 47, 64, 72, 95 |
| 101 | 27, 44, 51, 99 | 6, 26, 27, 37, 44, 51, 60, 72, 99 |
| 107 | 23, 54, 62, 73 | 4, 11, 24, 26, 28, 30, 32, 68, 78, 96, 105 |

Run `gp -fq -s 128M code/genus_two_joint_sieve.gp` from the repository root to reproduce the calculation. The sieve proves necessary conditions at all heights. It does not bound the height of a remaining rational point.
