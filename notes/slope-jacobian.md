# A valid square forces rank at least 312 on its slope Jacobian

**9 December 2026.** Fix a ratio of the two steps in the array of nine squared entries. The smooth curve parametrizing all squares at that ratio has genus 321. If the ratio admits even one square of nine distinct positive rational squares, its Jacobian has Mordell–Weil rank at least **312** over $\mathbf Q$. The proof produces 312 classes with linearly independent logarithms over $\mathbf Q_2$. This gives a rank obstruction at each fixed slope, complementary to the [genus computation for lines through solutions](lines-through-solutions.md) and the [fixed-slope rank tests](slope-ranks.md).

## The curve at a fixed slope

The entries of an order-three magic square can be written, in an appropriate order, as $E+iA+jB$ for $`i,j\in\{-1,0,1\}`$, with center entry $E$. Exchange or negate the steps to write $A=hu$, $B=hv$, where $0<u<v$ are coprime integers and $v\ne2u$. These restrictions are equivalent to distinctness of the nine offsets at $h\ne0$. Put
```math
S=\{\pm u,\ \pm v,\ \pm(u+v),\ \pm(v-u)\},\qquad T=h/E.
```
Dividing every entry by the center square gives $1$ and the eight quantities $1+cT$, $c\in S$. Let $C$ be the smooth projective curve with function field
```math
\mathbf Q(T)\big(\sqrt{1+cT}:c\in S\big).
```
The simple zero at $-1/c$ belongs to only one factor, so the eight square classes are independent even over $\overline{\mathbf Q}(T)$. The deck group $`G=\{\pm1\}^S`$ acts over $\mathbf Q$. The degree-256 map to the $T$-line has inertia two at its eight finite branch points and at infinity. At infinity all eight factors have a simple pole, and over the algebraic closure their ratios are local squares. Riemann–Hurwitz gives $2g(C)-2=256(-2+9/2)=640$.

Suppose a valid square occurs at $T=t$. Clear denominators of its roots and divide out their common factor. Opposite entries sum to $2E$. If the center root were even, reduction modulo four would make every root even, contradicting primitivity. With odd center root, reduction modulo four instead makes both roots in every opposite pair odd. Hence all nine entries are $1\bmod8$. Both integer steps $A,B$ are therefore multiples of eight. Since $\gcd(u,v)=1$, $h$ is a multiple of eight and $E$ is odd. In particular $0\ne t\in8\mathbf Z_2$. All eight values $1+ct$ are nonzero rational squares. The same is true at $-t$, since $S=-S$.

## Two independent logarithms on the hyperelliptic quotients

For $I\subset S$ of size $d\ge3$, write $D_I$ for the smooth projective curve $y^2=f(T)$ with $f(T)=\prod_{c\in I}(1+cT)$. Its genus is $g_I=\lfloor(d-1)/2\rfloor$. Let $Q_0=(0,1)$. At each of $T=\pm t$, choose the rational square root of $f(T)$ congruent to $1\bmod4$ and denote the resulting points by $Q_+,Q_-$. Let $D_+,D_-$ denote the rational divisor classes $[Q_+-Q_0],[Q_--Q_0]$ on $`J_I=\mathop{\mathrm{Jac}}\nolimits(D_I)`$.

We show that $D_+$ has nonzero logarithm whenever $g_I\ge1$. If $g_I\ge2$, the logarithms of $D_+$ and $D_-$ are linearly independent. The regular differentials used are $dT/y$ in the first case and also $`T\,dT/y`$ in the second. They belong to the usual basis $`T^j\,dT/y`$, $0\le j<g_I$, for either parity of $d$.

To work at 2, set $T=4X$, $y=1+2Y$. The new affine model
```math
Y^2+Y=\frac{f(4X)-1}{4}
```
has integral coefficients and is smooth at $(0,0)$ in the special fiber, since the derivative with respect to $Y$ is a unit. All three sections specialize to this point because $\pm t/4\in2\mathbf Z_2$ and $(y-1)/2\in2\mathbf Z_2$. On the smooth locus the Abel–Jacobi morphism based at $Q_0$ extends to the Néron model of $J_I$ by the Néron mapping property. Thus the whole formal neighborhood of $(0,0)$ maps into the formal group at the identity. This argument applies at bad reduction. [Néron mapping property, Theorem 5.7.25](https://math.mit.edu/~poonen/papers/Qpoints.pdf#page=157)

The implicit solution is $Y(X)\in X\mathbf Z_2[[X]]$. Write
```math
(1+2Y(X))^{-1}=1+\sum_{n\ge1} b_nX^n,\qquad b_n\in2\mathbf Z_2.
```
The invariant differential on the Jacobian corresponding to a regular differential on the curve pulls back to that differential under the Abel–Jacobi map. The pairing of its formal logarithm with that differential therefore pulls back to the unique formal primitive with constant term zero. These primitives converge throughout $X\in2\mathbf Z_2$. Indeed, an invariant differential on the smooth formal group becomes integral after a fixed scalar multiplication. Integrating its homogeneous term of degree $n-1$ in radial coordinates introduces at most the denominator $n$, so evaluating at formal coordinates in $2\mathbf Z_2$ then converges. The resulting characteristic-zero formal logarithm is additive, so it annihilates torsion. This identifies the power-series integrals below with the group logarithms at both rational points.

At $T=4X$ the two pairings are
```math
T U(X),\qquad \frac{T^2}{2}V(X),\qquad
U(X)=1+\sum_{n\ge1}\frac{b_nX^n}{n+1},\qquad
V(X)=1+\sum_{n\ge1}\frac{2b_nX^n}{n+2}.
```
For $X\in2\mathbf Z_2$ the respective terms after the constants have valuations at least $1+n-v_2(n+1)\ge1$ and $2+n-v_2(n+2)\ge2$. Consequently $U(X)$ is odd, $U(X)\equiv U(-X)\bmod4$, and $V(\pm X)\equiv1\bmod4$. For the middle congruence, changing the sign of $X$ changes an odd-degree term by twice a term divisible by two.

It follows that the first pairing at $t$ has valuation $v_2(t)$. When $g_I\ge2$, take $x=t/4$ and the two rows of pairings, first at $t$ and then at $-t$. Their determinant is
```math
\frac{t^3}{2}\big(U(x)V(-x)+U(-x)V(x)\big).
```
The bracket is $2\bmod4$, so the determinant has valuation exactly $3v_2(t)$. This proves the two assertions about logarithms.

## Independent characters and the rank bound

For each $I$, the finite map $\pi_I:C\to D_I$ takes $y$ to the product of the chosen square roots indexed by $I$ on function fields. Its pullback on Jacobians has finite kernel because $`\pi_{I,*}\pi_I^*=[\deg\pi_I]`$. The same identity on Lie algebras shows that pullback preserves independence of logarithms. The image belongs to the eigenspace of the character $\chi_I((s_c))=\prod_{c\in I}s_c$. Indeed each deck transformation induces either the identity or $y\mapsto-y$ on $D_I$. The latter acts as $-1$ on degree-zero divisor classes because a point plus its involute is a fiber of the map to $\mathbf P^1$ and all such fibers are linearly equivalent. Distinct characters have independent eigenspaces in characteristic zero, including over $\mathbf Q_2$.

| Subset size $d$ | $g_I$ | Number of subsets | Independent classes per subset |
|---:|---:|---:|---:|
| 3 | 1 | 56 | 1 |
| 4 | 1 | 70 | 1 |
| 5 | 2 | 56 | 2 |
| 6 | 2 | 28 | 2 |
| 7 | 3 | 8 | 2 |
| 8 | 3 | 1 | 2 |

The resulting $126+2(56+28+8+1)=312$ pulled-back rational classes have independent logarithms. In particular $`\mathop{\mathrm{rank}}\nolimits J(C)(\mathbf Q)\ge312`$.

## Consequences for the fixed-slope problem

A verified rank upper bound of **311 or less** excludes a valid square on that slope. The same deduction works if an individual quotient has rank below its required entry in the last column. Under the hypothesis of a valid square the space of regular differentials annihilating $J(C)(\mathbf Q)$ at 2 has dimension at most $321-312=9$. The nine possible dimensions come from the genus-three factors, at most one from each. The dimensions of all the distinct quotient Lie algebras already sum to 321, and every genus-one and genus-two factor is spanned by the constructed logarithms.

A rank between 312 and 320 remains compatible with the usual strict rank condition for Chabauty's method. Applying the method still requires an upper bound or a computed annihilator and a rational-point analysis on that slope. The rank bound above is conditional on a valid square and gives no uniform upper bound as the slope varies. [Stoll, *Rational points on curves*, §4](https://www.mathe2.uni-bayreuth.de/stoll/papers/JA2009-paper.pdf#page=12)
