# A genus-two obstruction on the axial slice $a=840/1369$

**9 December 2026.** Let $a,b$ be the two normalized offsets in the grid $1+ia+jb$, with $`i,j\in\{-1,0,1\}`$. Call an offset $b$ axial if $1+b$ and $1-b$ are rational squares. Define the product of the four corners by
```math
P_a(b)=(1-(a+b)^2)(1-(a-b)^2).
```
**Theorem.** For $a=840/1369$, the only rational axial $b$ for which $P_a(b)$ is a rational square is $b=0$. The same holds with $a$ and $b$ interchanged. This is an all-height exclusion on a single slice of the two-parameter problem.

The fixed offset is axial, since $1-a=(23/37)^2$ and $1+a=(47/37)^2$. In the parametrization $\delta(s)=4s(1-s^2)/(1+s^2)^2$, it equals $\delta(1/6)$.

## Why a nonzero second offset forces rank at least two

For any rational axial $0<a<1$, consider the genus-two curve
```math
C_a:\quad Y^2=(1+T)\big(T^2-(1-a)^2\big)\big(T^2-(1+a)^2\big).
```
The five roots $-1,\ \pm(1-a),\ \pm(1+a)$ are distinct. Since $P_a(T)$ is even, an axial $b$ with $P_a(b)$ square gives rational points at both $T=b$ and $T=-b$. There is also the base point at $T=0,\ Y=1-a^2$.

Every axial $b$ lies in $8\mathbf Z_2$. Write the two square roots of $1\pm b$ as $u/e,v/e$ with $\gcd(u,v,e)=1$. The equation $u^2+v^2=2e^2$ modulo four first forces $e$ odd and then forces $u,v$ odd. Hence $b=u^2/e^2-1$ is zero modulo eight. The same applies to $a$, so $1\pm a$ are 2-adic units. With $y=Y/(1-a^2)$ the model becomes
```math
y^2=f(T)=(1+T)\left(1-\frac{T^2}{(1-a)^2}\right)
                  \left(1-\frac{T^2}{(1+a)^2}\right).
```
Here $f\in\mathbf Z_2[T]$, $f(0)=1$. Choose the rational ordinate congruent to 1 modulo four at each of $T=\pm b$. This sign exists since $f(\pm b)\equiv1\bmod8$. Write $Q_+,Q_-$ for the resulting points and $Q_0=(0,1)$.

For completeness, the two divisor classes $[Q_\pm-Q_0]$ have independent 2-adic logarithms when $b\ne0$. Set $T=4X,\ y=1+2W$. The equation $W^2+W=(f(4X)-1)/4$ has integral coefficients and is smooth at $(0,0)$ in the special fiber. All three sections reduce to that point. The Abel–Jacobi map based at $Q_0$ extends on the smooth locus to the Néron model of the Jacobian, so these classes lie in its identity residue disk. Their logarithm pairings with $dT/y$ and $`T\,dT/y`$ are the primitives with zero constant term. This argument also applies when the Jacobian has bad reduction at 2. The formal-group justification and convergence are given in the [dyadic logarithm argument](slope-jacobian.md#two-independent-logarithms-on-the-hyperelliptic-quotients).

In fact the implicit solution $W(X)\in X\mathbf Z_2[[X]]$ gives $1/y=1+\sum_{n\ge1}c_nX^n$ with $c_n\in2\mathbf Z_2$. The two integrals have the form $T U(X)$ and $T^2V(X)/2$, where the nonconstant terms of $U,V$ are respectively $c_n X^n/(n+1)$ and $2c_n X^n/(n+2)$. For $X\in2\mathbf Z_2$ these have valuations at least $1+n-v_2(n+1)\ge1$ and $2+n-v_2(n+2)\ge2$. In particular $U(X)$ is odd, $U(X)\equiv U(-X)\bmod4$ and $V(\pm X)\equiv1\bmod4$. With $x=b/4$, the pairing matrix at $b,-b$ has determinant
```math
\frac{b^3}{2}\big(U(x)V(-x)+U(-x)V(x)\big).
```
The bracket is 2 modulo four. For $b\ne0$ this proves independence and implies $`\mathop{\mathrm{rank}}\nolimits\mathop{\mathrm{Jac}}\nolimits(C_a)(\mathbf Q)\ge2`$. Only integrality of the normalized coefficients at 2 enters the argument.

## An exact rank-one calculation

Put $A=840,\ D=1369=37^2$. On the unnormalized model of $C_a$, set $x=DT,\ v=37^5Y$. Then $v^2=F(x)=\prod_{r\in R}(x-r)$, where
```math
R=(-2209,-1369,-529,529,2209).
```
Indeed $D^5Y^2=(x+D)(x^2-(D-A)^2)(x^2-(D+A)^2)$, and $D^5=(37^5)^2$. The integral monic quintic therefore has the required rational isomorphism.

The existing [split two-descent checker](../code/check_slope_descent.py) accepts six integral finite branch points of a monic sextic. To use it directly, put $`h=\mathop{\mathrm{lcm}}\nolimits_{r\in R}|r|=1599760009`$, $`z=h/x`$ and $`w=z^3v/\sqrt{F(0)}`$. Here $`F(0)=43236757^2`$. The equation is
```math
w^2=z\prod_{r\in R}(z-h/r).
```
This gives the six integral branches $0,-724201,-1168561,-3024121,3024121,724201$ with the correct leading coefficient.

For the split descent, four squareclass coordinates determine the fifth via their product. The checker uses the real place and the primes $2,3,5,7,13,23,37,47,73,1789$, which include every prime dividing a branch difference on its integral quintic model. At each place it exhibits divisor classes up to the full dimension of the local Kummer image, namely two at the real place, six at 2, and four at an odd prime. On the resulting 44 global squareclass coordinates, the local conditions have rank 39 over $\mathbf F_2$. This bounds the dimension of $J(\mathbf Q)/2J(\mathbf Q)$ by five. Rational two-torsion contributes four dimensions because all six branch points are rational. The Mordell–Weil rank is therefore at most one. The squareclass descent and the unramified conditions away from the branch differences are standard. [Schaefer, *2-descent on the Jacobians of hyperelliptic curves*](https://www.sciencedirect.com/science/article/pii/S0022314X8571044X) and [Stoll, *Implementing 2-descent for Jacobians of hyperelliptic curves*](https://www.impan.pl/shop/publication/transaction/download/product/83397)

The exact rank can also be checked. On the original quintic, take the first four rational Weierstrass points in the displayed order and the point $(0,43236757)$, subtracting infinity from each. At a Weierstrass point replace its zero Kummer factor by $F'(r)$. Their images in $(\mathbf Q_2^\times/\mathbf Q_2^{\times2})^4$ have rank five over $\mathbf F_2$. Thus the Jacobian has rank exactly one. This contradicts the necessary rank two for every nonzero $b$. Finally, $b=0$ gives $P_a(0)=(1-a^2)^2$, proving the theorem.

From the repository root, run the [single-slice verifier](../code/check_corner_product_genus_two.py) with Python 3.9 or later. It uses only the standard library and the existing checker.

~~~console
$ python3 code/check_corner_product_genus_two.py
Integral quintic roots: (-2209, -1369, -529, 529, 2209)
Monic sextic branches: (0, -724201, -1168561, -3024121, 3024121, 724201)
Split descent: 44 generators, 39 constraints, rank <= 1.
Dyadic Kummer classes: 699 ed1 648 e69 400
Five independent rational classes modulo 2. Jacobian rank = 1.
~~~
