# The fixed normalized step 24/25

An order-three magic square of nine distinct positive rational squares cannot have either step equal to $24/25$ of the central entry in absolute value. On this entire parameter line, the product of the four corner entries already fails to be a rational square in the positive, nondegenerate range. Two quartics give independent proofs.

## The corner product

Divide the entries by the central square and write them as $1+ia+jb$ for $`i,j\in\{-1,0,1\}`$. Change the sign or order of the steps to put $a=24/25$. The three entries $1-a,1,1+a$ are already squares with roots $1/5,1,7/5$. Strict positivity requires $|b|<1/25$ and distinctness requires $b\ne0$.

The corner product is $P=((1+a)^2-b^2)((1-a)^2-b^2)$. Put $z=25b$. Then $625^2P=(z^2-1)(z^2-2401)$. We claim that the only finite rational abscissas on
```math
w^2=(z^2-1)(z^2-2401)
```
are $z=0,\pm1,\pm49$. Indeed $(X,Y)=(z^2,zw)$ belongs to
```math
E_1:\quad Y^2=X(X-1)(X-2401).
```
Its rational group consists of $O,(0,0),(1,0),(2401,0)$. Conversely the four nonzero abscissas listed for the quartic give $w=0$ and $z=0$ gives $w=\pm49$. Thus $0<|z|<1$ supplies no rational point. The group computation can be reproduced in PARI/GP with the two lines below. The first two entries of the rank output are its lower and upper bounds. [PARI elliptic curve documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank) · [LMFDB record for Cremona 210e5](https://www.lmfdb.org/EllipticCurve/Q/210e5/)

~~~gp
E=ellinit([0,-2402,0,2401,0]);
[ellrank(E),elltors(E)[1]]
~~~

The output is $`[[0,0,2,[\,]],4]`$. Here is an independent certificate. Substituting $X=4x+801$, $Y=8y+4x$ gives $y^2+xy=x^3-120050x-16020000$. This equation has $c_4=5762401$ coprime to its discriminant $2^2 3^2 5^4 7^8$. Consequently it is minimal at each bad prime and has multiplicative reduction there. Its conductor is $N=210$. Counting points on the reduced projective cubics gives $`a_p=p+1-\#E_1(\mathbf F_p)`$ equal to $1,1,1,-1$ at $2,3,5,7$ respectively. The local signs there are $-a_p$ and the real sign is $-1$, giving global sign $+1$. [Local root numbers for semistable curves, §2](https://doi.org/10.1112/blms.12931)

By modularity and the Mellin-transform series at the center, $L(E_1,1)/2=\sum_{n\ge1}(a_n/n)q^n$ for $q=\exp(-2\pi/\sqrt{210})$. The first six coefficients $a_n$ are all one by the multiplicative Euler factors and coprime multiplicativity. The Hasse bound and the Euler product give $|a_n|\le d(n)\sqrt n\le2n$, where $d(n)$ counts divisors. Since $2\pi/\sqrt{210}>2/5$ and $\exp(2/5)>1+2/5+(2/5)^2/2>10/7$, we have $q<7/10$. Thus
```math
\frac{L(E_1,1)}2\ \ge\ q-\frac{2q^7}{1-q}
>q\left(1-\frac{2(7/10)^6}{1-7/10}\right)>0 .
```
The analytic-rank-zero theorem gives rational rank zero. For torsion, the good reductions at 11 and 13 each have 16 points, so the rational torsion is 2-primary. The halving calculation below applies to $E_1$ as well, using the nonsquares $-1,-2400,2400$. Its three nonzero points of order two therefore exhaust the torsion. [Cremona, central-value series, §2.13](https://wstein.org/edu/Fall2003/252/references/cremona-algs/Cremona-Algorithms_for_modular_elliptic_curves.pdf) · [Rubin on Kolyvagin's theorem](https://wstein.org/edu/Fall2003/252/references/rubin-kolyvagin/)

In the rational parametrization $a=4r(1-r^2)/(1+r^2)^2$ of the first pair $1\pm a$, this excludes the entire line $r=1/2$ (equivalently $r=1/3$ in the canonical interval), with the second parameter free. For example, taking $b=4s(1-s^2)/(1+s^2)^2$ with $s=1/n$ supplies infinitely many distinct positive $b<1/25$ tending to zero. Each gives five square entries and fails to complete. The conclusion fixes the normalized step $a$. A different $a$ with the same ratio $a:b$ is a different specialization.

## An independent four-entry quartic

Multiplying the four entries $1\pm b$, $1/25\pm b$ and multiplying the result by $25^2$ gives the necessary equation $y^2=(1-b^2)(1-625b^2)$. For $b\ne0$, the substitution $X=1/b^2$, $Y=y/b^3$ gives a point on
```math
E:\quad Y^2=X(X-1)(X-625).
```
We show algebraically that $`E(\mathbf Q)=\{O,(0,0),(1,0),(625,0)\}`$. Thus its quartic's only nonzero abscissas are $b=\pm1,\pm1/25$, all with $y=0$. At $b=0$ the two ordinates are $\pm1$.

## A 2-isogeny descent

For a curve $Y^2=X(X^2+AX+B)$ with integral coefficients, the descent map $\alpha$ takes $O$ to the unit squareclass, $(0,0)$ to the class of $B$, and any other point to the class of $X$. The 2-isogenous curve has coefficients $A'=-2A$, $B'=A^2-4B$. Tate's rank formula gives $`2^{r+2}=|\mathop{\mathrm{im}}\nolimits\alpha_E|\,|\mathop{\mathrm{im}}\nolimits\alpha_{E'}|`$. The possible classes are signed squarefree divisors $d$ of $B$. A class arising from a nonzero abscissa requires coprime integers $u,v$ and an integer $w$ with
```math
w^2=d u^4+A u^2v^2+(B/d)v^4.
```
Indeed, substituting $X=d(u/v)^2$ gives this equation, and its integral right-hand side forces the rational $w$ to be integral. The support bound also follows directly since $v_p(X)$ must be even at every prime $p\nmid B$ where it is nonzero. [Dixit, Murty and Pathak, §2](https://www.imsc.res.in/~anupdixit/rankproblem.pdf#page=2)

For $E$ we have $(A,B)=(-626,625)$. Negative abscissas give a negative right-hand side on $E$, so the possible classes are $1$ and $5$. For $5$, the covering quartic has value $2\bmod3$ for every primitive pair. Thus the first image has order one.

The isogenous curve is $E':Y^2=X(X+576)(X+676)$, with $A'=1252$ and $B'=624^2$. Its possible classes are generated by $-1,2,3,13$. The points $(-576,0)$ and $(624,31200)$ give the independent classes $-1$ and $39$. Modulo the subgroup they generate, the three nonidentity cosets have representatives $2,3,6$. Because the image is a group containing the subgroup, it suffices to exclude these representatives.

| Curve | Class $d$ | Modulus | Distinct normalized quartic residues | Square residues among them |
|---|---:|---:|---:|---:|
| $E$ | 5 | 3 | 1 | 0 |
| $E'$ | 2 | 5 | 2 | 0 |
| $E'$ | 3 | 5 | 2 | 0 |
| $E'$ | 6 | 256 | 16 | 0 |

For each prime power in the table, at least one of $u,v$ is a unit. Dividing by its fourth power gives the cases $(1,t)$ and $(t,1)$, including $t=0$. The checker tests both for every residue $t$. This proves that the second image has order four and $r=0$.

## Torsion and the dyadic check

The cubic has distinct roots modulo both 7 and 11. Counting its points at each prime gives 8, including infinity. By good reduction, a prime divisor of the rational torsion order other than 7 must divide 8, and 7 itself is excluded by reduction at 11. All torsion is therefore 2-primary. There are three nonzero rational points of order two.

For any point $P=(X,Y)$ with $Y\ne0$ and any root $e$ of the cubic, write $e',e''$ for the other two roots. The duplication formula in the coordinate $X-e$ gives
```math
X(2P)-e=\left(\frac{(X-e)^2-(e-e')(e-e'')}{2Y}\right)^2.
```
No nonzero point of order two can be a double. For targets with abscissa $0,1,625$, respectively, subtract the roots $1,625,1$ to obtain $-1,-624,624$, none a rational square. This rules out order four and every larger power of two. It proves the claimed list of rational points and the quartic classification.

There is also a direct check for a would-be square. Clearing denominators and making the central and axial roots primitive makes them all odd, by their opposite sums modulo four. All five squared entries are then $1\bmod8$, so $v_2(b)\ge3$. The proposed point has $v_2(X)=-2k$ for $k\ge3$, hence $v_2(Y)=-3k$. The duplication formula with $e=0$ gives $v_2(X(2P))=-2k-2$. The iterated doubles would be distinct, contradicting rank zero.

Run the standard-library certificate from the repository root. [Verifier](../code/check_polynomial_specialization.py)

~~~sh
python3 code/check_polynomial_specialization.py
~~~
