# A second linear test on the diagonal

**12 December 2026 · Proposed proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [First test and local conditions](edge-local-global.md) · [Implementation](../code/diagonal_tangent.py)

For the opposite-parity representative $x:y$ with both coordinates at most 1,000 and nonsquare norm, 84 ratios have locally soluble full curves. The [first descent](edge-local-global.md#a-computable-global-obstruction) leaves 45. **The combined test leaves seven**, using just the three diagonal equations after the initial local check. At $1547:192$ the first test is consistent, the full curve has points everywhere locally, and the second test gives a contradiction at two small primes.

The additional rows come from an elliptic curve. We derive them directly by valuations, without a rank computation. The procedure works at any height and is only a necessary condition.

## The test

Let $x,y$ be positive coprime integers, $x$ odd and $4\mid y$. Write

$$
L=x^2+y^2,\qquad m=x^2-y^2,\qquad n=2xy.
$$

Assume $L$ is nonsquare. We use $\chi_p$ for the Legendre symbol, $\mathrm{sf}$ for positive squarefree part and $\sim$ for equality of rational squareclasses.

**Proposition.** A rational point on the diagonal curve forces the following simultaneous conditions.

1. There is a squarefree $d\mid xy$ supported on odd primes congruent to $\pm1\bmod8$ with $\chi_p(d)=\chi_p(2)$ for $p\equiv1\bmod4$ dividing $m$, and $\chi_p(d)=1$ for $p\mid L$.
2. Put $D=\mathrm{sf}(n/d)$. Some squarefree product $j$ of primes $1\bmod4$ dividing $mL$ makes the following positive integer $h$ pass the tests below.

Let $\mathcal I_D$ consist of the primes $p\equiv3\bmod4$ for which $v_p(m)$ is odd and $\chi_p(D)=-1$. Then

$$
h=\gcd(x,D) j \prod_{p\in\mathcal I_D}p .
$$

The tests on $h$ are

$$
h\equiv1\bmod8,\qquad \chi_q(h)=1\quad(q\mid y,\ q\ \mathrm{odd}),\qquad
\chi_q\left(\frac{hD}{\gcd(h,D)^2}\right)=1\quad(q\mid x).
$$

All these conditions form **one affine linear system over $\mathbf F_2$**. Take exponent bits of $d,j$ as variables. The exponents of $D$ are the parities in $n$ plus those in $d$. The exponent at an inert prime in the displayed product is an affine linear function of these bits. The two characters of $h$ modulo 4 and of 2 modulo $h$ together detect $h\equiv1\bmod8$. At $q\mid x$ the exponents in $hD$ add modulo two, canceling $q$ itself. No trial over all subsets is required.

## From a diagonal point to two quadratic equations

Use coprime odd $a,b$ as in the [first test](edge-local-global.md). Put

$$
r=m/L,\quad s=n/L,\qquad
u=\frac{2ab}{a^2+b^2},\quad v=\frac{b^2-a^2}{a^2+b^2}.
$$

Both pairs are on the unit circle. Neither $u$ nor $v$ vanishes, since $a,b$ are odd and $v=0$ would force $L$ square by the center equation. The diagonal forms $F,G,H$ supply positive rational $f,g$ with

$$
f^2=F/H=1+rv,\qquad g^2=G/H=1-rv.
$$

Write $W=fg$. Then $W^2-u^2=s^2v^2>0$. We have

$$
1+u\sim 2L,\qquad 1+W\sim2,\qquad u+W\sim2d .
$$

Indeed the first two follow from $(a+b)^2$ and $(f+g)^2$ using that $H=L(a^2+b^2)/2$ is a square. For the third recall the Gaussian integers $\gamma=xb+i ya,\ \delta=xa+i yb$. Their product $\gamma\overline\delta$ is $d$ times a Gaussian square by the first proof. Its real part is $Lab=Hu$ and its absolute value is $HW$. The sum of the real part and the absolute value of $d(\alpha+i\beta)^2$ is $2d\alpha^2$.

Consider the following point $Q$ on the elliptic curve

$$
\mathcal E\colon Y^2=X(X-1)(X-r^2).
$$

Define $A=(1+u)/v,\ B=(1+W)/v,\ C=(u+W)/v$. Then

$$
X(Q)=AB,\qquad X(Q)-1=AC,\qquad X(Q)-r^2=BC,\qquad Y(Q)=ABC.
$$

The differences are direct identities. In particular the three squareclasses of $Q$ are $(L,Ld,d)$. Also

$$
X(2Q)=\frac{(X(Q)^2-r^2)^2}{4Y(Q)^2}=\frac1{v^2}>1 ,
$$

using $X(Q)-r^2/X(Q)=2(u+W)/v^2$. The point $P=(1+s,s(1+s))$ has $2P=(1,0)$ and squareclasses $(L,s,Ls)$, since $1+s=(x+y)^2/L$.

The point $Q+P$ is finite and is not of order two, because $2Q\ne 2P=-2P$. Its three squareclasses are the componentwise products, hence $(1,D,D)$. To see the multiplication rule, subtract the square of the line through $Q,P$ from the monic cubic. Evaluating at each cubic root shows that the product of the three corresponding abscissa differences is a square. The line is nonvertical by the same doubling argument.

Consequently we can write $L^2 X(Q+P)=Z^2/T^2$ with $Z,T$ positive coprime integers. There are nonzero integers $U,V$ satisfying

$$
Z^2-L^2T^2=D U^2,\qquad Z^2-m^2T^2=D V^2. \tag{1}
$$

The squarefree choice of $D$ clears the remaining denominators. In particular $Z>LT$. This step uses the usual full two-descent on an elliptic curve, as in [Carlson, *Edge ratios*, `2](https://aixiv.online/pdf/2612.02330), applied here to a different point and model. It refines a [positive-rank test](partial-square-gcd.md#a-curve-and-its-negative-twist-must-both-have-positive-rank) by specifying the class.

## The two tangent factors

Take

$$
h=\mathrm{sf}\big((Z-LT)(Z-mT)\big).
$$

The factors are tangent forms for the two conics in (1). Reversing one sign multiplies their product by $D$ modulo squares, so reversing both preserves its class.

* At an odd prime outside $Lmn$ each factor has even valuation. Indeed it cannot vanish with its opposite factor, by $\gcd(Z,T)=1$, and the product with its opposite has even valuation.
* If $q\mid y$ is odd, $L\equiv m\bmod q$. Choose simultaneous signs making both factors units. The product is then a nonzero square modulo $q$. At $q\mid x$ we have $L\equiv-m\bmod q$. Use opposite signs instead. This proves that $hD$ is a square locally there. Thus the part of $h$ over the odd primes of $n$ is exactly $\gcd(x,D)$, with the required characters after removing squares.
* At 2 we have $L\equiv m\bmod32$. Choose simultaneous signs so that both factors are odd or both have valuation one, using coprimality of $Z,T$. After dividing by their common power of 2 the odd parts agree modulo 8, giving $h\equiv1\bmod8$.
* Suppose $p\equiv3\bmod4$ divides $m$, and put $e=v_p(m)$. If $D$ is a square modulo $p$, then $p\nmid Z$, since the first equation with $p\mid Z$ would make $-D$ a square. The first factor has even valuation and the second is a unit. If $D$ is a nonsquare, the second equation forces $p^e\mid Z,V$. Indeed $v_p(Z^2-DV^2)=2\min(v_p(Z),v_p(V))$. Now $T$ is a unit and the first factor is a unit. Of $Z\pm mT$ the smaller valuation is $e$, and their sum of valuations is even. This gives exactly the exponent in the proposition.

Every prime of $L$ is $1\bmod4$. Allowing the remaining split primes of $Lm$ freely proves the assertion.

## An exclusion at 1547 to 192

Here $x=7\cdot13\cdot17,\ y=2^6\cdot3$, and

$$
L=2430073\ \mathrm{is\ prime},\qquad m=5\cdot37\cdot47\cdot271.
$$

The [finite local classification](edge-local-global.md#local-classification) gives points everywhere locally on the full curve. Carlson's three specified pairing signs are positive. The only eligible primes of $xy$ are 7 and 17. Modulo 37 the first is a square and the second a nonsquare, so 17 must occur in $d$. Modulo 5 both are nonsquares, forcing $d=17$. This passes at $L$ as well. Thus $D=546=2\cdot3\cdot7\cdot13$. It is a nonsquare modulo 47 and a square modulo 271. We get

$$
h=4277\cdot 5^i 37^j L^k,\qquad 4277=7\cdot13\cdot47.
$$

Modulo 3 the coefficient 4277 and the factor 5 are nonsquares, while 37 and $L$ are squares. Hence $i=1$. Modulo 7 the coefficient $4277\cdot546/49=47658$ is a square and only 5 among the three variable factors is a nonsquare. Hence $i=0$, a contradiction.

## Checks and limitations

```sh
python3 code/diagonal_tangent.py 1547 192
g++ -O3 -std=c++20 code/edge_local.cpp -o edge_local
./edge_local | python3 code/diagonal_tangent.py --census 1000
```

The [program](../code/diagonal_tangent.py) gives a subset of inconsistent rows when one exists. For the census it compares binary elimination with direct integer enumeration of $d,D,h$ for every locally soluble diagonal case in the box.

| Initial local test, nonsquare norm | Local | First descent passes | Both pass |
| --- | ---: | ---: | ---: |
| Diagonal | 16,587 | 8,384 | 2,702 |
| Full | 84 | 45 | 7 |

The last seven are $(231,16),(289,320),(371,920),(409,112),(563,920),(827,336),(895,336)$. A passing pair need not have a rational point. [Carlson's census](https://github.com/drew2apps/magic-square-of-squares-lean/blob/e0b37ddd8f8e8353c0dac4898ad3455e600e99b5/README.md) already excludes the full ratios in this range by a combination of methods. This comparison concerns the strength of one diagonal test. Square norms, for which the diagonal has $t=1$, require separate treatment.
