# Short multiplicative relations and elliptic descent

**Research note · 8 December 2026.** We use Gaussian valuations to obtain exact relations on rational unit circles. The resulting curves have several small elliptic quotients. We include descent proofs, so these exclusions do not require a conjecture on the magic-square surface.

## Statement

Let $N=(n_{pj})$ be the [Gaussian valuation matrix](valuation-rank.md) of a primitive magic square. A relation is a nonzero integer vector $h$ with $Nh=0$. Divide out its gcd. Write the magnitudes of its four coefficients in increasing order, with repetitions. **None of the following cases is possible**, in any order or with any signs.

| Magnitudes | Angular relation after orientation |
|---|---|
| $(1,1,1,1)$ | Two angles have the same sum as the other two |
| $(0,1,1,1)$ | One angle is the sum of two |
| $(0,1,1,2)$ | Three angles form an arithmetic progression |

In particular **if all four opposite pairs are coprime pairs of roots, the matrix has rank four**. Indeed every row divided by its maximum then has four signs. For a rank-three matrix, choose three independent sign rows. Each cofactor of this $3$ by $4$ matrix is zero or $\pm4$ by subtracting one row from the others and using the determinant bound $3^{3/2}<8$. Hence the primitive relation has entries in $`\{0,1,-1\}`$. Support one or two would force a zero column or two columns equal up to sign. Support three is impossible by parity, and the first case of the table excludes support four. Lower ranks are [already excluded](valuation-rank.md).

## From prime valuations to angles

Use normalized offsets $(a,b,c,d)=(a,b,a+b,a-b)$ with center 1. For each offset choose a rational unit vector
$U_j=\exp(i\theta_j)$ whose imaginary part is that offset and whose real part is $1\bmod4$ in $\mathbb Z_2$. In the [Gaussian construction](gaussian-descent.md), one takes $(z_j/e)^2$ or its negative conjugate. The two choices have opposite odd real parts and preserve the offset. Each $U_j$ is itself a square in the rational unit circle.

This can reverse signs of columns, which we allow in $h$. The valuation of $U_j$ at the chosen prime over $p$ is $2n_{pj}$. Thus $\prod U_j^{h_j}$ is a Gaussian unit. Since all imaginary parts are multiples of 8 and all real parts are 1 modulo 4, **the unit is 1**. Conversely the unit identity implies the valuation relation. This is the step where the 2-adic normalization removes a possible minus sign. Angles below are taken modulo $2\pi$. Half sums and half differences have rational sine and cosine because the original vectors are squares. Their cosines are odd at 2, since a rational square root of each $U_j$ has odd real part and even imaginary part.

In the proofs, if two angles agree up to sign modulo $\pi$, their absolute sines coincide. The distinctness hypothesis excludes this as well as every zero sine. We use the elliptic calculations at the end of the note.

## Four unit coefficients

Let the angles for $a,b,c,d$ be $\alpha,\beta,\gamma,\delta$. Up to the symmetries of the offsets the relation reads

$$
\alpha+\beta=\pm(\gamma+\delta).
$$

Indeed interchanging the corners negates $d$ while leaving $c$ unchanged, and negating the second corner interchanges $c,d$. These operations first make the edge coefficients agree and then make the corner coefficients agree. Let $H=(\alpha+\beta)/2$, $K=(\alpha-\beta)/2$, $L=(\gamma-\delta)/2$ and $s=\sin^2 H$. The two half sums have the same squared sine and cosine. Neither squared value is zero. Addition formulas give

$$
\frac{(a+b)^2}{s}+\frac{(a-b)^2}{1-s}=4,\qquad
\frac{4a^2}{s}+\frac{4b^2}{1-s}=4.
$$

The first equation uses $\cos^2 K+\sin^2 K=1$ and the second uses $L$. Subtract, put $t=b/a$, and solve for $s$ to get

$$
s=\frac{(1-t)(3+t)}{4(1-t-t^2)},\qquad
1-s=\frac{(1+t)(1-3t)}{4(1-t-t^2)}.
$$

The common denominator cannot vanish for rational $t$. Since $s(1-s)$ is a nonzero rational square, so is $(1-t)(3+t)(1+t)(1-3t)$. With $r=(1+t)/(1-t)$ the latter product equals $16r(2r+1)(2-r)/(r+1)^4$. Hence $x=-2r$ yields a point with nonzero ordinate on

$$
E_4:\quad y^2=x(x-1)(x+4).
$$

The descent below rules this out.

## Three unit coefficients

A chosen triple has an additive relation on its sines of coefficient magnitudes $1,1,1$ or $2,1,1$. In the first case the angular relation gives $\sin(u+v)=\pm\sin u\pm\sin v$ after orienting the angles. For equal signs cancel $2\sin((u+v)/2)$, and for opposite signs cancel $2\cos((u+v)/2)$. Either a canceled factor vanishes, or the resulting equality of cosines or sines up to sign forces $u$ or $v$ to be a multiple of $\pi$. All possibilities are forbidden.

In the second case write $\sin u+\sin v=2\sin w$, where $u,v$ are the signed edge angles. Set $H=(u+v)/2,\ K=(u-v)/2$. Then $\sin H\cos K=\sin w$. The relation gives $w=\pm2H$ or $w=\pm2K$. The first forces $\cos K=\pm2\cos H$, impossible by the oddness at 2. The second gives $\sin H=\pm2\sin K$. Thus for $z=\sin K$ both $1-z^2$ and $1-4z^2$ are nonzero rational squares. This gives a point with $x=4z^2$ and nonzero ordinate on

$$
E_-:\quad y^2=x(x-1)(x-4),
$$

again impossible.

## A doubled coefficient

Orient the three angles to be $w+\theta,w-\theta,w$. The unit vector for $\theta$ is a quotient of squares, hence is a square. Write $C=\cos\theta$ and $S=\sin\theta$. Neither $C$ nor $S$ vanishes, since either would identify the first two absolute sines. The additive relation is

$$
r\sin(w+\theta)+s\sin(w-\theta)+t\sin w=0.
$$

Choose the overall sign and order so $r\ge |s|>0$. Expanding gives

$$
((r+s)C+t)\sin w+(r-s)S\cos w=0.
$$

If $r=s=1$, then $C=-t/2$. The possibilities $\pm1,\pm1/2$ conflict with distinctness or rationality of $S$. If $r=1,s=-1$, then $\tan w=-2S/t$ with $|t|=1$ or 2. Both $1-S^2$ and $1+4S^2/t^2$ are nonzero squares. When $|t|=1$, use $x=-4S^2$ on $E_4$. When $|t|=2$, use $x=-S^2$ on $E_1:y^2=x(x-1)(x+1)$. Each would have nonzero ordinate.

It remains to take $r=2$, $s=\pm1$, $|t|=1$. Replacing $\theta$ by $\theta+\pi$ allows $t=1$ since $-1$ is a square in the rational circle. The sum of the squares of the two coefficients of $\sin w,\cos w$ is a rational square, as this coefficient vector is a rational multiple of $(\cos w,-\sin w)$. Put $u=S/(1+C)$, so $C=(1-u^2)/(1+u^2)$ and $u\ne0$.

* For $s=-1$ the squared length is $2(1+C)(5-4C)$. Substitution gives $4(1+9u^2)/(1+u^2)^2$, so $1+9u^2$ is a square. Also $1+u^2=1/\cos^2(\theta/2)$ is a rational square because the phase $e^{i\theta}$ is a square on the rational circle. Thus $(1+u^2)(1+9u^2)$ is a square. Hence $x=9u^2$ is a positive square abscissa on $E_+: y^2=x(x+1)(x+9)$. No such abscissa occurs.
* For $s=1$ the squared length is $8C^2+6C+2=4(u^4-3u^2+4)/(1+u^2)^2$. Write $v^2=u^4-3u^2+4$ and $X=(v+2)/u^2$. Then $(X^2-1)u^2=4X-3$. Thus $x=4X-3,\ y=4u(X^2-1)$ give a point with nonzero ordinate on $E_7:y^2=x(x-1)(x+7)$. This too is impossible.

## Two equal pairs of coefficients

We can also exclude $(1,1,2,2)$ whenever the equal magnitudes group the two corners together and the two edges together. The same sign reductions as in the four-unit case apply. Write $H$ for the half sum of the two angles with coefficient magnitude 2. The other half sum equals $\pm 2H$ modulo $\pi$. Put $x=\cos 2H$, $z=\sin 2H$ and $t=b/a$. Neither $x$ nor $z$ vanishes, since otherwise one of the two pairs has coincident absolute offsets.

**Doubled edges.** Here $\sin^2((\gamma+\delta)/2)=(1-x)/2$ and $\sin^2((\alpha+\beta)/2)=1-x^2$. As above the addition formulas imply

$$
1+2(2x^2-1)t+t^2=8x^2((1+x)+(1-x)t^2).
$$

The discriminant divided by four is $4x^2(16x^4-15x^2+3)$. A rational root requires $v^2=16z^4-17z^2+4$ because $x^2=1-z^2$. Set $X=(v+2)/z^2$, so $(X^2-16)z^2=4X-17$. The point $(4X-17,4z(X^2-16))$ has nonzero ordinate on $E_{33}: y^2=x(x+1)(x+33)$, excluded below.

**Doubled corners.** Now $\sin^2((\alpha+\beta)/2)=(1-x)/2$ and $\sin^2((\gamma+\delta)/2)=1-x^2$. This time

$$
1+2xt+t^2=1+t^2(1-x^2)/x^2,
\qquad t=-2x^3/(2x^2-1).
$$

Substituting in $a^2/(1-x^2)+b^2/x^2=1$ gives $a^2=(1-x^2)(2x^2-1)^2$. For $L=(\gamma-\delta)/2$, the equation $a=\sin((\gamma+\delta)/2)\cos L$ implies $\cos^2 L=\cos^2(4H)$. Consequently $L=\pm4H$ modulo $\pi$. The edge angles are therefore, up to sign and multiples of $\pi$, $2H$ and $6H$. Their valuation columns are proportional. This second relation is independent of the original one, contradicting [rank at least three](valuation-rank.md).

### What happens for mixed placements?

By the same square symmetries we may take the unit coefficients at $a,c$ and the doubled ones at $b,d$. Write $x=\cos(\beta\pm\delta)$ with the sign from the doubled coefficients. Its sine is nonzero, and $x$ is odd at 2. The sign $\sigma$ records the product of the two unit coefficient signs. If the doubled signs disagree, replace $x$ by $-x$ in what follows. Squaring the sine addition formulas gives the necessary equation

$$
1+(1+t)^2+2\sigma(1+t)(2x^2-1)
=4x^2\big(t^2+(1-t)^2+2xt(1-t)\big).
$$

For $\sigma=-1$ the discriminant divided by $16x^2$ is the following quartic, so we require $4x^4+12x^3-15x^2-12x+12$ to be a square. For $\sigma=1$ the nonzero root is $t=4x^2(2x-3)/(8x^3-8x^2+1)$. Substitution into the equation for the doubled pair gives

$$
a^2=\frac{(1-x^2)(8x^3-8x^2+1)^2}{(8x^3-12x^2+4x-1)(16x^3-12x^2-4x-1)}.
$$

In this last branch the only possible exceptional offset is $d$. Indeed for any center prime at most one column is nonextreme. In a $(1,1,2,2)$ relation a nonextreme column must have coefficient 2 and valuation zero, by adding the other three signed coefficients. For such a prime $p^k\parallel e$ the doubled-pair product has one zero valuation and one valuation of magnitude $2k$ in the squared phases, so $v_p(x)=-2k$. The displayed formula for $t$ gives $t\equiv1\bmod p$, excluding an exception at $b$. Thus all primes with exceptions in this branch are $1\bmod8$ by the [edge residue test](quartic-reciprocity.md). This does not rule out the branch.

There is also a finiteness conclusion for **both** mixed branches. For $\sigma=1$, since $1-x^2$ is a square, the product of the two cubics must be a square. It is squarefree of degree six, giving a genus-two curve. For $\sigma=-1$, the rational vector of real part $x$ is a square in the rational circle, so $x=(u^2-1)/(u^2+1)$ for rational $u$. The required square becomes

$$
w^2=u^8-16u^6+126u^4+80u^2+1.
$$

This polynomial is squarefree, giving genus three. Squarefreeness in both calculations can be checked by Euclidean division modulo 7. By [Faltings' theorem](https://doi.org/10.1007/BF01388432) each curve has only finitely many rational points. Each $x$ leaves finitely many $t$ by the displayed quadratic, then finitely many $a,b$ by the doubled-pair equation, which has nonzero right side $1-x^2$. Hence only finitely many primitive squares can arise from the mixed placements. The [follow-up calculations](rational-points.md) resolve the lifting question.

## Elliptic certificates

For $y^2=x(x^2+Ax+B)$ use [the standard 2-isogeny descent formula](https://www.math.kent.edu/~yu/research/comp.pdf#page=3). Write $I,I'$ for the square-class images on this curve and the dual with coefficients $-2A,A^2-4B$. Then $2^{\mathrm{rank}}=|I||I'|/4$. Classes are represented by signed squarefree divisors $b$ of $B$. The necessary primitive equation is

$$
n^2=b r^4+A r^2s^2+(B/b)s^4.
$$

The following are upper bounds on the images, sufficient for rank zero.

| Curve | $(A,B)$ | $I$ contained in | $I'$ contained in | Reason |
|---|---|---|---|---|
| $E_1$ | $(0,-1)$ | $`\{\pm1\}`$ | $`\{1,2\}`$ | Dual abscissas nonnegative |
| $E_4$ | $(3,-4)$ | $`\{\pm1\}`$ | $`\{1,5\}`$ | Exclude $b=2$ modulo 8, dual abscissas nonnegative |
| $E_7$ | $(6,-7)$ | $`\{1,-7\}`$ | $`\{1,2\}`$ | Exclude $b=-1$ modulo 16, dual abscissas nonnegative |
| $E_-$ | $(-5,4)$ | $`\{1\}`$ | $`\{\pm1,\pm3\}`$ | Nonnegative abscissas and exclude $b=2$ modulo 8 |
| $E_{33}$ | $(34,33)$ | $`\{\pm1,\pm33\}`$ | $`\{1\}`$ | Exclude $b=3$ modulo 64 and dual $b=2$ modulo 3, dual abscissas nonnegative |

The class of $B$ belongs to $I$, so in the second and third rows exclusion of the specified class also excludes its product with $B$. The three modular tests use $2r^4+3r^2s^2-2s^4$, $-r^4+6r^2s^2+7s^4$, and $2r^4-5r^2s^2+2s^4$. Taking at least one of $r,s$ odd gives no square in the stated modulus. For $E_{33}$ the class $-1$ occurs at $(-1,0)$. Thus excluding 3 also excludes $-3,\pm11$. The two primitive forms are $3r^4+34r^2s^2+11s^4$ and $2r^4-68r^2s^2+512s^4$. The [checker](../code/check_rank_characters.py) exhausts the primitive residues. The curve $E_+$ is the dual of $E_-$ and has the same rank.

Good reduction gives counts $(4,8)$ at 3 and 5 for $E_1$, and $(4,4)$ at 3 and 7 for $E_4$, at 3 and 5 for $E_7$, and at 5 and 7 for $E_{33}$. Thus all four have only the four rational points of order dividing two. For $E_-$ and $E_+$ the counts at 5 and 7 are both eight. On $E_-$ no nonzero point of order two is divisible by two. By the usual halving criterion for three rational roots, the differences of its abscissa from the other two roots would both have to be squares. For the largest root these are 4 and 3, and for the others a difference is negative. So its torsion has order four. On $E_+$ the four additional points $(3,\pm12),(-3,\pm6)$ exhaust the remaining torsion. In particular 3 is the only positive abscissa.

[Reproducible checks](../code/check_rank_characters.py) verify the modular obstructions, point counts, small matrix enumeration and selected algebraic identities. The arguments above supply the general proofs.

## Boundary of the result

The angular reduction is exact for a fixed matrix. The exclusions apply at every height and number of center primes. The finiteness argument for mixed placements leaves their existence undecided. It does not bound the coefficients of an arbitrary rank-three relation independently of the exponents in the center.
