# The fixed step $a=9240/48841$ is excluded by the degree-eight cover

**Theorem.** At $a=9240/48841$ the smooth projective curve that retains all six individual square roots has exactly 64 rational points. They are the independent sign choices at $b=0$. In particular no nonzero rational second step completes a magic square.

This is the untwisted unramified degree-eight cover of the [genus-seven corner-product curve](corner-product-fibers.md). The descent below also determines all eight rational points on that genus-seven curve.

The 64-point conclusion extends to [every admissible step in the squareclass of 2310](rank-one-step-families.md), including an explicit infinite sequence starting at this step. The separate [local lifting criterion](cover-step-examples.md) applies to the eight-point conclusion downstairs.

## An elliptic quotient on the cover

Write $D=48841=221^2$, $A=9240$, $D-A=199^2$ and $U=D+A=58081=241^2$. Set $x=Db$. Multiplying the six required entries $1\pm b,\ 1-a\pm b,\ 1+a\pm b$ by the square $D$ gives the six radicands
```math
D\pm x,\qquad D-A\pm x,\qquad U\pm x.
```
On the full cover the four individual roots of $D\pm x,\ U\pm x$ therefore have a rational product $w$. They give
```math
w^2=(x^2-D^2)(x^2-U^2).
```
The two roots from $U\pm x$ may be multiplied here because the cover records them individually. On the genus-seven curve the available corner radical is only the product over both $D-A\pm x$ and $U\pm x$.

With $L=D^2=2385443281$, $M=U^2=3373402561$, the map $(X,Y)=(x^2,xw)$ takes the quartic to
```math
E:\quad Y^2=X(X-L)(X-M).
```

## The rational group of the elliptic quotient

Two computations establish $`\mathop{\mathrm{rank}}\nolimits E(\mathbf Q)=0`$. On the displayed integral cubic PARI/GP returns

~~~gp
L=48841^2; M=58081^2;
E=ellinit([0,-L-M,0,L*M,0]);
ellrank(E)
\\ [0, 0, 2, []]
~~~

The rank upper bound is zero. The third entry is the dimension detected by the Cassels pairing in the 2-descent. [PARI/GP descent documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

Independently, the global minimal curve has coefficients $(1,0,0,-187981750253828355,20312373735023537525985000)$, conductor $3288731200755$ and root number $+1$. At four million terms and 64-bit precision SageMath returns $2.35376317689684661$ for $L(E,1)$, with absolute error less than $0.553$. Thus $L(E,1)>1.8$. Modularity and the analytic-rank-zero theorem imply that $E(\mathbf Q)$ is finite. [SageMath central-value series and error bound](https://doc.sagemath.org/html/en/reference/arithmetic_curves/sage/schemes/elliptic_curves/lseries_ell.html#sage.schemes.elliptic_curves.lseries_ell.Lseries_ell.at1) · [Rubin on Kolyvagin's theorem](https://wstein.org/edu/Fall2003/252/references/rubin-kolyvagin/)

At the good primes 19 and 23 the reduced groups have orders 24 and 16. Prime-to-residue-characteristic torsion injects under reduction. The primes 19 and 23 are each excluded by the other reduction, so the rational torsion order divides eight. The three rational roots already give full rational two-torsion. If a point of order four existed, its double would be a nonidentity root point. On a split integral cubic, $X(2P)-r$ is a rational square for every root $r$, as follows from the duplication formula
```math
X(2P)-r=\left(\frac{(X(P)-r)^2-(r-r')(r-r'')}{2Y(P)}\right)^2 .
```
For the candidate doubles with abscissas $0,L,M$, respectively, take $r=L,M,L$. Their differences are $-L,\ L-M,\ M-L$. The first two are negative, and $M-L=987959280$ is not a square. This rules out order four. The rational group is exactly $`\{O,(0,0),(L,0),(M,0)\}`$.

## All rational lifts

The quartic therefore has exactly the finite rational abscissas $x=0,\pm D,\pm U$. Each nonzero abscissa listed gives $w=0$, and $x=0$ gives $w=\pm DU$. On the full cover, $D-A\pm x$ are squares, forcing $|x|\le D-A<D<U$. This leaves $b=0$. Each of the six radicands at zero is a nonzero square, giving $2^6$ distinct rational points in the unramified fiber. There is no rational point at infinity. Indeed the square of the quotient of the roots of $D+x$ and $D-x$ tends to $-1$ there. The quotient has valuation zero, so a rational point would give a rational square root of $-1$ in its residue field. This proves the theorem on the smooth projective model.

The [verifier](../code/check_cover_9240.py) runs the two elliptic rank calculations, checks the torsion bound, and verifies the prime support and squareclass table used in the descent below. From the repository root use
~~~sh
sage -python code/check_cover_9240.py
~~~

## Descent from the genus-seven curve

**Theorem.** Every rational point on the smooth projective genus-seven curve $D_a$ lifts to the untwisted degree-eight cover at this step. Consequently $D_a(\mathbf Q)$ has exactly eight points, all over $b=0$. In particular the quadratic corner-product test itself excludes this step.

A finite point of $D_a$ gives rational square roots of $1\pm b$ and of the product of the four corners $1\pm a\pm b$. To determine its twist of the cover, assign each corner its squareclass in $\mathbf Q^\times/\mathbf Q^{\times2}$. It suffices to show that all four squareclasses are trivial.

First, axiality gives $|b|\le1$ and $b\in8\mathbf Z_2$. For the latter fact write the two axial roots as $u/e,v/e$ with $\gcd(u,v,e)=1$. Reducing $u^2+v^2=2e^2$ modulo four forces all three odd, so $b=(u/e)^2-1$ is zero modulo eight. As $1+a>1$, nonnegativity of the corner product now gives $|b|\le1-a$. Equality would make $b$ a 2-adic unit. Thus all four corners are strictly positive. Since $a,b\in8\mathbf Z_2$, they are all units congruent to one modulo eight.

**Possible squarefree parts.** Put $r_-=1-a=199^2/221^2$ and $r_+=1+a=241^2/221^2$. Let $p$ be an odd prime outside $`\{13,17\}`$, so that $a$ is integral at $p$. If $v_p(b)<0$, each $r_\pm\pm b$ has the even valuation of the corresponding axial square $1\pm b$. In fact its ratio to that square is $1$ modulo $p$, so the corner is a square in $\mathbf Q_p$.

Suppose $b$ is integral at $p$. The four residues of $b$ where corners vanish are $\pm r_-,\pm r_+$. Whenever these are distinct, at most one corner can have positive valuation. The square product makes that valuation even. A collision at an odd prime outside the denominator requires $p$ to divide $A=9240=2^3\cdot3\cdot5\cdot7\cdot11$, $199$, or $241$. This follows by taking pairwise differences of $\pm r_-,\pm r_+$.

* If $p\mid A$ is odd, then $v_p(a)=1$. For $b\equiv\pm1\bmod p$, the divisible axial square $h=1\mp b$ has even valuation at least two. The two corners $h\pm a$ have product $h^2-a^2$, which after division by $a^2$ reduces to $-1$. The other two corners are both $2\bmod p$. Thus the product condition requires $-1$ to be a quadratic residue, and the other axial square requires $2$ to be one as well. This requires $p\equiv1\bmod8$, excluding all of $3,5,7,11$. For any remaining integral $b$ at these primes, every corner reduces to a nonzero axial square. Together with the pole case above, this proves that every corner is a **local square** at all four primes.
* At $p=199$ the only collision is the pair above $b=0\bmod p$, since $v_p(r_-)=2$ and $r_+\equiv2\bmod p$. If $v_p(b)=1$, the small pair product $(r_-^2-b^2)/b^2$ reduces to $-1$, and the other pair has nonzero square product modulo $p$. This is impossible since $199\equiv3\bmod4$. For $v_p(b)>2$ both small-pair valuations equal two. For $v_p(b)=2$, at least one of those valuations equals two because $p$ is odd, and the square product forces the other to be even. For a unit $b$ at most one corner vanishes modulo $p$, so here too all corner valuations are even.

Consequently the positive squarefree representative of **each** corner has the form $13^i17^j241^k$, with $`i,j,k\in\{0,1\}`$. The local squares at $3,5,7$ determine these three exponents completely. The table gives the Legendre symbols.

| Local prime | $13$ | $17$ | $241$ |
|---:|---:|---:|---:|
| $3$ | $+1$ | $-1$ | $+1$ |
| $5$ | $-1$ | $-1$ | $+1$ |
| $7$ | $-1$ | $-1$ | $-1$ |

Reading the rows in order gives $j=0$, $i=0$, then $k=0$. This proves that every corner is a rational square. Choosing their root signs to match the specified product root gives a rational lift to the untwisted cover. The elliptic quotient calculation above forces $b=0$.

In the conic parameter $t$, the smooth model is $z^2=((1-a)^2-\delta(t)^2)((1+a)^2-\delta(t)^2)$ with $\delta(t)=4t(1-t^2)/(1+t^2)^2$. The complete list is
```math
t\in\{0,1,-1,\infty\},\qquad z=\pm(1-a^2).
```
These are the four distinct parameter values above $`b=0`$ and the two choices of the product root. A pole of $`b`$ cannot give a rational point because the ratio of the axial roots would have residue squaring to $`-1`$. The exclusion and both point counts use established results, independently of the announced converse used for the [rank of <i>E</i><sub>1</sub>](step-9240-rank.md).
