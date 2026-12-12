# Reciprocity across all eight progressions

**12 December 2026 · Proposed proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Exact local checks](../code/check_eight_progressions.py) · [Geometry of the eight squareclasses](progression-covers.md)

**Theorem.** In any primitive magic square of nine distinct positive squares, let $C,D$ be the gcds of the two pairs of roots at offsets $a+b,a-b$ from the center square. Then

$$
\prod_{p\mid CD} Q_p(2)^{v_p(CD)}=1,
$$

where $Q_p(2)$ is the sign of $2^{(p-1)/4}$ modulo $p$. Every such prime is $1\bmod 8$. Thus among primes at which 2 is a square but is not a fourth power, an even number must occur to odd exponent in $CD$.

This removes the remaining exception in the [four-pair test](quartic-reciprocity.md#1-a-quartic-test-relating-different-primes). No rank condition, conjectural input, bound on the center or assumption about exponents is needed. The main step uses two progressions whose centers are away from the center of the magic square.

## The squareclass of a triple

Write the entries in their coefficient grid as $x_{ij}^2=E+ia+jb$ for $i,j\in\lbrace -1,0,1\rbrace$ and $E=e^2$. All roots are odd, and we choose each signed root congruent to 1 modulo 4. The central root $e$ is positive since its prime divisors are $1\bmod 4$ by the [opposite-pair calculation](gaussian-descent.md#2-the-gaussian-encoding). For the eight lines of three cells in this grid use the following notation for the positive gcds of the three roots.

| Gcd | Cells | Difference of the squares |
| --- | --- | --- |
| $A$ | $j=0$ | $a$ |
| $B$ | $i=0$ | $b$ |
| $C,D$ | $j=i$, $j=-i$ | $a+b$, $a-b$ |
| $R_-,R_+$ | $i=-1$, $i=1$ | $b$ |
| $S_-,S_+$ | $j=-1$, $j=1$ | $a$ |

The four central gcds agree with the endpoint gcds by the progression identity and oddness. All eight gcds are pairwise coprime. In fact at any odd prime the zeros in the coefficient grid must lie on one affine line, since $E,a,b$ cannot all vanish by primitivity. Two distinct grid lines cannot both be contained in that line, including modulo 3.

For each gcd $G$ put $d_G=(-1)^{(G-1)/2}G$. On a triple of signed roots $u,v,w$ define

$$
F=\frac{2v+u+w}{4},\quad F'=\frac{2v-u-w}{4}.
$$

Both are nonzero integers with squareclass $d_G$. Indeed $z=(u+w)/2$ is odd and $t=(u-w)/2$ is even. Then $z^2+t^2=v^2$, and $F,F'$ have product $(t/2)^2$ and gcd $\gcd(v,z)=G$. This last equality follows because every common divisor of $v,z$ divides $t$, and conversely the original gcd is odd. After division by $G$ both factors are coprime up to sign, with the sign of $v$. Every prime of $|v|/G$ is $1\bmod 4$ by the primitive sum of two squares, so this sign is exactly $d_G/G$.

At an odd prime $p$ not dividing $G$, at least one of $F,F'$ is a unit modulo $p$. Use its Legendre symbol to evaluate $\chi_p(d_G)$, where $\chi_p$ denotes the Legendre symbol. A factor of 4 in a denominator does not affect this symbol.

One sign rule will be useful. At a nonzero triple modulo $p$, let its character be the common character of the nonzero forms above. Flipping both endpoint signs leaves the character unchanged. Flipping just one endpoint multiplies it by $\chi_p(2)$, since

$$
(2v+u+w)(2v+u-w)=2(v+u)^2.
$$

For any pair of nonzero choices before and after the flip the corresponding identity holds with $u$ or $w$ and a suitable sign. Flipping the middle root multiplies the character by $\chi_p(-1)$ by simultaneous negation and a double endpoint flip.

## Proof of the theorem

### At a prime dividing A

Here $E=a=0$ modulo $p$, so $b\ne0$. Choose $r^2=b$ and $I^2=-1$ in the residue field. At each of the two corners with $j=-1$ the root is $\pm Ir$, and with $j=1$ it is $\pm r$. All the middle roots on $R_-,R_+,C,D$ vanish modulo $p$.

Each of these four triples joins one corner of each kind. Together they use every one of the four possible pairs of actual corners. The symbols of their forms multiply to $+1$. To see this, for endpoint signs $s,t$ the relevant factor is $r(sI+t)$. Up to a sign, it is $r(I+1)$ or $r(I-1)$ according as the signs agree or differ. In the four pairs the number of disagreements is even, and $\chi_p(-1)=1$. Thus

$$
\chi_p(R_-R_+)=\chi_p(CD). \tag{1}
$$

### At a prime dividing one of the R gcds

Here $b=0$, $E\ne0$ and $a=\pm E$ modulo $p$. The two other rows of the grid have entries $E$ and $2E$, so 2 is a square. In each of the triples for $A,C,D$ the middle root is the same $e$, with one endpoint zero and the other $\pm e\sqrt2$. The two signs of $2+\sqrt2$ give the same character since $(2+\sqrt2)(2-\sqrt2)=2$. Therefore

$$
\chi_p(A)=\chi_p(C)=\chi_p(D). \tag{2}
$$

In (2) no choice of a square root of $-1$ is required. In particular this works at $p\equiv7\bmod8$.

### At a prime dividing C or D

For $p\mid C$ we have $E=0$, $b=-a\ne0$ modulo $p$. Thus $a,-a,2a$ are nonzero squares and $p\equiv1\bmod8$. With $r^2=a$, $I^2=-1$, the two $R$ triples have middle roots $\pm r,\pm Ir$ in some order. Each has one zero endpoint, and the other endpoint is its middle root times $\pm\sqrt2$. The signs and the factor $I$ are squares modulo $p$. The two symbols are therefore equal. The same proof applies when $p\mid D$. Hence

$$
\chi_p(R_-R_+)=1. \tag{3}
$$

### Reciprocity

Put $R=R_-R_+$. Use (1), quadratic reciprocity, (2), quadratic reciprocity again and (3), in that order. The Jacobi symbols satisfy

$$
\left(\frac{CD}{A}\right)=\left(\frac{R}{A}\right)
=\left(\frac{A}{R}\right)
$$

$$
=\left(\frac{C}{R}\right)=\left(\frac{R}{C}\right)=1.
$$

There is no reciprocity sign because $A,C$ are $1\bmod4$. The convention for denominator one is $+1$. Interchanging the grid coordinates gives the same result with $B$.

For completeness, the [earlier identity](quartic-reciprocity.md#a-global-reciprocity-identity) can be recovered directly. At $p\mid C$ the forms for $A$ and $D$ have middle root zero, with endpoint pairs $\pm r,\pm Ir$ and $\pm\sqrt2 r,\pm I\sqrt2 r$, respectively. The choice between $1+I$ and $1-I$ does not change the character since $I$ is a square. Consequently

$$
\chi_p(D)=Q_p(2)\chi_p(A).
$$

Interchange $C,D$ at a prime of $D$. Multiply with multiplicities, using $(D/C)(C/D)=1$. This identifies the quartic product with $(A/CD)=(CD/A)=1$, proving the theorem.

### A strict improvement

The formal gcd data $(A,B,C,D)=(5,29,17,1)$ satisfy the earlier central identity with sign $-1$. Both 5 and 29 are nonsquares modulo 17, and $2^4=-1$ modulo 17. The new result excludes these data for every center. This example illustrates the difference between the tests and does not assert that all other necessary conditions hold. More generally, if $17$ occurs once in $e$ and no other prime of $e$ congruent to 1 modulo 8 has $Q_p(2)=-1$, then 17 cannot divide either edge gcd. The [unit-offset test](quartic-reciprocity.md#center-primes-that-divide-none-of-the-four-gcds) forces it into $A$ or $B$.

## Further restrictions on individual gcds

For primes $p\equiv\pm1\bmod8$ put $\eta(p)=(-1)^{(p^2-1)/16}$ and extend multiplicatively to products of these primes. Then

$$
\eta(p)=\chi_p(2+\sqrt2).
$$

Indeed in an algebraic closure take a primitive sixteenth root $\zeta$. The element $\zeta^2+\zeta^{-2}$ is a square root of 2 and $(\zeta+\zeta^{-1})^2=2+\zeta^2+\zeta^{-2}$. Its square root lies in the base field exactly when Frobenius sends $\zeta$ to itself or its inverse, that is $p\equiv\pm1\bmod16$. This is precisely the positive case of $\eta(p)$.

For $p\mid C$ all four outer gcds have character $\chi_p(r)\eta(p)$ by the same calculation as (3). This equals $\chi_p(D)$. In fact
$\chi_p(1+I)=Q_p(2)\eta(p)$ by raising $(1+I)^2=2I$ to the power $(p-1)/4$, and $\chi_p(\sqrt2)=Q_p(2)$. With $\kappa=(D/C)=(C/D)$, relation (2) and reciprocity now give

$$
\left(\frac{R_\pm}{A}\right)=\left(\frac{S_\pm}{B}\right)=\kappa .
$$

Each outer gcd separately has symbol $\kappa$ modulo both $C$ and $D$.

There are also the two restrictions

$$
\eta(R_-R_+)=\left(\frac{2}{B}\right),\qquad
\eta(S_-S_+)=\left(\frac{2}{A}\right).
$$

For the first, at $p\mid R$ the middle triple $B$ has roots $\pm e,e,\pm e$. Thus $\chi_p(B)=\chi_p(e)$ since 2 is a square and one of the two forms is a unit. The calculation of (2) gives $\chi_p(AB)=\eta(p)$. At $p\mid B$ the roles of the coordinates in (1) are reversed. There the $R$ triples each have three roots equal up to sign, with respective middle roots $\pm r,\pm Ir$, now $r^2=a$. The form for each triple contributes the character of its middle root times $\chi_p(2)$ exactly when its endpoints differ. The product of the two middle characters is $\chi_p(I)=\chi_p(2)$. The parity of the number of endpoint disagreements is the same in the two rows and the two diagonals, since each partition uses the four corner signs once. The diagonal character product is exactly $\chi_p(2)$ to that parity, by starting with identical corner signs and using the sign rule. Hence in either case

$$
\chi_p(R)=\chi_p(2)\chi_p(CD).
$$

Multiplying gives $(R/B)=(2/B)$ by the theorem and $(R/A)=1$ by (1). Reciprocity therefore gives $\eta(R)=(AB/R)=(2/B)$. Transposition gives the second formula.

## A test at every center prime

Write $S=S_-S_+$. For every $p\mid e$ we have

$$
\chi_p(RS)=\chi_p(2).
$$

The calculations above already give this at the primes of $ABCD$. Otherwise the eight outer roots are units, and opposite roots have ratio $\pm I$ modulo $p$. Write

$$
x_{-1,-1}=s I x_{1,1},\qquad
x_{-1,1}=t I x_{1,-1}
$$

modulo $p$ with $s,t$ signs. Comparing the two $R$ triples, divide the second by $I$ and reverse its endpoints. Relative to the first triple, the resulting endpoint signs are $s,t$. Similarly for the $S$ triples they are $s,-t$. The middle signs have no effect since $-1$ is a square. The two factors $\chi_p(I)$ from scaling cancel, and exactly one comparison has an endpoint disagreement. The sign rule proves the formula. More precisely if $p\equiv5\bmod8$, then $\chi_p(R)=-st$ and $\chi_p(S)=st$. If $p\equiv1\bmod8$, both characters are positive.

**Consequence.** If any $p\equiv5\bmod8$ divides $e$, some prime $q$ occurs to odd exponent in one of the four outer gcds with $\chi_p(q)=-1$. Such a $q$ is $1$ or $7\bmod8$ and its square divides $a$ or $b$ by the progression identity. In particular if the four outer gcds are squares, every prime of $e$ is $1\bmod8$. The conclusion concerns individual primes even if $e$ itself is $1\bmod8$.

## Checks and scope

Run `python3 code/check_eight_progressions.py`. The program tests the squareclass formula on 9,960 signed integral triples. It then tests the local rules at each odd prime through 10,000, normalizing one nonzero entry to 1 and trying all 64 root signs wherever the three zeros are possible. This gives 270,080 sign choices, counting global sign twice. The count also follows from the numbers of primes in classes 1, 5 and 7 modulo 8, respectively 295, 314 and 308. The unit-offset check through 257 sets the first step to 1 and covers 87,040 sign choices. These are local consistency checks. The proof above supplies the general argument.

The restriction still allows all eight gcds to be one. The existence of a square remains open.
