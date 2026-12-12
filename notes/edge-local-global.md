# Local points and a diagonal obstruction for edge ratios

**12 December 2026 · Proposed proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Density theorem](edge-density.md) · [Finite local calculation](../code/edge_local.cpp) · [Descent checks](../code/check_edge_descent.py)

For the ratio **557 to 472**, all five square conditions in the edge parametrization have simultaneous solutions over every completion of $\mathbf Q$. Even the three diagonal conditions have no simultaneous solution over $\mathbf Q$. The same holds for an infinite family including $4^{132}:1$.

Here we give a local classification, a linear system over $\mathbf F_2$ that detects the global obstruction and a proof for the infinite family. The [companion note](edge-density.md) studies the fraction of ratios this test excludes. These arguments leave the global magic-square problem open.

## The two curves

Use the edge parametrization studied by [Kepler71](https://github.com/Kepler71/magic-square-of-squares) and [Drew Carlson, *Edge ratios of 3 × 3 magic squares of squares*, ``1–2](https://aixiv.online/pdf/2612.02330). In row-major order write the signed square roots as $z_1,\ldots,z_9$. The ratio is $(z_2+z_4):(z_8+z_6)$. Choose signs giving positive sums. For distinct squares the differences are nonzero too. Let $x:y$ be the reduced ratio and put $L=x^2+y^2$. We consider $x\ne y$.

For $(a:b)$ on the projective line put

$$
F=x^2b^2+y^2a^2,\qquad G=y^2b^2+x^2a^2,\qquad
H=L(a^2+b^2)/2,\qquad U_\pm=H\pm2xyab .
$$

The **diagonal curve** asks that $F,G,H$ be squares. The **full curve** also asks that $U_+,U_-$ be squares. The square roots are separate projective coordinates, so for $k=3,5$ the curve lies in $\mathbf P^{k+1}$. Carlson's bridge in `2 takes $a/b=(z_8+z_6)/(z_2-z_4)$. Explicitly, the edge roots are proportional, in order $2,4,6,8$, to

$$
xa+yb,\quad xa-yb,\quad ya+xb,\quad ya-xb.
$$

This follows by factoring $z_2^2-z_4^2=z_6^2-z_8^2$. Substitution gives the five forms up to a common square factor. Simultaneously replacing $(x,y)$ by $(x+y,x-y)$ and $(a,b)$ by $(a+b,a-b)$ exchanges the two pairs of corner forms, multiplying all five by 4. The full curves for partner ratios are therefore isomorphic, including after reducing a ratio, changing signs or exchanging its entries. We work with **$x$ odd and $y$ even** throughout. Every pair of partners has such a representative. The diagonal alone depends on the chosen representative.

Over characteristic zero the branch pairs are simple and disjoint. For example, the discriminants of $U_\pm$ are $-(x^2-y^2)^2$, and the resultant of $F$ or $G$ with either $U_\pm$ is $(x^8+14x^4y^4+y^8)/4$. The other disjointness checks follow directly from the formulas. Consequently the curves are smooth and geometrically connected. Indeed each quadratic introduces two new branch points, proving independence modulo squares, and at a branch point exactly one root coordinate vanishes, with a simple zero of its defining form. The degree over the line is $2^k$, with $2k$ branch points of index two. Riemann–Hurwitz gives genus $1+2^{k-1}(k-2)$, respectively **5 and 49**. Carlson’s curve $D$ in `2, with $X$ free in place of $(a/b)^2$, is a genus-one quotient of the diagonal curve.

## A computable global obstruction

Let $\chi_p$ be the Legendre symbol. Call an odd prime eligible if $p\equiv\pm1\bmod8$.

**Proposition.** A rational point on the diagonal curve requires a squarefree positive divisor $d$ of $xy$ supported on eligible primes, satisfying

$$
\chi_p(d)=\chi_p(2)\quad(p\equiv1\bmod4,\ p\mid x^2-y^2),\qquad
\chi_p(d)=1\quad(p\mid L).
$$

These are simultaneous equations in the exponents of eligible primes modulo 2. In particular, **one can exclude the ratio if $5\mid x^2-y^2$ and every eligible prime dividing $xy$ is a square modulo 5**.

**Proof.** Choose coprime integers $a,b$. Opposite parity would give $v_2(H)=-1$, so both are odd. Consider

$$
\gamma=xb+i ya,\qquad \delta=xa+i yb.
$$

Their norms are squares. Let $g,h$ be the respective positive gcds of real and imaginary coordinates. Each odd prime $q$ of $gh$ divides $xy$ and one of $a,b$. Reducing $H$ at $q$ gives a nonzero square divided by 2, so $q$ is eligible. Both gcds are odd.

After dividing by its gcd each Gaussian integer has coprime coordinates, odd real part and square norm. It and its conjugate are coprime, so it is a square up to a unit. A Gaussian square of odd norm has odd real part and even imaginary part, excluding the units $\pm i$, and $-1$ is a square. Thus $\gamma=g\alpha^2$ and $\delta=h\beta^2$ in $\mathbf Z[i]$. Take $d$ to be the squarefree part of $gh$.

At a prime in the first equation write $y\equiv\epsilon x$ with $\epsilon=\pm1$. Then $\delta\equiv\epsilon i\overline\gamma$. Choose the image of $i$ in $\mathbf F_p$ so that $\overline\gamma$ is nonzero. Both choices cannot annihilate it since $p\nmid xy$ and $a,b$ are primitive. Taking characters gives $\chi_p(d)=\chi_p(i)=\chi_p(2)$.

At a prime dividing $L$, necessarily $p\equiv1\bmod4$. Again choose the image of $i$, this time making $\gamma$ nonzero. Then $iy=\pm x$, so $\delta=\pm\gamma$ in $\mathbf F_p$. This proves the second equation. The argument allows arbitrary valuations of $x^2-y^2$ and $L$.

This calculation uses the Gaussian linear factors of [Carlson's Gaussian descent, ``1–2](https://github.com/drew2apps/magic-square-of-squares-lean/blob/e0b37ddd8f8e8353c0dac4898ad3455e600e99b5/docs/GAUSS_DESCENT.md). Compare also his [four-corner class laws, `17](https://github.com/drew2apps/magic-square-of-squares-lean/blob/e0b37ddd8f8e8353c0dac4898ad3455e600e99b5/docs/LAST_PAIR.md). Here the variable $d$ uses just the gcds from $F,G$, and the center equation restricts its prime support.

## Local classification

**Proposition.** Either curve has points over the reals and every $\mathbf Q_p$ exactly when both of the following conditions hold for that curve.

1. Every prime $p\equiv5\bmod8$ occurs to even exponent in $L$.
2. The projective ratio avoids the forbidden residue classes. For the diagonal curve these are the following classes of $x/y$.

| Prime | Forbidden residues |
| --- | --- |
| 7 | 2, 3, 4, 5 |
| 23 | 2, 11, 12, 21 |
| 47 | 5, 19, 28, 42 |

For the full curve use [Carlson's 484 classes at 34 primes](https://github.com/drew2apps/magic-square-of-squares-lean/blob/e0b37ddd8f8e8353c0dac4898ad3455e600e99b5/docs/G1_FULL_SYSTEM.md#result-1-the-primes-at-which-the-full-system-can-fail-modulo-p). The program below generates both lists. The ratio at infinity is allowed. This is a statement over local fields, so the lifting step matters.

**Proof.** Choose $a,b$ primitive at the prime. If $p\equiv5\bmod8$ occurs to odd exponent in $L$, then $H$ square forces $a^2+b^2=0\bmod p$. Both coordinates are units, and $F\equiv2x^2b^2$ is a nonsquare. Reduction also gives the second necessary condition.

For sufficiency use $t=a/b$ with $b=1$. At the real place take $t=0$. Condition 1 implies $L\equiv1\bmod8$ since every prime dividing $L$ is $1\bmod4$. At 2 take $t=1$, giving $L,L,L,(x\pm y)^2$. This also works whenever $L$ is a square in $\mathbf Q_p$. If $L/2$ is a square there, take $t=0$. These two cases cover every odd $p$ with $\chi_p(2)=-1$, since $v_p(L)$ is even there. At $p\equiv1\bmod8$ dividing $L$ take $t=y/x$. Then $H=L^2/(2x^2)$ is a square and the other four values reduce to $\pm2x^2$, all nonzero squares.

We are left with $\chi_p(2)=1$ and $\chi_p(L)=-1$. In particular $p\nmid 2xyL(x^2-y^2)$. Every form has simple roots, though roots of different forms can coincide at primes dividing the octic resultant above.

**Large primes.** Sum $\prod_f(1+\chi_p(f))$ over $\mathbf P^1(\mathbf F_p)$ with $f$ running through the required forms. For a product of $j$ forms remove square factors, leaving a squarefree binary form of degree $2s$ with its scalar. If $s\ge1$, the double cover given by the remaining form has genus $s-1$. Its point count minus $p+1$ is the projective character sum. The [Hasse–Weil bound, Theorem 3.12 in Stoll's notes](https://www.mathe2.uni-bayreuth.de/stoll/teaching/ArithHypKurven-SS2019/Skript-ArithHypCurves-pub-screen.pdf#page=15) and the at most $j-s$ removed zeros bound the original sum below by

$$
-(2s-2)\sqrt p-(j-s)\ \ge\ -(2j-2)\sqrt p .
$$

If $s=0$ the character sum is nonnegative. Indeed $H$ has no shared root, $F,G$ are disjoint, $U_+,U_-$ are disjoint and no two forms are proportional. A nonempty product with only even root multiplicities must therefore contain exactly $F,G,U_+,U_-$. Its leading coefficient is a square.

Expanding the product now gives at least $p+1-98\sqrt p$, since $\sum_{j=1}^5\binom5j(2j-2)=98$. For the diagonal the constant is 10. A point with a vanishing form contributes at most 16, and at most ten such points occur. For $p>10000$ the bound exceeds 160, so a point with only nonzero squares exists and lifts. This handles the singular reductions as well as the smooth ones.

**Finite calculation.** In the remaining range $p\le10000$ normalize $y=1$ modulo $p$ and test every $x$ with $\chi_p(L)=-1$ at each $p\equiv\pm1\bmod8$. The values $t=0,\infty$ fail because of $H$. The [C++ check](../code/edge_local.cpp) tests the other values, allowing zero, and verifies that whenever there is a point there is one with at most one vanishing form. Such a point lifts. If one form vanishes, lift its simple root first and then lift the other nonzero squares.

The program checks 1,405,888 ratios, of which 576 lie on the octic. In 16 diagonal and 88 full cases a zero is unavoidable. Requiring five unit values would therefore discard genuine local points. The calculation supplies the finite part of the proposition. The uniform character-sum argument above is a variation on the one in [Carlson's Result 1](https://github.com/drew2apps/magic-square-of-squares-lean/blob/e0b37ddd8f8e8353c0dac4898ad3455e600e99b5/docs/G1_FULL_SYSTEM.md).

## Failures of the Hasse principle

Take $x=1,\ y=4^j$ with $j\ge2$. No odd prime divides $xy$, and $5\mid x^2-y^2$, so the global equations for $d$ are inconsistent. Every prime factor of $L=1+(2^j)^4$ is $1\bmod8$ by the order of $2^j$ modulo that prime. Also $y^2\lt L\lt(y+1)^2$.

Every positive multiple of the least common multiple of $p-1$ for the odd primes through 10,000 works for $j$. Indeed $y\equiv1$ at all those primes, so $t=0$ gives unit values there. The large-prime argument and direct local choices complete the proof without a computer. Using the finite table gives the following first exponents for which the full curve is everywhere locally soluble.

$$
132,\ 162,\ 408,\ 552,\ 618,\ 723,\ 735,\ 960 .
$$

In each genus these examples include infinitely many geometric isomorphism classes. A fixed curve of genus at least two has finite automorphism group. For instance, in the tricanonical embedding its stabilizer is an algebraic group with zero tangent space since the tangent bundle has negative degree. Thus there are only finitely many quotient maps by subgroups, up to automorphisms of the target. The branch cross-ratios of these maps form a finite set. But four branch points here, $\pm i y/x,\pm i x/y$, give the strictly varying cross-ratio $((y^2-x^2)/L)^2$ for $y>x=1$.

For a smaller example, $557^2+472^2=533033$ is prime, $472=8\cdot59$ and $557$ is prime. Neither odd prime of $xy$ is eligible, and $5\mid557^2-472^2$. The local table verifies solubility everywhere. The exclusions in this range overlap [Carlson's census](https://github.com/drew2apps/magic-square-of-squares-lean/blob/e0b37ddd8f8e8353c0dac4898ad3455e600e99b5/README.md). On both this example and the infinite family, $8\mid y$ and $L$ has only prime factors $1\bmod8$, so the specific pairing signs of [Carlson, Theorem B and `6](https://aixiv.online/pdf/2612.02330) are positive. This says nothing about other pairings.

## Reproduction

```sh
g++ -O3 -std=c++20 code/edge_local.cpp -o edge_local
./edge_local > edge-table.txt
python3 code/check_edge_descent.py < edge-table.txt
```

The [Python check](../code/check_edge_descent.py) independently regenerates the 484 full classes at the published primes, checks the examples and tests 16,536 Gaussian comparisons. Among coprime $x,y\le1000$ with $x$ odd, $y$ even and nonsquare $L$, it finds 16,587 locally soluble diagonal curves and 84 locally soluble full curves. The diagonal linear system excludes 8,203 and 39 respectively. These counts use the box in the opposite-parity representative. The computation verifies the finite tests and examples. The asymptotic argument is separate.
