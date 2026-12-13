# A quartic sign from seven square entries

**12 December 2026 · Proposed proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [Local classification](edge-local-global.md) · [Checks](../code/seven_progressions.py)

There is a direct extension of the edge-ratio exclusion in [Drew Carlson, *Edge ratios of 3 × 3 magic squares of squares*, Theorems B, 6.2 and 6.3](https://aixiv.online/pdf/2612.02330). We need just the opposite-parity diagonal curve. In particular **the negative sign in Theorem 6.2 excludes the ratio without condition (E2)**. This is a statement about rational points. It makes no assertion that the same Selmer class or pairing exists outside the hypotheses of that theorem.

## Statement

Take $x,y>0$ coprime, $x$ odd, $y$ even, $L=x^2+y^2$. Suppose the three forms

$$
F=x^2b^2+y^2a^2,\qquad G=y^2b^2+x^2a^2,\qquad
H=L(a^2+b^2)/2
$$

are squares at some rational $(a:b)$. By the [local necessity](edge-local-global.md#local-classification), every prime $5\bmod8$ occurs to even exponent in $L$ and $4\mid y$. Let $d$ be the positive squarefree part of $L$, and define

$$
s(L)=\sum_{p\equiv5\bmod8}v_p(L)/2,\qquad
Q_p(2)=2^{(p-1)/4}\bmod p\in\lbrace1,-1\rbrace\quad(p\equiv1\bmod8).
$$

**Theorem.** We have

$$
\prod_{p\mid d}Q_p(2)=(-1)^{y/4+s(L)}=1.
$$

If $s(L)$ is odd, there must moreover be a prime $p\equiv5\bmod8$ dividing $L$ with $\chi_p(d)=1$, where $\chi_p$ is the Legendre symbol. The proof identifies a prime of this kind occurring to odd exponent in $\gcd(\sqrt F,\sqrt G)$ after primitive normalization.

Carlson's (E2) requires $\chi_p(d)=1$ at **every** such prime. His Theorem 6.3 gives an exclusion when all the symbols are negative and $s(L)$ is odd. The statement above recovers that exclusion as well. This argument applies to the diagonal of the opposite-parity representative. The full five-form system transfers between partners, while the three forms alone can change.

## The seven cells

Take coprime integers $a,b$. The square condition on $H$ forces both odd. Change a sign if necessary so that $z=(b+a)/2$ is odd and $w=(b-a)/2$ is even. Put

$$
M=z^2+w^2,\qquad E=H=LM=e^2,\qquad
A_0=2xy(z^2-w^2),\qquad B_0=2zw(x^2-y^2).
$$

Thus $F,G=E\pm B_0$. The four squares $(xb\pm ya)^2,(xa\pm yb)^2$ are the four values $E\pm A_0\pm B_0$. In the coefficient grid $E+iA_0+jB_0$, take $i,j\in\lbrace-1,0,1\rbrace$ and omit just the two cells $(\pm1,0)$. All seven retained roots are odd integers. Their gcd is 1, since an odd common prime of the four corner roots would divide $xb,ya,xa,yb$.

Use five progressions and denote the positive gcds of their three roots by

| Gcd | Progression |
| --- | --- |
| $B$ | $i=0$ |
| $C$ | $i=j$ |
| $D$ | $i=-j$ |
| $S_-,S_+$ | $j=-1$ and $j=1$ |

The three central gcds equal the corresponding endpoint gcds. All five gcds are pairwise coprime. Modulo any odd prime, the zero entries are contained in a single affine line by primitivity, and the five lines are distinct. Every prime of $e$ splits in $\mathbf Z[i]$ because $L,M$ are primitive sums of two squares.

Put $J=CD$. We have

$$
J=\gcd(L,M),\qquad J\sim L\sim M ,
$$

where $\sim$ means equality modulo rational squares. Indeed the endpoint pairs of $C,D$ are the sum and difference of the real and imaginary coordinates of $(x+iy)(z\pm iw)$, up to signs and order. Thus $C,D$ are the coordinate gcds of these products. At each split prime dividing both norms, the two primitive factors use either the same Gaussian prime or opposite ones. Exactly one product contributes the smaller norm exponent to the coordinate gcd. No other prime contributes. The squareclasses agree since $LM=e^2$.

## Reciprocity using just five progressions

We isolate the part of the [eight-progression proof](eight-progressions.md) that uses only these cells. Choose signed roots congruent to 1 modulo 4. On a progression with roots $u,v,t$ and gcd $K$, the nonzero numbers $(2v\pm(u+t))/4$ have common squareclass $(-1)^{(K-1)/2}K$. This follows by factoring the primitive Pythagorean triple with legs $(u+t)/(2K),(u-t)/(2K)$ and hypotenuse $|v|/K$, as in the linked proof. For a constant triple the nonzero value is just $v$ and the same rule holds. At a prime outside $K$ at least one of the two numbers is a unit.

Write $S=S_-S_+$. We need the following local identities.

* For $p\mid B$ one has $\chi_p(S)=\chi_p(J)$. Here $E=B_0=0$ in the residue field. The four corners have roots $\pm r,\pm Ir$ in two pairs with $r^2=A_0,\ I^2=-1$. The four triples $S_-,S_+,C,D$ have zero middle roots and use all four ways of matching the pairs. In the product of characters, the number of sign disagreements is even and $-1$ is a square. This gives the identity.
* At $p\mid S$ we have $A_0=0$, $B_0=\pm E$ with $E\ne0$. One column vanishes and the other has value $2E$, so 2 is a square. Each of $B,C,D$ has one zero endpoint and the other endpoint has root $\pm e\sqrt2$. Therefore $\chi_p(B)=\chi_p(C)=\chi_p(D)$ by $(2+\sqrt2)(2-\sqrt2)=2$.
* At $p\mid C$ or $p\mid D$ we have $E=0$ and $A_0=\pm B_0\ne0$. The values $B_0,-B_0,2B_0$ are squares. Thus $p\equiv1\bmod8$. Each of $S_-,S_+$ has a zero endpoint and the other endpoint has root $\pm\sqrt2$ times the middle root. The middle roots differ by a factor $\pm I$, now a square, so $\chi_p(S)=1$. At $p\mid C$ the endpoint roots of $D$ differ from those of $B$ by factors $\pm\sqrt2$ up to order. The two choices $1\pm I$ have the same character. Hence $\chi_p(D)=Q_p(2)\chi_p(B)$. Interchange $C,D$ at primes of $D$.

There is no reciprocity sign from $B,C,D$, each $1\bmod4$. Consequently

$$
\left(\frac{J}{B}\right)=\left(\frac{S}{B}\right)
=\left(\frac{B}{S}\right)=\left(\frac{C}{S}\right)
=\left(\frac{S}{C}\right)=1 .
$$

Multiplying the last character identities with multiplicities gives

$$
\prod_{p\mid d}Q_p(2)
=\left(\frac{D}{C}\right)\left(\frac{C}{D}\right)\left(\frac{B}{J}\right)
=1 .
$$

All these calculations allow repeated entries.

## Reading the sign and separating the primes

By Gauss's criterion, recalled and proved in [Carlson, `5, “Gauss's criterion”](https://aixiv.online/pdf/2612.02330), for $p=u^2+v^2\equiv1\bmod8$ with $u$ odd, $Q_p(2)=(-1)^{v/4}$. On Gaussian integers with odd real part and imaginary part divisible by 4, this sign is multiplicative by direct expansion. At a prime $5\bmod8$, the primitive Gaussian prime factor has imaginary part $2\bmod4$ in the odd-real convention. Its square has imaginary part $4\bmod8$. Group such factors in pairs in $x+iy$. This proves the identity of the quartic product with $(-1)^{y/4+s(L)}$. It is the same arithmetic identity used for Theorem 6.2. Applying it also to $z+iw$, whose norm has the same squarefree part and no prime $5\bmod8$ to odd exponent, gives $4\mid w$ and $(-1)^{w/4+s(M)}=1$.

For the further assertion, primes $5\bmod8$ in $L$ and $M$ are disjoint because all primes of $J$ are $1\bmod8$. Each prime of $B$ divides exactly one of $L,M$.

* At $p\mid B$ with $p\mid L$, the factor $x^2-y^2$ in $B_0$ is a unit modulo $p$. Hence $p\mid zw$ and the unit $M$ is a square modulo $p$. As $M\sim J$, this gives $\chi_p(J)=1$.
* At $p\mid B$ with $p\mid M$, both $z,w$ are units, so $p\mid x^2-y^2$. The unit $L$ is twice a square and $\chi_p(J)=\chi_p(2)$.

Since $(J/B)=1$, the primes $5\bmod8$ shared by $B$ and $M$ occur in $B$ to even **total** exponent.

For the middle progression of step $B_0$, primitive Pythagorean parametrization gives

$$
(-1)^{B_0/8}=\left(\frac{2}{e/B}\right).
$$

Indeed after removing $B$ the half-sum and half-difference of the endpoint roots are the legs with hypotenuse $e/B$. With parameters $g$ odd, $h$ even, the step up to sign is $4B^2gh(g^2-h^2)$ and $e/B=g^2+h^2$. Both signs are negative exactly for $h\equiv2\bmod4$. A constant progression gives the identity directly.

Now $B_0/8$ has the parity of $w/4$, and $(2/e)=(-1)^{s(L)+s(M)}$. Thus $(2/B)=(-1)^{s(L)}$. If $s(L)$ is odd there must be a prime $5\bmod8$ shared by $B,L$ occurring to odd exponent in $B$. At this prime $\chi_p(d)=\chi_p(J)=1$, proving the further assertion.

## An infinite family outside the three specified sign exclusions

The ratio **4667 to 644** has

$$
L=22195625=5^4\cdot17\cdot2089,\qquad d=35513,\qquad \chi_5(d)=-1 .
$$

The full curve has points everywhere locally and both [linear tests](diagonal-tangent.md) are consistent. Condition (E2) fails. The sign in Carlson's Theorem 6.3 is positive since $s(L)=2$. But $y/4=161$ is odd, so the result above rules out a rational point on the diagonal.

Take powers $(4667+644i)^j$ with $j=1+kN$, $k\ge0$, where $N$ is the least common multiple of $p^2-1$ over the 34 odd test primes in the [local classification](edge-local-global.md#local-classification). These powers preserve the residues at all those primes. For inert primes this follows in the quadratic field, and at split primes it holds separately in each component, even a zero component. The powers are primitive, the norm is $L^j$, the squarefree part is unchanged, and the imaginary part stays $4\bmod8$ since $j$ is odd. Taking absolute values does not change any conclusion. Thus we get distinct locally soluble ratios with the same sign exclusion. We do not assert that both linear tests stay consistent throughout the family. See also the [power construction for Carlson's original family](../audits/carlson-edge-ratios.md#strengthening-corollary-59).

## Checks

```sh
g++ -O3 -std=c++20 code/edge_local.cpp -o edge_local
./edge_local | python3 code/seven_progressions.py
```

The [script](../code/seven_progressions.py) checks the local identities on 38,480 root sign choices through prime 10,000, using only the seven indicated cells. It verifies the seed and another example, $4953:196$. Of the seven ratios left by the two linear tests in the [box through 1,000](diagonal-tangent.md#checks-and-limitations), these sign restrictions remove $409:112$ and $827:336$. The remaining five are $231:16$, $289:320$, $371:920$, $563:920$ and $895:336$. This is a comparison of tests on the diagonal. Carlson has already treated the full ratios in this range.
