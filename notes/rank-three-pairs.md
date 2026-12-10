# Equal pairs of coefficients in a Gaussian valuation relation

**Theorem.** For every fixed coprime pair $m,n>0$, only finitely many primitive magic squares can have a valuation relation with magnitudes $(m,m,n,n)$. This holds for every ordering, all signs and arbitrary prime exponents. The proof uses explicit double covers and does not need a classification of low-genus curves on the magic-square surface.

There are also **exclusions at every height** when the equal pairs group the corners and the edges separately.

* No such square exists for the ratio $3:4$ in either order.
* More generally, suppose the common corner weight is an odd multiple of 3 and the edge weight is even. If no odd prime divisor of the edge weight admits 3 as a quadratic residue, there is no square. This includes every power of two as the edge weight.

For the **mixed** $3:4$ placements, both columns of weight four must have a nonextreme entry somewhere. In particular all $3:4$ placements are impossible when the center root has only one prime with exponent above one.

When all nonextreme entries lie in one column, Section 7 makes the finiteness conclusion **effective for every fixed ratio**. In this same case the [varying-weight proof](rank-three-gap-extension.md) gives effective finiteness on every range $N/M\ge1+\epsilon$ for fixed rational $\epsilon>0$, ordering the weights as $M<N$. The [finite calculation](rank-three-one-direction.md#3-a-finite-calculation-valid-at-all-center-heights) imposes $N\ge23$.

The [checker](../code/check_rank_pairs.py) verifies the determinant identities and the small elliptic descent below. The finiteness result is per ratio. It gives no uniform bound on the coefficients or the heights.

## 1. Two determinant tests

Use the [normalized phases](rank-three-characters.md#from-prime-valuations-to-angles) with offsets $a,b,c=a+b,d=a-b$. If the first pair of angles is $u,v$ and its coefficients have relative sign $\epsilon$, put $x=\epsilon\cos(u+\epsilon v)$. For the offsets $l_1=\sin u,l_2=\sin v$,
```math
l_1^2+2x l_1l_2+l_2^2=1-x^2.
```
Define $y$ similarly for the second pair. Neither cosine is $\pm1$ since the absolute offsets within a pair are distinct.

Give the first pair weight $m$ and the second weight $n$. After possibly reversing the second angle sum, the two phases $P,Q$ for the sums satisfy $P^m=Q^n$. Bézout's identity gives a rational unit-circle phase $q$ with $P=q^n$, $Q=q^m$. For example if $nr+ms=1$ take $q=P^r Q^s$. It is itself a square on the rational circle. With $`z=\mathop{\mathrm{Re}}\nolimits q`$ and $T_j$ the Chebyshev polynomial,
```math
x=\pm T_n(z),\qquad y=\pm T_m(z),\qquad
T_j(z)=\tfrac12(q^j+q^{-j}).
```
In particular $z$ is odd at 2 and $1-z^2$ is a nonzero rational square.

In the **aligned** case take the first pair to be the corners. The two quadratic forms on $(a,b)$, each with value one, have matrices
```math
\frac1{1-x^2}\begin{pmatrix}1&x\\x&1\end{pmatrix},
\qquad
\frac1{1-y^2}\begin{pmatrix}2(1+y)&0\\0&2(1-y)\end{pmatrix}.
```
In the **mixed** case take the first pair to be $a,c$ and the second $b,d$, using square symmetries to put the smaller weight first. The corresponding matrices are
```math
\frac1{1-x^2}\begin{pmatrix}2(1+x)&1+x\\1+x&1\end{pmatrix},
\qquad
\frac1{1-y^2}\begin{pmatrix}1&y-1\\y-1&2(1-y)\end{pmatrix}.
```
The difference vanishes as a quadratic form on a nonzero rational vector, so its negative determinant must be square. Multiplying by the nonzero square $(1-x^2)(1-y^2)$ gives the following necessary square in each case.
```math
\begin{aligned}
\Delta_{\rm aligned}&=4x^2+y^2-1,\\[0pt]
\Delta_{\rm mixed}&=(x-y+1)^2+4(1+x)(1-y).
\end{aligned}
```
For a fixed $q$ these tests leave only finitely many arrays. Indeed the matrix difference is nonzero. In the aligned case $x\ne0$ since $q^n$ is a rational circle square and cannot be $\pm i$. In the mixed case the two off-diagonal entries have opposite signs. There are at most two projective directions $(a:b)$, and either quadratic form fixes the scale up to sign.

## 2. Finiteness for the aligned case

The [unit and doubled cases](rank-three-characters.md) and the [rational-point calculations](rational-points.md) already exclude $m=n=1$ and $`\{m,n\}=\{1,2\}`$. Work over $\mathbb Q(i)$ on the double cover of the $q$-line given by $w^2=\Delta_{\rm aligned}$. The genus is at least two as soon as there are six distinct zeros of odd multiplicity, by Riemann–Hurwitz.

First let $n\ge2$. On $q=e^{i\theta}$ we have
```math
\Delta_{\rm aligned}=4\cos^2(n\theta)-\sin^2(m\theta).
```
At the $2n$ maxima of $\cos^2(n\theta)$ this is positive. At the intervening minima it is negative except when $q^{2n}=-1$ and $q^{2m}=1$. By coprimality there are at most two such exceptions, necessarily $q=\pm i$ and $n$ odd. Each negative minimum gives two disjoint intervals with sign changes, hence two distinct odd zeros. For $n=2$ there are eight such zeros, and for $n\ge3$ there are at least $4n-4$.

For $n=1$, $m>2$, clearing the pole gives a degree-$`4m`$ polynomial with nonzero constant term. At a multiple zero where $\cos\theta\ne0$, one of $2\cos\theta=\pm\sin(m\theta)$ and its derivative must hold with the same sign. This works for complex $\theta$ as well. Squaring and eliminating gives
```math
(2z)^2=\frac{m^2-4}{m^2-1}.
```
But $2z$ is an algebraic integer, since $4\Delta_{\rm aligned}$ is monic in $2z$ by the recurrence for $2T_m(z)$. The rational number on the right lies strictly between zero and one. At $\cos\theta=0$ there are at most two zeros, each of order two if present, by the nonzero quadratic coefficient $4-m^2$. At least $4m-4$ simple zeros remain.

## 3. Finiteness for the mixed case

Assume $n>m$ and $(n,m)\ne(2,1)$. Write
```math
A=2(1+x)=2+\epsilon(q^n+q^{-n}),\qquad
B=2(1-y)=2+\delta(q^m+q^{-m})
```
with signs $\epsilon,\delta$. Put $S=A+3B-2$. The Laurent polynomial
```math
F=4\Delta_{\rm mixed}=S^2-8B(B-1)
```
becomes a monic degree-$`4n`$ polynomial with constant term 1 after multiplication by $q^{2n}$. Thus its roots are units in $\overline{\mathbb Q}_2$. Use $v(2)=1$ and write a prime for $`q\,d/dq`$.

**Opposite parities.** Modulo two the polynomial $S$ reduces to
```math
q^{-n}(q^{n-m}-1)(q^{n+m}-1).
```
Every primitive $(n+m)$-th root of unity in the residue field is a simple zero of this expression, since $n+m$ is odd and $\gcd(n+m,n-m)=1$. At each such residue $B$ reduces to neither 0 nor 1. Indeed $q^m$ still has order $n+m\ge5$, whereas those two values would require order 1 or 3. There are at least four primitive roots. Each has exactly two lifts counted with multiplicity as zeros of $F$, since the reduction is a square. At each lift $v(S)=3/2$ and $S'$ is a unit. In
```math
F'=2SS'-8(2B-1)B'
```
the first term has valuation $5/2$ and the second at least 3. All these lifts are simple.

**Both odd.** In fact every zero is simple. Suppose first that the residue of $q$ is not 1. At a zero we have $v(S)\ge3/2$ and thus $v(A-B)\ge1$. Up to an overall sign
```math
A-B=q^{-n}(q^{n-m}-\rho)(q^{n+m}-\rho),\qquad \rho=\epsilon\delta.
```
Since both exponents are even, differentiating gives $v((A-B)')\ge1$, hence $v(S')\ge1$. Also $B'$ is a unit. Otherwise $q^m$ reduces to 1 and $A\equiv B$ forces $q^n$ to reduce to 1 as well. Therefore the second term of $F'$ has valuation 3 and the first has valuation at least $7/2$.

Now let $q$ reduce to 1, so $A,B$ both reduce to zero. From $S=A-B+4B-2$ we have $v(A-B)=1$. The two factors $q^{n\pm m}-\rho$ have positive valuations summing to one. Their derivatives have valuation at least one, so the derivative of the prefactor $q^{-n}$ is the unique contribution of valuation one in $(A-B)'$. Thus $v(S')=1$.

Put $d=v(q-1)$. If $v(q^j-\rho)<1$, it equals $2^{v_2(j)}d$. Indeed odd powers preserve $v(q-1)$, and squaring doubles the valuation while it remains below one. The two possible signs differ by 2. Hence
```math
d=\frac1{2^{v_2(n-m)}+2^{v_2(n+m)}}\le\frac16.
```
Since $m$ is odd, $B=\delta q^{-m}(q^m+\delta)^2$ and $B'=m\delta(q^m-q^{-m})$ both have valuation $2d$. It follows that $v(S)=3/2+d$. The two terms of $F'$ have valuations $7/2+d$ and $3+2d$, which differ.

This proves that there are at least eight odd zeros in all the mixed cases under consideration. Together with Section 2, [Faltings' theorem](https://doi.org/10.1007/BF01388432) applied to the smooth projective models now gives the asserted per-ratio finiteness.

## 4. Excluding an infinite family of aligned ratios

Continue to write $m$ for the corner weight and $n$ for the edge weight. Suppose $3\mid m$, $m$ odd and $n$ even. For $r=z^2$ we have
```math
P(r)=\Delta_{\rm aligned}=2(1+T_n(2r-1))+\frac{T_m(2r-1)-1}{2}.
```
At $r=3/4$, use $2r-1=\cos(\pi/3)$. Since $n$ is prime to 3, $T_n(1/2)=-1/2$ and $T_m(1/2)=-1$. The derivative formula $T_j'(\cos t)=j\sin(jt)/\sin t$ gives
```math
P(3/4)=0,\qquad P'(3/4)=\pm4n.
```
Consequently $P(r)=(4r-3)Q(r)$ with $Q\in\mathbb Z[1/2][r]$ and $Q(3/4)=\pm n$.

Suppose no odd prime divisor of $`n`$ admits 3 as a quadratic residue. For every odd prime where $`4z^2-3`$ has positive valuation, $`Q(z^2)`$ is a unit. Indeed such a prime dividing $`n`$ would have $`3\equiv(2z)^2`$, and 3 itself does not divide $`n`$. At a denominator prime the valuation of $`4z^2-3`$ is already even. Thus the square condition on $`P`$ gives even valuations everywhere away from 2, and $`4z^2-3\equiv1\pmod8`$ forces a positive rational square. Put $`s=\mathop{\mathrm{Im}}\nolimits q`$. Both $`1-s^2`$ and $`1-4s^2`$ are now nonzero squares, contradicting the [rank-zero calculation for <i>E</i><sub>−</sub>](rank-three-characters.md#elliptic-certificates) at abscissa $`4s^2`$. This includes $`m=3,n=4`$.

## 5. Excluding the reverse aligned ratio

For $m=4,n=3$,
```math
\Delta_{\rm aligned}=4z^2 f(z^2),\qquad f(r)=16r^3-16r^2-4r+5.
```
Hence $(1-z^2)f(z^2)$ is square. Putting $X=1/(1-z^2)$ and clearing its fourth power gives a finite rational point on
```math
E:\quad Y^2=h(X)=X^3-12X^2+32X-16.
```
We show that no such point exists.

Let $t$ satisfy $t^3-t^2-3t+1=0$ and put $\theta=8+2t-2t^2$. The cubic is irreducible by the rational root test. Its discriminant is 148 and translation by 1 is Eisenstein at 2, so $\mathbb Z[t]$ is the full ring of integers and 2 is totally ramified. The three real roots lie in $(-3/2,-10/7),(0,1/2),(2,11/5)$. The Minkowski bound $(6/27)\sqrt{148}<3$ leaves only the unique prime over 2, which is principal since $|N(t-1)|=2$. Thus the class number is one. Direct calculation gives $N(X-\theta)=h(X)$ and $[\mathbb Z[t]:\mathbb Z[\theta]]=8$.

For a rational point write $X=a/b^2$ in lowest terms. The norm of $a-b^2\theta$ is a nonzero square. At odd primes the prescribed residue of $\theta$ selects at most one prime ideal of residue degree one, by the index calculation. At 2 there is just one prime, also of degree one. All exponents are therefore even. It follows that
```math
a-b^2\theta=\eta\gamma^2
```
for integral $\gamma$ and a norm-one unit $\eta$. By Dirichlet's unit theorem the norm-one units modulo squares have order four. They are distinguished by signs at the three embeddings, since the norm-one units $-t$ and $2-t^2$ have independent signatures $(+,-,-)$ and $(-,+,-)$.

The first embedding gives the smallest value of $\theta$ by the isolating intervals above. As the product of the three $X-\theta_i$ is positive, the only possible signatures are $(+,+,+)$ and $(+,-,-)$. The latter is impossible modulo four. In the basis $1,t,t^2$, the triples
```math
(a-8b^2,-2b^2,2b^2)\pmod4,\qquad a,b\ \text{not both even},
```
are disjoint from the coordinates of $-t(i+jt+kt^2)^2$ for $i,j,k$ modulo four. The checker enumerates these 64 triples. Thus $X-\theta$ is a square in the cubic field. The [explicit halving formula](genus-three-covers.md#5-halving-and-torsion) shows that every rational point is twice a rational point. By finite generation the rank is zero. The good reductions at 3 and 5 have orders 1 and 8, giving trivial torsion. This proves the exclusion.

## 6. The mixed $3:4$ ratio with one exceptional column

Take the smaller weight first, so $x=\pm T_4(z)$ and after replacing $z$ by $-z$ if necessary $y=T_3(z)$. The determinant condition becomes one of the following, removing a square factor $z^2$ in the second case.
```math
\begin{aligned}
w^2&=64z^8-192z^7-112z^6+336z^5+104z^4-192z^3-55z^2+36z+12,\\[0pt]
w^2&=64z^6+192z^5-112z^4-336z^3+8z^2+144z+41.
\end{aligned}
```
Here $z$ is the real part of a rational circle square, so both $(1+z)/2$ and $(1-z)/2$ are squares. We can do better when all nonextreme entries occur in a single column. The argument uses the polynomial part of a square root at infinity, as in Runge's method.

### Where the denominators occur

Let $x=\epsilon T_4(z)$, $y=T_3(z)$ and $t=b/a$. The light pair $a,c$ has weight three, the heavy pair $b,d$ weight four. In any [valuation row](valuation-rank.md#1-why-low-rank-would-give-two-groups) with maximum magnitude $k$, at least three entries have magnitude $k$. Absorb the signs of the relation into the columns. A nonextreme entry could not have weight three, since the other three signed weights have sum of magnitude at least three. At a nonextreme entry of weight four the other three must sum to $\pm2$ after normalization. Thus the nonextreme magnitude is $k/2$, and the two light entries have the same sign. In a full row the two light entries have opposite signs.

Write $N$ for the positive denominator of $z$ in lowest terms. The product phase of the light pair is $q^4$ up to inversion. By the preceding signs and the valuation formula for the normalized phases, this phase has nonzero valuation at a Gaussian prime over $p$ exactly when the row at $p$ has a nonextreme entry. These are precisely the primes of $N$, since $2z=q+q^{-1}$ and the center root is odd. More explicitly, the absolute valuation of $q^4$ there is $4k$, so $v_p(N)=k$. All such $k$ are even. Hence $N$ is an odd square with every prime divisor $1\bmod4$, and $N\ge25$ since $0<|z|<1$.

At a prime of $N$ the original integral offset in the nonextreme column vanishes modulo $p$, and the other three are units, by the Gaussian factorization. Thus $t\equiv0\pmod p$ for an exception at $b$ and $t\equiv1\pmod p$ for an exception at $d$.

### One common choice of sign

Keep the full discriminant $\Delta=\Delta_{\rm mixed}$, including the factor $z^2$ when $\epsilon=-1$. Put $r=1-x^2$, $s=1-y^2$. Multiplying the difference of the mixed forms by $rs$ gives a quadratic in $t$ with leading coefficient $L=s-2r(1-y)$ and linear coefficient $2M=2s(1+x)-2r(y-1)$. Its discriminant divided by four is $rs\Delta$. Therefore a **signed** square root is
```math
w=\frac{Lt+M}{(1-z^2)(8z^3-4z)(4z^2-1)},\qquad w^2=\Delta,
```
because the square of the denominator is $rs$. At each prime $p\mid N$, the leading terms of $L,M$ as polynomials in $z$ are $-512z^{11},256z^{11}$, and the denominator has leading term $-32z^7$. Consequently
```math
\frac{w}{8z^4}\equiv2t-1\pmod p.
```
If all exceptional entries occur in one column, a single global choice of $w$ or $-w$ makes this ratio 1 at every prime of $N$. This includes the case of a single denominator prime.

### The bounded integer

Use this sign and put
```math
R(z)=8z^4-12\epsilon z^3-16z^2-3\epsilon z-17+3\epsilon.
```
Direct expansion gives
```math
\Delta-R^2=\begin{cases}
-8(78z^3+64z^2+6z+23),&\epsilon=1,\\[0pt]
8(90z^3-76z^2+15z-50),&\epsilon=-1.
\end{cases}
```
At $p^k\parallel N$ we have $v_p(w+R)=-4k$, while $v_p(\Delta-R^2)\ge-3k$. Thus $w-R$ is divisible by $p^k$. At all other primes both terms are integral. In particular they are odd at 2 since $z$ is odd there. It follows that $w-R$ is an integer multiple of $2N$.

On $[-1,1]$ the expression $8z^4-16z^2$ lies in $[-8,0]$, giving $|R|\le43$. Also $|w|\le5$ from the discriminant formula and $|x|,|y|\le1$. Therefore $|w-R|\le48<2N$ and $w=R$. Neither displayed cubic can vanish. By the rational root theorem $N$ would divide its leading coefficient, but neither coefficient is divisible by the square of a prime $1\bmod4$.

This rules out one exceptional column. When both occur the leading signs at the denominator primes disagree, so this integrality argument does not settle the remaining mixed placements.

## 7. An effective procedure for a single exceptional column

The bounded-integer method works at every fixed ratio when all the nonextreme entries lie in one column. The equal and doubled cases are already excluded, so assume $m\ne n$ and $`\{m,n\}\ne\{1,2\}`$. A nonextreme entry must have the larger weight. Indeed, if its weight is $l$ and the other weight is $h>l$, then the three extreme terms have signed sum of magnitude at least $l$ after normalization. In an exceptional row the two lighter entries must agree in sign after orienting the relation, since otherwise the third extreme alone cannot be canceled. In full rows each pair cancels separately. Thus the primes of the denominator of $z$ are exactly those with an exception, as in Section 6. The denominator is odd.

Write $x=\sigma T_n(z)$, $y=\tau T_m(z)$ and again set $r=1-x^2$, $s=1-y^2$. Let $U_j$ denote the Chebyshev polynomial of the second kind, so $U_{j-1}(\cos\theta)\sin\theta=\sin(j\theta)$. A signed square root and its denominator are
```math
w=\frac{Lt+M}{H},\qquad
H=(1-z^2)U_{n-1}(z)U_{m-1}(z),\qquad t=b/a.
```
Here $H^2=rs$, $L=s-2r(1-y)$ in both cases, and $M=s(1+x)-r(y-1)$ for mixed pairs or $M=sx$ for aligned pairs. These follow from the two matrices in Section 1.

For each odd prime of the denominator of $z$, the following table gives the reduction of the ratio of $w$ to the indicated polynomial $T$, whose leading term is a square root of the leading term of $\Delta$.

| Placement | $T$ | Reduction of $w/T$ |
|---|---|---|
| Mixed, $n>m$ | $T_n(z)$ | $\tau(2t-1)$ |
| Aligned, $n>m$ | $2T_n(z)$ | $\tau t$ |
| Aligned, $m>n$ | $T_m(z)$ | $\sigma$ |

In the first two rows the light pair contains $a$. The heavy exception makes $t$ reduce to 0 or 1 in the first row, and to $1$ or $-1$ in the second. In the last row interchange the corners if necessary to put the exception at $b$, so $t$ reduces to zero. Each reduction in the last column is therefore one fixed sign at every denominator prime.

For the computations, $H/(xy)$ reduces to $-\sigma\tau$ by leading terms. When $n>m$, divide $Lt+M$ by $x^2y$. The result reduces to $1-2t$ in the mixed case and $-2t$ in the aligned case. When $m>n$ in the aligned case, divide by $xy^2$ instead to obtain $-1$. Only powers of two occur as leading coefficients of the Chebyshev polynomials, so these reductions apply at every odd denominator prime.

Take the polynomial part $R$ of the expansion of $\sqrt{\Delta}$ at infinity with the leading term of $T$. It is obtained by successively matching coefficients of $R^2$ from the top down, dividing only by powers of two. Thus $R\in\mathbb Z[1/2][z]$ and $\deg(\Delta-R^2)<\deg R$. As in Section 6, choose one sign for $w$ so that $w/R$ reduces to 1 at every denominator prime. Then $w-R$ is integral at these primes and at all other odd primes. For a power of two $D$ clearing the coefficients of $R$, the number
```math
j=D(w-R)\in\mathbb Z,\qquad |j|\le D\left(5+\sum_i |[z^i]R|\right)
```
is bounded effectively because $z$ is integral at 2 and $|z|\le1$.

For each integer in this explicit interval take the rational roots of
```math
\Delta(z)-(R(z)+j/D)^2=0.
```
None is an identity, since Sections 2 and 3 give odd-multiplicity zeros after substitution of the circle parameter. Recover the finitely many candidate directions and scales from the matrices in Section 1 and test the original square conditions. This terminates without an ineffective height bound from Faltings' theorem.
