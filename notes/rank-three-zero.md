# A zero coefficient and two equal magnitudes

**Research note · 8 December 2026.** The argument below allows arbitrary intermediate Gaussian exponents, arbitrary prime support and arbitrary signs. It does not require the center root to be squarefree. The two elliptic obstructions used at the end are proved in [the character note](rank-three-characters.md#elliptic-certificates).

## 1. Statement

Let $N$ be the [Gaussian valuation matrix](valuation-rank.md). Suppose a primitive relation $Nh=0$ has three nonzero coefficients of magnitudes $a,a,c$, where $a,c>0$ and $\gcd(a,c)=1$. Call their labels $A,B,C$ in that order. The fourth coefficient vanishes. Assume that $A,B$ carry equal absolute weights in the **additive** relation among the three offsets. Then the following cases are impossible.

| Active labels | Excluded values of $c$ |
|---|---|
| Two corners and one edge, with any placement of $C$ | $2\mid c$ or $3\mid c$ |
| Two edges $A,B$ and one corner $C$ | $4\mid c$ or $3\mid c$ |

In particular a relation $(\pm1,\pm1,\pm4,0)$ in the order of two corners followed by two edges is impossible, as is its edge exchange. A direct proof of this case is in Section 3. The theorem does not treat a triple consisting of two edges and a corner with the repeated coefficients on one edge and the corner.

## 2. The common angle and a denominator lemma

Choose rational unit phases as in [the character construction](rank-three-characters.md#from-prime-valuations-to-angles). We write $U_X=e^{iX}$ for the phase associated with label $X$. Each phase is a square on the rational unit circle, with odd real part and imaginary part divisible by 8 in $\mathbb Z_2$. Invert phases as needed so that
```math
U_A^a U_B^a=U_C^c.
```
Inversions only change signs in the additive relation. Choose rational half angles $H=(A+B)/2$, $K=(A-B)/2$, using the product and quotient of rational square roots of $U_A,U_B$. Their cosines are odd at 2. Indeed a rational unit vector has odd common denominator in lowest terms, and if its square has real part $1\bmod4$ then the vector itself has odd real part. For such a vector the imaginary part is divisible by four, by reduction modulo eight.

Put
```math
g=\gcd(c,2),\qquad n=c/g,\qquad m=2a/g.
```
Then $\gcd(n,m)=1$. There is a rational unit vector $V=e^{i\theta}$ with odd real part such that
```math
e^{iH}=\pm V^n,\qquad U_C=\pm V^m.
```
Indeed, in the group of rational unit vectors with odd real part modulo $`\{\pm1\}`$, the Gaussian valuations embed the group into a free abelian group. The kernel before taking the quotient consists just of $\pm1$ because $\pm i$ have even real part. The identity $2a[H]=c[C]$ gives $m[H]=n[C]$. Bézout's identity gives a common vector in this group. None of $V$'s nonzero powers has a zero real or imaginary coordinate, since otherwise $V$ would be a Gaussian root of unity and the $C$ offset would vanish.

Let $D$ be the reduced common denominator of $V$. For each prime $p\nmid D$, the reduced denominator of either coordinate of $e^{iK}$ has **even** $p$-adic valuation. To see this, let $v$ denote a Gaussian valuation over $p$. Then $v(e^{iH})=0$ and $e^{iH}e^{iK}=U_A$, so $v(e^{iK})$ is even. For odd $p$, the exponent of $p$ in the reduced denominator of either coordinate of a rational unit vector $Z$ is $|v(Z)|$ at a split prime and zero at an inert prime. This follows from $`2\mathop{\mathrm{Re}}\nolimits Z=Z+Z^{-1}`$ and $`2i\mathop{\mathrm{Im}}\nolimits Z=Z-Z^{-1}`$. The common denominator is odd. The same formulas show that the reduced denominator of either coordinate of $V^j$ is $D^{|j|}$ for $j\ne0$.

The additive relation has the form $\sin A\pm\sin B=\pm b\sin C$, where $b=1$ for two corners and $b=2$ for two edges $A,B$. The addition formulas yield one of
```math
2\sin(n\theta)\cos K=\pm b\sin(m\theta),\tag{S}
```
```math
2\cos(n\theta)\sin K=\pm b\sin(m\theta).\tag{D}
```
All signs introduced by choices of half angles have been absorbed on the right.

## 3. Even $c$, including the pattern $(0,1,1,4)$

Here $m=a$ is odd. For every positive $j$,
```math
v_2(\sin(j\theta))=v_2(\sin\theta)+v_2(j).
```
For odd $j$ divide the multiple-angle expansion by $\sin\theta$ and reduce modulo two. For even $j$ use doubling and the oddness of every cosine. Thus (S) forces $1+v_2(n)=v_2(b)$. This fails for $b=1$ or $n$ even, exactly the even cases in the theorem.

In (D) the numerator of $\cos(n\theta)$ is coprime to that of $\sin(m\theta)$ at every odd prime outside $D$. Otherwise reducing $V$ at a Gaussian prime above it gives $V^{2n}=-1$ and $V^{2m}=1$. Raising the first equation to $m$ and the second to $n$ contradicts oddness of $m$. By the denominator lemma and (D), every prime in the numerator of $\cos(n\theta)$ has even exponent. This numerator is odd and coprime to $D$. Also $V$ is itself a square in the rational circle, since $V^m=\pm U_C$ is a square and $m$ is odd. Hence $D$ is square and $|\cos(n\theta)|$ is a rational square.

Replace $V^n$ by its negative if necessary to give positive real part. This vector is still a square because $-1=i^2$. Write it as $e^{2iu}$ with $\cos u,\sin u$ rational. Then
```math
1,\qquad 1-\sin^2u,\qquad 1-2\sin^2u
```
are nonzero rational squares with nonzero square common difference in absolute value. Equivalently $`x=2\sin^2u-1`$ gives a nonzero ordinate on $`y^2=x(x-1)(x+1)`$, since the product equals $`4\cos^2u\sin^2u\cos(2u)`$. This contradicts the [rank-zero calculation for <i>E</i><sub>1</sub>](rank-three-characters.md#elliptic-certificates).

For $a=1,c=4$ specifically, $H=2\theta$ and $C=\theta$ modulo $\pi$. Equation (S) with $b=1$ would give $4\cos\theta\cos K=\pm1$. Equation (D) gives the square test on $|\cos(2\theta)|$ just proved. This covers all signs.

## 4. A factor of three in $c$

By Section 3 we may assume $n$ odd. Indeed even $n$ means $4\mid c$. Write $n=3k$, put $\phi=k\theta$, and note $3\nmid m$.

**Equation (S).** Factor
```math
\sin(n\theta)=\sin\phi\,(4\cos^2\phi-1).
```
Write $J=4\cos^2\phi-1$. Its reduced denominator is $D^{2k}$ and its numerator is $3\bmod8$ since the cosine is odd. If an odd prime outside $D$ divides both $J$ and $\sin(m\theta)$, then $V^{2n}=V^{2m}=1$ after reduction, so $V^2=1$ and $J\equiv3$. Likewise a common prime of $J$ and $\sin\phi$ must divide 3. Consequently by (S) and the denominator lemma every prime in the numerator of $J$, with the possible exception of 3, has even exponent.

In fact $3$ cannot divide this numerator. The rational unit circle modulo 3 has four elements, and $3\nmid D$. If $3\mid J$, then $\sin\phi\equiv0\pmod3$ and oddness of $k$ implies $\sin\theta\equiv0\pmod3$. The multiple-angle expansion gives
```math
v_3(\sin(m\theta))=v_3(\sin\theta)\le v_3(\sin\phi)\lt v_3(\sin(n\theta)).
```
This contradicts (S), since $\cos K$ is integral at 3 and $b$ is a unit there. Thus the numerator of $J$ must be a signed odd square, contradicting its residue 3 modulo eight.

**Equation (D).** Factor
```math
\cos(n\theta)=\cos\phi\,(4\cos^2\phi-3),\qquad J'=4\cos^2\phi-3.
```
The denominator of $J'$ is $D^{2k}$ and its numerator is $1\bmod8$. A common odd prime of $J'$ and $\cos\phi$ must divide 3. If an odd prime outside $D$ divides $J'$ and $\sin(m\theta)$, then $V^{2n}=-1$ and $V^{2m}=1$ in the residue field. Coprimality of $m,n$ implies $V^4=1$, hence $V^2=-1$. Since $k$ is odd this gives $\cos\phi=0$ in that field, so the prime is 3. By (D) and the denominator lemma every prime in the numerator of $J'$ except possibly 3 has even exponent. Its residue 1 modulo eight now forces a positive sign and even exponent at 3 as well.

Thus $`J'=1-4\sin^2\phi`$ is a rational square, as is $`1-\sin^2\phi`$. For $`x=4\sin^2\phi`$ this gives a nonzero ordinate on $`y^2=x(x-1)(x-4)`$, excluded by [the calculation for <i>E</i><sub>−</sub>](rank-three-characters.md#elliptic-certificates). This completes the proof.

## Scope and checks

The proof uses no bound on the coefficients $a,c$ or on the number or exponents of the primes. It leaves the other placements and divisibility classes open except where [earlier short relations](rank-three-characters.md) already apply. The [elementary checker](../code/check_rank_zero.py) verifies the multiple-angle identities and denominator arguments on sample rational unit vectors, and checks the two elliptic substitutions as polynomial identities. The general coprimality arguments are given above.
