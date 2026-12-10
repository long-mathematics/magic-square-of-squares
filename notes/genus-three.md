# The genus-three mixed branch via a genus-two quotient

**Research note · 8 December 2026.** Let

$$
f(t)=t^4-16t^3+126t^2+80t+1,\qquad
C:\ z^2=t f(t),\qquad B:\ w^2=f(u^2).
$$

We work with smooth projective models. The following is an unconditional calculation with an [exact SageMath and PARI certificate](../code/genus_three.py).

**Theorem.** The rational points are

```math
C(\mathbb Q)=\{(0,0),\infty\},\qquad
B(\mathbb Q)=\{(0,1),(0,-1),\infty_+,\infty_-\}.
```

Indeed the second statement follows from the first by $(u,w)\mapsto(u^2,uw)$. At infinity on $B$ the coordinate $w/u^4$ tends to $1$ or $-1$. The other degree-two quotient $(u,w)\mapsto(u^2,w)$ is elliptic. The proof uses only $C$.

In the [mixed placement of the relation with magnitudes 1,1,2,2](rank-three-characters.md#what-happens-for-mixed-placements), the branch $`\sigma=-1`$ requires a point of $`B`$ giving $`x=(u^2-1)/(u^2+1)`$ with $`x\ne\pm1`$. The theorem excludes that branch. This argument makes no assertion about $`\sigma=1`$ or other coefficient patterns.

## 1. A two-dimensional descent image

Let $J$ be the Jacobian of $C$ and use $\infty$ as the base point. Take

$$
T=[(0,0)-\infty],\qquad
D=(a(t),b(t))=(t^2-14t+1,38t-2)
$$

in Mumford notation. Thus $D$ is the sum of the two points over the roots of $a$ with $z=b(t)$, minus $2\infty$. The divisibility $a\mid tf-b^2$ checks the definition.

We use [Stoll, *Implementing 2-descent for Jacobians of hyperelliptic curves*, §4](https://doi.org/10.4064/aa98-3-4), in particular Lemmas 4.1, 4.3, 4.4, 4.8 and Proposition 4.6. Let $\theta$ be a root of the irreducible quartic $f$ and $K=\mathbb Q(\theta)$. For $F=\mathbb Q$ or a completion, the descent map embeds $J(F)/2J(F)$ into the square classes of $K\otimes F$. Here we project from the norm kernel in $F\times(K\otimes F)$, since the second component determines the first. The class of a nonbranch point minus $\infty$ maps to $t-\theta$. Sum over a conjugate pair by multiplying the two images. In particular

$$
\delta(T)=-\theta,\qquad \delta(D)=\theta^2-14\theta+1.
$$

The dimension of $J(F)[2]$ is the number of irreducible factors of $tf$ over $F$ minus one. In particular $J(\mathbb Q)[2]=\langle T\rangle$. At $F=\mathbb Q_p$, the dimension of $J(F)/2J(F)$ is the same as that of $J(F)[2]$, with two added at $p=2$.

**Finite valuations.** We show that the projected descent image has even valuations everywhere. The discriminant of $tf$ is $-2^{25}3^3\cdot37$. Proposition 4.6 gives this immediately away from $2,3$, including at $37$.

* There is just one prime above $3$, of ramification index four and residue degree one. The local image has dimension one. Since $f(t)\equiv(t-1)^4\bmod3$, the image $-\theta$ of $T$ is a nonsquare unit there, so it spans.
* Above $2$ there are two primes, each of ramification index two and residue degree one. The local image has dimension four. The following four elements form a basis.

$$
-\theta,\qquad \theta^2-14\theta+1,\qquad
4-\theta,\qquad \theta^2+\theta+1.
$$

For the third element take a point with $t=4$, since $f(4)=1569\equiv1\bmod8$. For the fourth take conjugate points over the roots $\zeta$ of $t^2+t+1$. The value $\zeta f(\zeta)=45-96\zeta$ is a square in $\mathbb Q_2(\sqrt{-3})$. Indeed $45=(-3)(-15)$ is a square there and the ratio to 45 belongs to $1+8\mathcal O$, hence is a square by Hensel's lemma. Choose the two ordinates conjugately.

The checker tests the 15 nonempty products. Each is nonsquare in at least one of the two completions, proving independence. The four valuation pairs, up to interchange of the primes, are $(0,0),(10,4),(0,0),(0,0)$. Thus the whole image has even valuations here too.

**Global dimension.** The field $K$ has class number one, verified with PARI's certification step, and signature $(2,1)$. Consequently every class with even finite valuations is represented by a unit, and the unit square classes have dimension three. At the embedding given by the smaller real root of $f$, the image must be positive. Both real roots are negative, and no real point lies strictly to the left of the smaller root because $tf(t)<0$ there. Hence $t-\theta$ is positive at this embedding for every real nonbranch point, and the conclusion extends by continuity and the real generation statement of Lemma 4.8. This condition cuts out at least one dimension since $-1$ fails it.

We have proved $\dim J(\mathbb Q)/2J(\mathbb Q)\le2$. The local calculation at two gives independent images for $D,T$, proving equality. Thus the rank is one and $\langle D,T\rangle$ has finite odd index. For clarity, surjectivity modulo two implies that multiplication by two on the finitely generated quotient is surjective, so the quotient is finite of odd order. No saturation at any odd prime will be needed.

## 2. A sieve at 23 leaves two residue discs

Write $j(P)=[P-\infty]$. At the good prime $23$ the point counts on $C$ over $\mathbb F_{23}$ and $\mathbb F_{23^2}$ are 29 and 549. Therefore

```math
\#J(\mathbb F_{23})=\frac{29^2+549}{2}-23=672=32\cdot21.
```

This also follows by counting effective degree-two divisors and subtracting 23 for the exceptional linear system over the identity. Direct computation gives $21\bar D=0$. Since $21J(\mathbb F_{23})$ is a 2-group and the index above is odd, every rational point satisfies

```math
21j(\bar P)\in\{0,\bar T\}.
```

Indeed an odd multiple of $j(P)$ belongs to $\langle D,T\rangle$, and multiplication by an odd integer is invertible on that 2-group. Enumerating the 28 affine points leaves only $(0,0)$, and $\infty$ passes as well.

## 3. Each surviving disc contains one rational point

We give the local calculation to first order so that no numerical integration or precision estimate is needed. Use coordinates on the Jacobian logarithm dual to

```math
\omega_0=\frac{dt}{2z},\qquad \omega_1=\frac{t\,dt}{2z}.
```

We use the usual [Chabauty–Coleman argument](https://arxiv.org/abs/math/0603557) that the abelian logarithm on differences of points in the same disc is computed by integrating the regular differentials in a local parameter. For a displacement divisible by 23, all terms after the linear term vanish modulo $23^2$, since $n-v_{23}(n)\ge2$ for $n\ge2$.

Compute $22D$ by exact rational Jacobian arithmetic. Its Mumford pair reduces modulo $23^2$ to

$$
(t^2+78t+70,\ 383t+320).
$$

The roots of $a$ modulo 23 are 2 and 12, both simple, with nonzero ordinates. The first polynomial for $22D$ differs from $a$ by $23q$ modulo $23^2$, where $q=4t+3$. Its roots move by $-23q(t)/a'(t)$ modulo $23^2$, and the second polynomial chooses the same ordinate branches as $D$ modulo 23. Pairing each lifted point with the corresponding point of $D$ gives

```math
\frac{\log(21D)}{23}\equiv
-\sum_{t\in\{2,12\}}
\frac{q(t)}{2b(t)a'(t)}(1,t)=(11,9)\pmod{23}.
```

In particular $D$ has nonzero logarithm. Write $\log(21D)/23=(v_0,v_1)$. The regular differential $v_1\omega_0-v_0\omega_1$ kills the logarithms of $J(\mathbb Q)$, since $D$ spans the free part over $\mathbb Q$ and torsion maps to zero. Its reduction is $`(9-11t)\,dt/(2z)`$. It is nonvanishing at $(0,0)$ because $z$ is a parameter there and $(tf)'(0)=1$. At infinity $\omega_0$ has order two and $\omega_1$ has order zero, so it is nonvanishing there as well.

In either disc, a local parameter centered at the known point has value $s\in23\mathbb Z_{23}$. The integral of the annihilating differential has linear coefficient a unit. For $s\ne0$ all higher terms have strictly larger valuation than $s$, by the same denominator estimate. The integral therefore vanishes only at $s=0$. This proves the theorem.

## Reproduction

Run [code/genus_three.py](../code/genus_three.py) with a Python interpreter containing SageMath. The calculation was checked with SageMath 10.9. It certifies the field and local computations, counts over the two residue fields, enumerates the sieve and computes $22D$ over $\mathbb Q$ before reduction. The rank and uniqueness deductions use the arguments above.
