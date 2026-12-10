# Full 2-descent on the two degree-nine elliptic covers

For the [mixed covers](genus-two-mixed.md) of the two open classes, a second descent improves the rank bound at $k=1/2$ from seven to five. The computations also exhibit a limitation of using just the descent images at two.

| $k$ | Dimension after local conditions | Rank interval over $K$ | Dimension after restriction to both dyadic places | Kernel dimension |
|---|---:|---:|---:|---:|
| $-2$ | 7 | $1$ to $6$ | 5 | 2 |
| $1/2$ | 6 | $1$ to $5$ | 5 | 1 |

These kernels concern the space of **candidates**. Whether all of these classes come from global points is open.

## 1. The Kummer map

Use $K,U,V,J_0,J_1,J_2$ from the [construction](genus-two-mixed.md#1-combining-the-cubic-fields), and take $R=U(k)V(k)$ without the square scaling. This gives an isomorphic curve by scaling $X,Y$ by $s_k^2,s_k^3$ respectively. Put
```math
\Delta=J_1^2-4J_0J_2,\qquad L=K(\sqrt\Delta),\qquad
\theta=R(-J_1+\sqrt\Delta)/2.
```
The equation is $Y^2=X(X-\theta)(X-\bar\theta)$ and $[L:K]=2$. Its only nonzero rational 2-torsion point over $K$ is $T=(0,0)$. By [odd-degree 2-descent](https://doi.org/10.4064/aa98-3-4) in genus one, the map to squareclasses in the cubic algebra $K\times L$ is injective modulo doubling. Projection to $L$ loses no information, since the norm determines the discarded component modulo squares. The map to $L^\times/L^{\times2}$ sends $O$ to $1$, $T$ to $-\theta$ and all other global points to $X-\theta$. The same projection works locally, using the product algebra at split places.

There is a point $P_k$ given by $q=U(k)$ in the construction, with $X=J_2 U(k)^2$. For $z$ take the derivative of $q^2V(t)-RU(t)$ at $k$, holding $q$ fixed. The checker verifies the equation and independence of the images of $T,P_k$ already by localization. This gives the lower bounds, since the torsion contribution to the dimension modulo two is one.

## 2. Certifying the global squareclasses

Let $S$ consist of all 24 primes of $L$ over $2,5,23,83$. At every other prime the monic cubic is integral with unit discriminant. If $X$ has a denominator, its valuation is even by the elliptic equation. Otherwise the three roots are distinct modulo the prime and at most one factor can have positive valuation, which must then be even. This argument works after passing to the unramified splitting field locally. The class of $-\theta$ is also supported on $S$.

We only need the class number of $L$ to be odd. The degree-nine field $K$ has certified class number one. Both dyadic primes ramify in $L/K$, and the relative discriminant has norm $2^{18}$, so no other finite place ramifies. The unique real place splits. Write $\sigma$ for the nonidentity automorphism of $L/K$. By the [ambiguous class number formula, Theorem 1](https://arxiv.org/abs/1309.1071),
```math
|\mathrm{Cl}(L)^{\langle\sigma\rangle}|=
\frac{2}{[\mathcal O_K^\times:\mathcal O_K^\times\cap N_{L/K}(L^\times)]}.
```
A fundamental unit has Hilbert symbol $-1$ against $\Delta$ at the degree-three dyadic place. Thus the denominator is at least two and the fixed group is trivial. A nonzero elementary abelian 2-group acted on by an involution has a nonzero fixed vector, since $(\sigma-1)^2=0$ in characteristic two. Applied to $\mathrm{Cl}(L)[2]$, this proves the claim.

It follows that the classes with even valuations away from $S$ have dimension at most $10+24=34$. Indeed the valuation parities at $S$ leave a kernel represented by units, since an ideal whose square is principal must be principal. The signature $(2,8)$ gives unit dimension ten modulo squares. The checker obtains candidate units and prime generators from PARI, verifies their ideals exactly, and checks that the 34 columns have independent local squareclasses. Thus they form a basis. This argument does not rely on a conjectural degree-eighteen class group or regulator computation.

## 3. The local conditions

At each of the 17 primes $v$ of $K$ in the support, let $m$ be the number of factors of $L\otimes_K K_v$. The dimension of $E(K_v)[2]$ is $m$, as the quadratic factor is either irreducible or split. By the open formal subgroup the dimension of $E(K_v)/2E(K_v)$ is $m$ at odd primes and $m+[K_v:\mathbb Q_2]$ at two.

The [checker](../code/genus_two_full.gp) starts with $T$ and tries local abscissas, checking the square condition on the right side and retaining independent images. The factor $p^{20}$ in the square test clears small denominators without affecting the result. In each field factor it records valuation parity and unit logarithms modulo squares, using modulus $\mathfrak P^{2e+1}$ for dyadic ramification index $e$ and $\mathfrak P$ at odd places. Hensel's lemma proves sufficiency. Sampling only supplies witnesses. The calculation requires the full theoretical dimension at each prime.

For each prime, apply a basis of the left kernel of the local image matrix to the 34 global columns. The stacked constraints have ranks 27 and 28. At the real place the two nonzero roots are negative. The interval between them has a point above its midpoint, and the corresponding two signs generate the real image. The real condition adds no constraint in either computation. Subtracting one for 2-torsion gives the claimed upper bounds.

Finally localize the surviving columns at both dyadic places together. Each image has dimension five, giving the kernels in the table. Consequently the rank inequalities alone do not supply a basis of the global logarithm space. Successive local halving cannot simply be assumed to imply global halving.

Run from the repository root with PARI/GP.

~~~sh
gp -fq -s 256M code/genus_two_full.gp
~~~
