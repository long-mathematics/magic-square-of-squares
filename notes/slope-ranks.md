# Excluding all offset ratios of height at most 100

**9 December 2026.** Write the nine entries of a magic square as $E+iA+jB$ for $-1\le i,j\le1$, with $E=e^2$. Order the absolute values of the nonzero steps and write $|A|:|B|=u:v$ in lowest terms with $0<u<v$. We may exchange and negate steps because these operations permute the nine entries. Pairwise distinctness requires $v\ne 2u$. We obtain the following computer-assisted exclusion.

**Proposition.** Every magic square of nine distinct positive rational squares has $v>100$. The exclusion covers all 3,042 admissible ratios in this range at every center size and every Gaussian valuation rank. It uses elliptic and genus-two descent together with a local calculation at two. The proof and code are research results awaiting external review.

Let $|A|=hu$, $|B|=hv$ in primitive integral root coordinates, and put $t=h/E$. The nine normalized entries are $1+ct$ for

```math
c\in L=\{0,\pm u,\pm v,\pm(u+v),\pm(v-u)\}.
```

Every root is odd. Indeed an even center root would force every root to be even by the opposite-pair identity modulo four. For an odd center root every opposite pair consists of two odd roots. Thus each entry is one modulo eight, so $8\mid h$ and $`t\in8\mathbf Z_2\setminus\{0\}`$.

## An elliptic rank test at a common midpoint

Pick four distinct offsets $a<b<c<d$ with $a+d=b+c=m$. Set $r=c-b$, $s=d-a$ and $Z=2/t+m$. Then $Z^2$, $Z^2-r^2$ and $Z^2-s^2$ are all rational squares. For example,

$$
Z^2-s^2=4(1+at)(1+dt)/t^2.
$$

The inner pair gives the same identity for $r$. Consequently $X=Z^2$ is the abscissa of a rational point $P$ on

$$
E_{r,s}:\quad Y^2=X(X-r^2)(X-s^2).
$$

Write $v_2(X)=-2k$. Since $m$ is integral and $v_2(t)\ge3$, we have $k\ge2$ and $v_2(Y)=-3k$. The duplication formula then gives

$$
x(2P)=\frac{(X^2-r^2s^2)^2}{4Y^2},\qquad v_2(x(2P))=-2k-2.
$$

The valuations keep decreasing under doubling. Thus $P$ has infinite order, so any one pair of distances for which $E_{r,s}(\mathbf Q)$ has rank zero excludes the slope. Dividing both distances by their gcd gives an isomorphic elliptic curve.

For example, at $u:v=7:13$ the offsets $-20,-13,-7,0$ have common pair sum $-20$. Their distances are 6 and 20. PARI/GP gives upper rank zero for $Y^2=X(X-9)(X-100)$, eliminating this ratio regardless of the size of the center.

The [elliptic checker](../code/check_slope_ranks.gp) enumerates every eligible pair $u,v$ through 100 and every equal-sum quartet until it finds a rank-zero witness. It uses the **upper** endpoint of the interval from `ellrank`. This excludes 3,030 slopes. The remaining twelve, in order of $v$, are $(26,51),(19,60),(41,60),(38,63),(29,65),(60,71),(60,79),(53,85),(3,86),(29,94),(33,97),(80,97)$. [PARI/GP documentation for ellrank](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

## Genus-two descent on the twelve ratios

Choose six distinct elements $r$ of $L$. The curve

$$
D:\quad W^2=\prod_r(x-r)
$$

has genus two. The substitution $x=1/T$, $y=T^3W$ gives $y^2=\prod_r(1-rT)$. The factor for $r=0$, if present, is one. A genuine square supplies points over $T=t$ and $T=-t$ with ordinates congruent to one modulo four. On the residue disc of $(0,1)$ the integrals of $dT/y$ and $`T\,dT/y`$ give a two-by-two matrix whose determinant has valuation $3v_2(t)$. Thus the Jacobian has rational rank at least two. The [proof of the logarithm calculation](slope-jacobian.md) includes bad reduction at two.

For each of the twelve slopes, the [split 2-descent checker](../code/check_slope_descent.py) exhibits a choice of six roots for which the Jacobian has rank at most one. It maps one branch point to infinity and computes on a monic quintic with five rational roots. In this model the Kummer map uses the five differences from the roots, with product a square. There are four independent rational 2-torsion classes. Local conditions on the global squareclasses therefore give an upper bound on the rational rank after subtracting four. A bound of one already contradicts the two logarithms. [Stoll, *Implementing 2-descent for Jacobians of hyperelliptic curves*](https://www.impan.pl/shop/publication/transaction/download/product/83397)

For clarity, for six branch values $r_0,\ldots,r_5$ set $d_i=r_0-r_i$ and $D=\prod_{i=1}^5d_i$. The substitutions $Z=D/(x-r_0)$ and $V=D^2W/(x-r_0)^3$ give $V^2=\prod_{i=1}^5(Z+D/d_i)$. Translate the smallest root to zero. Call the resulting roots $b_i$. Global Kummer coordinates can have odd valuation only at 2 and at primes dividing some $b_i-b_j$, by unramifiedness at odd primes of good reduction. Include the real sign as well. At a branch point $b_j$ the $`j`$ th squareclass is $\prod_{i\ne j}(b_j-b_i)$. At other sampled abscissas a square product of the five differences proves local liftability. The full local Kummer image has dimension two over the reals, six at 2 and four at odd primes, since all the 2-torsion is rational and the Jacobian has dimension two. The checker requires a basis of exactly that dimension at every listed place before imposing membership. [Schaefer, *2-descent on the Jacobians of hyperelliptic curves*](https://doi.org/10.1006/jnth.1995.1044)

For $3:86$ one can use $r=-89,-86,-83,0,86,89$. The 36 global squareclass coordinates satisfy 31 independent binary equations. This gives rank at most $36-31-4=1$. Across the twelve certificates, six rank upper bounds are zero and six are one.

## Reproduction and scope

Run from the repository root with PARI/GP and Python 3.

~~~sh
gp -fq -s 128M code/check_slope_ranks.gp
python3 code/check_slope_descent.py
~~~

A bound on $v$ is a bound on the reduced ratio of the steps. The center $e^2$ can vary freely in these tests. The argument that could prove nonexistence would have to exclude every coprime $u,v$, including slopes of unbounded height. The [conditional global height calculation](conditional-height.md) addresses that separate issue.
