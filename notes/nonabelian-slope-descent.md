# Quadratic Chabauty and finite descent at a fixed slope

Fix coprime $0<u<v$ with $v\ne2u$. Write $`S=\{\pm u,\pm v,\pm(u+v),\pm(v-u)\}`$ and let $C/\mathbf Q$ be the smooth projective curve obtained by adjoining the eight roots $x_c=\sqrt{1+cT}$ to $\mathbf Q(T)$. It has genus $321$. Put $`J=\mathop{\mathrm{Jac}}\nolimits(C)`$. A valid square forces $`\mathop{\mathrm{rank}}\nolimits J(\mathbf Q)\ge312`$. [The fixed-slope logarithm and character calculations](slope-jacobian.md)

## An exact point-count target

The fiber $B$ at $T=0$ consists of $256$ rational points, one for each vector of signs $x_c=\pm1$. At a finite branch value $T=-1/c$ the opposite entry would give $x_{-c}^2=2$, so that fiber contains no rational point. At a point over infinity the function $x_{-c}/x_c$ is a unit with residue squaring to $-1$, which excludes rationality there as well.

Every other rational point has $T\ne0$ and eight nonzero rational roots. Its nine entries are positive, and the nine offsets are distinct, so it gives a valid square after clearing denominators. Conversely, any valid square at this slope gives $256$ points at $T=t$ from the independent signs and another $256$ at $T=-t$ by reflection. Thus
```math
\#C(\mathbf Q)=256+512m,\qquad m\in\mathbf Z_{\ge0},
```
where finiteness follows from Faltings. An upper bound **strictly below $768$** proves that this slope is excluded. In particular, certifying at most $767$ points in any $p$-adic superset of $C(\mathbf Q)$ suffices, even if some of its points have unknown rationality.

The additive relation among the coefficients is essential for such a bound. To see this, set $\delta(t)=4t(1-t^2)/(1+t^2)^2$ and take the four positive coefficients $\delta(1/n)$ for $n=6,7,8,9$, respectively. In decreasing order these are
```math
\frac{840}{1369},\quad \frac{336}{625},\quad
\frac{2016}{4225},\quad \frac{720}{1681}.
```
Use these and their negatives as the eight coefficients of another multiquadratic cover. The eight distinct simple zeros and infinity give the same degree $256$, genus $321$, sign changes and reflection symmetry. The identities $1\pm\delta(t)=((1-t^2\pm2t)/(1+t^2))^2$ give $256$ rational points above each of $T=0,1,-1$. Thus even within this larger family a universal bound of $767$ is false. The example cannot occur at a magic-square slope. Its largest positive coefficient is smaller than twice its smallest, since $2(720/1681)-840/1369=559320/2301289>0$. Any set of four magnitudes $`\{u,v,u+v,|v-u|\}`$ contains $`u+v\ge2\min\{u,v,|v-u|\}`$, and scaling preserves this inequality.

In particular the conjecture of uniform boundedness of rational points at fixed genus, which follows from Lang's conjecture by the work of Caporaso, Harris and Mazur, cannot supply the needed numerical threshold from the genus alone. The example forces any universal bound at genus $321$ over $\mathbf Q$ to be at least $768$. [Caporaso on the uniformity conjecture](https://www.mat.uniroma3.it/users/caporaso/2003RemarksTRAN.pdf#page=1)

## A depth-two criterion when the full Jacobian has high rank

For each subset $I\subset S$ of size at least three let $J_I$ be the Jacobian of the smooth quotient $y^2=\prod_{c\in I}(1+cT)$. Its pullback to $J$ has finite kernel. Distinct sign characters have disjoint rational tangent eigenspaces; their dimensions add to $321$, so the product of all these $J_I$ is $\mathbf Q$-isogenous to $J$. There are
```math
\binom83+\binom84+\binom85+\binom86+\binom87+\binom88=219
```
positive-dimensional factors. They admit many identifications over $\mathbf Q$ which hold at every admissible slope.

Use the nine grid labels $`G=\{-1,0,1\}^2`$ and let $\ell(i,j)=iu+jv$. Put $x=-1/T$. For an even-sized $I$, the quotient becomes $Y^2=\prod_{c\in I}(x-c)$ by multiplying its ordinate by $x^{|I|/2}$. For an odd-sized $I$, multiply by $x^{(|I|+1)/2}$ and include the extra root $0$. This gives exactly one curve
```math
Y^2=\prod_{h\in H}(x-\ell(h))
```
for each subset $H\subset G$ of size $d=4,6,8$. If $H'=\lambda H+w$ for $\lambda\in\mathbf Q^\times$ and $w\in\mathbf Q^2$, the curves for $H,H'$ are isomorphic by $(x,Y)\mapsto(\lambda x+\ell(w),\lambda^{d/2}Y)$. Even degree ensures the isomorphism is rational for either sign of $\lambda$.

For a group of $n$ isomorphic factors $A$, the product $A^n$ has at least $n(n+1)/2$ independent rational Néron–Severi classes. Each coordinate polarization gives one. On each distinct pair of coordinates take the pullback of
```math
m^*L-\mathrm{pr}_1^*L-\mathrm{pr}_2^*L,\qquad m(x,y)=x+y,
```
for a rational ample line bundle $L$ on $A$, in additive notation. Its restrictions to either coordinate axis vanish. Its restriction to the diagonal is $[2]^*L-2L=2L$ in $`\mathop{\mathrm{NS}}\nolimits(A)`$. Restricting first to each axis and then to each pair diagonal proves independence across the product. Pullback under a rational isogeny identifies the rational Néron–Severi spaces after tensoring with $\mathbf Q$.

The following counts group the label subsets up to the displayed rational translations and scalings. The column for $n$ counts equivalence classes of that size.

| $d$ | $n=1$ | $n=2$ | $n=4$ | $n=5$ | Independent classes |
|---:|---:|---:|---:|---:|---:|
| 4 | 5 | 38 | 10 | 1 | 234 |
| 6 | 4 | 40 | 0 | 0 | 124 |
| 8 | 1 | 4 | 0 | 0 | 13 |

To verify the enumeration, translate the lexicographically first point to zero and divide all coordinates by their common gcd. This normalizes translations and positive rational scalings. Taking the smaller of the two signed normal forms also identifies negative rational scalings.

~~~python
from collections import Counter
from itertools import combinations, product
from math import gcd

grid = tuple(product((-1, 0, 1), repeat=2))

def normal(points, sign):
    ordered = sorted((sign*x, sign*y) for x, y in points)
    u, v = ordered[0]
    offsets = [(x-u, y-v) for x, y in ordered]
    divisor = gcd(*(entry for pair in offsets for entry in pair))
    return tuple((x//divisor, y//divisor) for x, y in offsets)

for degree in (4, 6, 8):
    counts = Counter(min(normal(h, 1), normal(h, -1))
                     for h in combinations(grid, degree))
    print(degree, sorted(Counter(counts.values()).items()),
          sum(n*(n+1)//2 for n in counts.values()))
    if degree >= 6:
        symmetric = {h: n for h, n in counts.items()
                     if normal(h, 1) == normal(h, -1)}
        print("symmetric", sorted(Counter(symmetric.values()).items()))
~~~

This gives $\rho_{\mathbf Q}(J)\ge371$. There is a further contribution from the centrally symmetric subsets of size six or eight. After translating their rational midpoint to zero, their equations have the form $Y^2=F(X^2)$ with $F(z)=\prod_i(z-d_i^2)$, where all $d_i$ are nonzero and the $d_i^2$ are distinct. The two quotient maps $(X,Y)\mapsto(X^2,Y)$ and $(X,Y)\mapsto(X^2,XY)$ give the curves $Y^2=F(z)$ and $W^2=zF(z)$. Their genera are $1,1$ for six labels and $1,2$ for eight. Their pullbacks on differentials are independent since $X\mapsto-X$ acts on one quotient as the identity and on the other as the hyperelliptic involution. Their dimensions exhaust the original genus, giving a rational isogeny to the two Jacobians.

Consequently each centrally symmetric group of multiplicity $n$ supplies at least $2\binom{n+1}{2}$ classes in place of $\binom{n+1}{2}$. The symmetry check in the enumeration gives four groups of size one and two of size two among the sextics, and one group of size one among the octics. This adds $4+2\cdot3+1=11$, so **$\rho_{\mathbf Q}(J)\ge382$**.

Balakrishnan and Dogra's quadratic Chabauty lemma applies to this smooth projective curve over $\mathbf Q$ with its rational basepoint over $T=0$. At an odd prime of good reduction, their depth-two locus containing $C(\mathbf Q)$ is finite if $`r=\mathop{\mathrm{rank}}\nolimits J(\mathbf Q)\lt g+\rho_{\mathbf Q}(J)-1`$. Their Selmer locus imposes the Mordell–Weil condition at depth one. All the classes just counted are defined over $\mathbf Q$. Restriction to the curve takes values in the rank-one Néron–Severi group of $C$, corresponding to the single subtraction in the criterion. Thus **$r\le701$ suffices**, since $321+382-1=702$. The established lower bound of $312$ in the event of a square is compatible with this test. A slope-specific rank upper bound, local equations and a certified count of their common zeros are separate requirements. [Balakrishnan and Dogra, *Quadratic Chabauty and rational points I*, Definition 2.2 and Lemma 3.2](https://arxiv.org/pdf/1601.00388#page=12)

## Higher levels, finite descent and known rational points

Ellenberg and Hast give an unconditional nonabelian Chabauty proof of finiteness for solvable covers of the line, using auxiliary étale covers and twists. These slope curves have deck group $(\mathbf Z/2)^8$. Zehavi's November 2026 preprint asserts a dimension inequality directly for every smooth projective geometrically connected curve over $`\mathbf Q`$ of genus at least two with a rational basepoint, for every good odd prime and all sufficiently large levels. Granting the announcement therefore gives a finite Chabauty–Kim locus at each fixed slope. Its threshold may depend on the curve and prime. Neither statement bounds the resulting cardinality below $768$. [Ellenberg and Hast, *Rational points on solvable curves over $`\mathbf Q`$ via non-abelian Chabauty*](https://arxiv.org/abs/1706.00525) · [Zehavi, Corollary 1.5](https://arxiv.org/pdf/2611.18218#page=5)

The stronger exactness conjecture of Balakrishnan, Dan-Cohen, Kim and Wewers predicts that the refined local set equals the global integral points at sufficiently large depth. For the proper regular model those integral points are precisely $C(\mathbf Q)$. Equality alone leaves the size of the set to be determined. The analogous issue for Grothendieck's section conjecture is that each point of $B$ already gives a section. A proof via that formulation would have to classify the other possible sections on this family. [Balakrishnan, Dan-Cohen, Kim and Wewers, Conjecture 3.1](https://arxiv.org/pdf/1209.0640)

Stoll's finite abelian descent conjecture predicts that the adelic points surviving all such descents, with connected components used at infinity, equal the diagonal rational points on each of these higher-genus curves. In particular a finite collection of clopen local conditions containing no rational point would be excluded at some finite descent level. Poonen's conjecture on the Scharaschkin sieve for an empty projective curve assumes $C(\mathbf Q)=\varnothing$, whereas $B$ is always present here. The complement $T\ne0$ cannot itself be captured by a clopen condition excluding $B$ at a fixed prime because $T$ is a local parameter at each smooth point of $B$. Nonzero local $T$ approach it arbitrarily closely. One possible fixed-slope certificate is to isolate the points of $B$ within their residue disks by $p$-adic equations, then exclude surplus candidate disks using the Mordell–Weil sieve. The same certificate, or a different uniform argument, would be needed across the slopes to prove global nonexistence. [Stoll, Conjecture 9.1 and its clopen reformulation](https://www.mathe2.uni-bayreuth.de/stoll/papers/covers-revised.pdf#page=39) · [Poonen, Conjecture 5.1](https://math.mit.edu/~poonen/papers/heuristic.pdf)

On the [symmetric genus-two quotient](two-adic-scale.md) one can carry out the local isolation explicitly. A rank-one Jacobian and a rational point on the wrong part of the $2$-adic disk exclude the two slopes worked out there.
