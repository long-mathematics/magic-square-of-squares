# Linear witnesses and changes of coordinate on the genus-three quotients

Write $s=v/u$ and $`G=\{-1,0,1\}^2`$. For each omitted label $d\in G$ the other eight labels $`H=G\setminus\{d\}`$ give one genus-three quotient of the fixed-slope curve. In the reciprocal coordinate $x=-1/(uT)$ its equation is

$$
Y^2=\prod_{(i,j)\in H}(x-i-js).
$$

Three restrictions on generating additional points for the local calculation hold over the generic slope, even after extending the constant field to $\overline{\mathbf Q}$.

1. For $d\ne(0,0)$, every point whose finite $x$ is a polynomial of degree at most one in $s$ is a branch point. This includes constant polynomials. For $d=(0,0)$ the only additional such abscissa is $x=0$.
2. The only generic Möbius maps between these eight-element branch sets are the identity on each set and $x\mapsto-x$ from the set omitting $d$ to the set omitting $-d$. The same list holds at **every admissible rational slope with $v>192$**. Up to changing the sign of $Y$, these account for every isomorphism between the corresponding genus-three curves, since the hyperelliptic map is intrinsic.
3. No additional point of any quotient has $x=(a s^2+b s+c)/(e s+f)$, including formulas with a finite pole. After cancellation such a point would have to be one of the linear sections in the first assertion.

## The linear sections

Put $x=a+bs$. In homogeneous slope coordinates the eight factors are $(a-i)u+(b-j)v$. If $p=(a,b)$ belongs to $H$, a factor vanishes identically and $Y=0$. Otherwise the product is a nonzero square up to a constant exactly when its eight linear factors have even multiplicities on the projective slope line. Geometrically this says that every line from $p$ through a label in $H$ must contain an even number of labels of $H$. Factors constant in the affine $s$ coordinate are counted at slope infinity. Multiplication of the product by a nonzero constant cannot repair an odd multiplicity.

An admissible $p$ must lie on two distinct chords of the grid because the eight labels are not collinear. Thus it suffices to check the intersections of nonparallel chords. The enumeration below gives no off-support intersection for the eight noncentral omissions. For the central omission it gives only the origin. There the four opposite pairs make the product the square of $s(1-s)(1+s)$ up to sign of the chosen root. This point has $T=\infty$. In the noncentral omissions $x=0$ is already a branch point because the origin belongs to $H$. The two points at $x=\infty$ on each monic octic have $T=0$. None of these cases gives a finite nonzero, unbranched linear-section witness. The calculation allows every nonzero constant numerator in a reciprocal-linear formula for $T$ by absorbing it into $a,b$.

## Conic sections

Use coordinates $[X:U:V]$, with $s=V/U$, $x=X/U$, and pencil center $P=[1:0:0]$. The eight branch lines have equations $X-iU-jV=0$ for $(i,j)\in H$. A graph of the form in the third assertion closes to a conic through $P$ or reduces to a line. A geometrically integral conic is smooth and projects with degree one to the slope line. For its lift to the double plane, the sum of its intersection divisors with the eight lines must have even multiplicity at each point.

Suppose $k$ of the branch lines are tangent to such a conic. The other $8-k$ lines each have two simple contacts. Every point supporting a simple contact must support an even number of simple contacts, since tangent contacts contribute multiplicity two. At most three branch lines pass through any point, hence every such point supports exactly two simple contacts. This gives exactly $8-k$ distinct arrangement crossings on the conic. If $k\le4$, the conic is determined by $P$ and any four of those crossings. These are five distinct points on a smooth conic, so uniqueness follows by Bézout. If $k\ge5$, its smooth dual conic is determined by the five points corresponding to any five of its tangent lines. This proves completeness of a finite enumeration.

Write the quadratic equation through $P$ as $2X(pU+qV)+rU^2+2s_0UV+tV^2=0$. Solving for $X$ and substituting into a branch line gives, after clearing the common denominator, a polynomial in the slope with coefficients

$$
(t+2qj,\quad 2(s_0+pj+qi),\quad r+2pi)
$$

up to an overall sign. The product of the eight denominators is a square. The verifier factors these quadratics over $\mathbf Q$ and tests multiplicities of the nonconstant factors. Each candidate has some odd multiplicity, which persists over $\overline{\mathbf Q}$ by separability. Although the conics were sought over $\overline{\mathbf Q}$, the uniqueness from five rational points or five rational tangent lines makes each candidate rationally defined.

| Omitted label | Distinct crossings | Distinct smooth candidate conics through $P$ | Candidates with even branch divisor |
|---|---:|---:|---:|
| Center | 20 | 1,160 | 0 |
| Each edge midpoint | 16 | 373 | 0 |
| Each corner | 18 | 654 | 0 |

The [exact conic verifier](../code/check_octic_conics.py) reproduces all nine counts with standard Python. The assertions concern points parametrized over the generic slope. A special slope can admit additional points, and generic sections of higher plane degree remain possible.

## The Möbius maps

Three distinct source labels and their ordered images determine a unique Möbius transformation. If it matches all eight labels generically, the associated cross-ratio identities hold at $u:v=17:43$, where all nine labels are distinct. Specialization keeps the ordered triples distinct, so it cannot identify two transformations with different label permutations. At this one slope the exact cross-ratio check finds precisely the identity and reflection permutations in the statement. Both lift to the generic curves over $\mathbf Q$, since $x\mapsto-x$ changes eight factors by sign.

To bound the exceptional specializations, take any two ordered quadruples of distinct grid labels. Every pair difference is $a+bs$ with integer coefficients $|a|,|b|\le2$. Equality of the cross-ratios at an admissible slope gives a polynomial $P(s)$ obtained by subtracting two products of four such differences. Its coefficient of $s^k$ has absolute value at most $2\cdot 2^4\binom4k\le192$. If $P$ is nonzero, divide out its largest power of $s$. The rational-root theorem applied at $s=v/u$ shows that $v$ divides its nonzero constant coefficient, hence $v\le192$. It follows that at every slope with $v>192$, every equality of these cross-ratios already holds generically. Applying this to the defining triples and each remaining branch label proves the stated result. Consequently there are no extra genus-three isomorphisms to match scale candidates anywhere beyond the [previously excluded range](uniform-rank.md). This argument concerns isomorphisms of curves. Their Jacobians could have correspondences giving additional isogenies.

The following standard Python calculation verifies both enumerations.

~~~python
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product

grid = tuple(product((-1, 0, 1), repeat=2))

def chord(p, q):
    x, y = p
    a, b = q
    return y-b, a-x, x*b-a*y

chords = {chord(p, q) for p, q in combinations(grid, 2)}
centers = set()
for (a, b, c), (l, m, n) in combinations(chords, 2):
    det = a*m-b*l
    if det:
        centers.add((F(b*n-c*m, det), F(c*l-a*n, det)))

def paired(p, labels):
    x, y = p
    directions = Counter(None if x == a else (y-b)/(x-a) for a, b in labels)
    return all(count % 2 == 0 for count in directions.values())

def cross(a, b, c, d):
    return F((a-c)*(b-d), (a-d)*(b-c))

def matches(source, target):
    triple = source[:3]
    wanted = {cross(*triple, d) for d in source[3:]}
    for images in permutations(target, 3):
        if {cross(*images, d) for d in target if d not in images} == wanted:
            yield images

sets = {}
for d in grid:
    labels = set(grid) - {d}
    hits = {p for p in centers-labels if paired(p, labels)}
    assert hits == ({(0, 0)} if d == (0, 0) else set())
    sets[d] = sorted(17*i+43*j for i, j in labels)

for d, source in sets.items():
    for e, target in sets.items():
        expected = set()
        if e == d:
            expected.add(tuple(source[:3]))
        if e == (-d[0], -d[1]):
            expected.add(tuple(-x for x in source[:3]))
        assert set(matches(source, target)) == expected
~~~
