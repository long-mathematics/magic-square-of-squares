# A 3-adic obstruction from the diagonal difference

Let $0<u<v$ be coprime and $v\ne2u$. Write $`L=\{u,v,u+v,v-u\}`$, and put
```math
f(T)=\prod_{c\in L}(1-c^2T^2),\qquad H:\ W^2=Z\prod_{c\in L}(1-c^2Z).
```
A magic square of this slope gives a positive rational scale $t$ for which all eight $1\pm ct$ are squares. Taking their product gives a point on the genus-two curve $H$ with $Z=t^2$. The following all-height exclusion uses the rank of $`J=\mathop{\mathrm{Jac}}\nolimits(H)`$.

**Theorem.** If $3\nmid(v-u)$ and $2(4u-v)(4v-u)$ is a nonzero rational square, a magic square on this slope would force $`\mathop{\mathrm{rank}}\nolimits J(\mathbf Q)\ge2`$. On 112 slopes in the parameter range below, a split descent certifies rank exactly one and hence excludes the slope. In the notation of the [fixed-slope count](nonabelian-slope-descent.md), each of those curves has precisely 256 rational points.

## Why all rational scales lie in one 3-adic disk

Clear root denominators and remove the common factor to get primitive integer roots. If the center root were divisible by $3$, the two opposite squares in every pair would sum to zero modulo $3$. Since the square residues are $0,1$, both would be divisible by $3$, contradicting primitivity. Thus the center square is $1\bmod3$ and every opposite pair sums to $2\bmod3$. All entries are therefore $1\bmod3$. The two integral steps $hu,hv$ are divisible by $3$ and coprimality gives $3\mid h$. Division by the center square gives $t\in3\mathbf Z_3$ for every genuine solution.

At a rational scale in this disk consider the curve $D:y^2=f(T)$ with the branch $y(0)=1$. The map $(T,y)\mapsto(Z,W)=(T^2,Ty)$ takes $(0,1)$ to $P_0=(0,0)\in H(\mathbf Q)$. The model of $D$ is smooth at $(0,1)$ modulo $3$ because $2y$ is a unit, including when other points of the special fiber are singular. Its completed local neighborhood maps to the formal group of $J$ under the map to $H$ followed by the Abel–Jacobi map based at $P_0$. Use the Néron mapping property on the smooth locus. Formal integration there gives the Jacobian logarithm as in the [local argument for slope curves](slope-jacobian.md#two-independent-logarithms-on-the-hyperelliptic-quotients).

The branch expansion $1/y(T)=\sum_{n\ge0}e_nT^{2n}$ has integral $3$-adic coefficients, since each binomial expansion of $(1-c^2T^2)^{-1/2}$ has only powers of two in its denominators. Put $z=t^2/9\in\mathbf Z_3$ and define
```math
U(z)=\sum_{n\ge0}\frac{9^n e_n}{2n+1}z^n,
\qquad V(z)=\sum_{n\ge0}\frac{3\cdot9^n e_n}{2n+3}z^n.
```
Both have constant one and every positive-degree coefficient is divisible by $3$. Indeed $v_3(2n+1)\le n$ and $v_3(2n+3)\le n+1$ for $n\ge1$. The valuations of the two coefficients are at least $n$, so they tend to infinity. The series thus converge on the whole closed unit disk. Their quotient $V/U$ is again convergent there with constant one and positive-degree coefficients divisible by $3$, by the convergent geometric series for $1/U$. It follows that $\Psi(z)=zV(z)/U(z)$ is an isometry of its domain onto its image. For $z_1\ne z_2$ the divided difference of $z^k$ is integral at $z_1,z_2\in\mathbf Z_3$, so the divided difference of $\Psi$ is $1\bmod3$.

The two regular differentials $dZ/W$ and $`Z\,dZ/W`$ pull back to $`2\,dT/y`$ and $`2T^2\,dT/y`$. Their integrals from $(0,1)$ at $T=t$ are $2tU(z)$ and $2t^3V(z)/3$. The first is nonzero whenever $t\ne0$. At any rational point of $H$ with $Z=t^2\ne0$, $t\in3\mathbf Z_3$, a choice of sign of $W$ realizes the branch just used. In particular its class relative to $P_0$ has infinite order, even if its chosen $3$-adic square root $t$ is irrational. If the rank is at most one, choose a nonzero annihilating differential $(\alpha+\gamma Z)dZ/W$. The presence of such a point forces both coefficients to be nonzero and
```math
-\frac{\alpha}{3\gamma}=\Psi(z).
```
Thus all such rational points have the same $Z$. The argument needs neither good reduction of the full curve at $3$ nor a conjecture about Chabauty–Kim loci.

## A known point with an incompatible scale

Set $t_0=3/(v-u)$. Multiplying the four factors and using the additive relations among the offsets gives
```math
f(t_0)=\left(\frac{4(v+2u)(u+2v)}{(v-u)^3}\right)^2\,2(4u-v)(4v-u).
```
Under the theorem's hypotheses this is a nonzero rational square and $v_3(t_0)=1$. The point $(t_0^2,t_0\sqrt{f(t_0)})$ on $H$ has nonzero logarithm. If the rank is one, the isometry forces the positive scale of any square to equal $t_0$. But $1-(v-u)t_0=-2$. This proves the theorem.

Write $r=m/n$ in positive lowest terms. The conic family
```math
\frac vu=\frac{4n^2+2m^2}{n^2+8m^2},\qquad 2m^2\lt n^2,\qquad 3\nmid mn
```
satisfies the hypotheses. Indeed $(4u-v)/(4v-u)=2(m/n)^2$. The two unreduced numerator and denominator are multiples of $3$, and their difference $3(n^2-2m^2)$ has valuation one. After reduction $3\nmid(v-u)$. The fraction is strictly decreasing as a function of positive $r$ and has value in $(1,4)$. Equality to two would require $n^2=7m^2$. If $n$ is odd the denominator is odd and the numerator even. If $n$ is even then $m$ is odd, the numerator has $2$-adic valuation one and the denominator is divisible by four. Thus the reduced $u,v$ always have opposite parity. This family is disjoint from the [odd-slope family at 2](two-adic-scale.md#an-infinite-family-of-slopes-and-two-rank-one-exclusions). Taking $m=1$ and arbitrarily large $n$ prime to $3$ gives infinitely many slopes where the rank obstruction applies. The number of rank-one specializations across the entire family is undetermined.

## Rank on the full slope Jacobian

On this conic, a solution would give two linearly independent logarithms on $J$ at $3$. In fact the two points with coordinates $t_0^2$ and $t^2$ have nonzero first logarithm coordinate, and the ratios of their second to first coordinates are $3\Psi(t_0^2/9)$ and $3\Psi(t^2/9)$. These differ by the isometry, since $t_0$ gives a negative entry while $t$ gives positive entries.

The symmetric genus-three quotient $D$ also maps to the genus-one curve $E:y^2=\prod_{c\in L}(1-c^2 Z)$ by $(T,y)\mapsto(T^2,y)$. Its Jacobian and $J$ together account for $`\mathop{\mathrm{Jac}}\nolimits(D)`$ up to rational isogeny. The pullbacks of their regular differentials are proportional to $`T\,dT/y`$ on the first factor and $`dT/y,T^2\,dT/y`$ on the second. A magic square gives a nontorsion difference from $(0,1)$ on $E$. Indeed, on $Z=t^2\in9\mathbf Z_3$ the integral of $dZ/y$ is $Z\sum_{n\ge0}e_n Z^n/(n+1)$, which is $Z$ times a $3$-adic unit. Thus the genus-three character for the entire set of eight offsets would contribute rank at least three. Adding the [rank bounds for the other independent characters](slope-jacobian.md#independent-characters-and-the-rank-bound) raises the necessary rational rank of the genus-321 Jacobian from $312$ to **$313$** throughout this conic family.

## Exact rank checks

For instance $m/n=1/23$ gives $u:v=179:706$ and $2(4u-v)(4v-u)=230^2$. In the monic model $Y^2=X\prod_{c\in L}(X-c^2)$, obtained by $X=1/Z$, $Y=W/Z^3$, split descent gives 60 binary generators and 55 independent constraints. Subtracting the four rational two-torsion dimensions gives rank at most one. The displayed rational point proves equality. The following calculation runs from the repository root with standard Python and the existing [split-descent verifier](../code/check_slope_descent.py). Every selected specialization completes its local basis checks.

~~~python
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
import sys

sys.path.insert(0, 'code')
from check_slope_descent import rank_bound_for_roots

upper_bounds = Counter()
excluded = []
for n in range(1, 101):
    for m in range(1, n):
        if 2*m*m >= n*n or gcd(m, n) != 1 or m*n % 3 == 0:
            continue
        ratio = Fraction(4*n*n + 2*m*m, n*n + 8*m*m)
        u, v = ratio.denominator, ratio.numerator
        offsets = (u, v, u+v, v-u)
        radical = 2*(4*u-v)*(4*v-u)
        t0 = Fraction(3, v-u)
        assert (v-u) % 3 and v != 2*u and isqrt(radical)**2 == radical > 0
        y0 = Fraction(4*(v+2*u)*(u+2*v)*isqrt(radical), (v-u)**3)
        assert y0*y0 == prod(1 - c*c*t0*t0 for c in offsets)
        roots = sorted([0] + [c*c for c in offsets])
        _, _, upper = rank_bound_for_roots(roots)
        upper_bounds[upper] += 1
        if upper == 1:
            excluded.append((u, v))

assert sorted(upper_bounds.items()) == [
    (1, 112), (2, 304), (3, 338), (4, 166), (5, 78), (6, 45),
    (7, 14), (8, 6), (9, 2), (10, 3), (11, 1),
]
assert len(set(excluded)) == 112
assert sum(v > 317 for u, v in excluded) == 109
assert max(excluded, key=lambda pair: pair[1]) == (13387, 15108)
~~~

These 112 calculations give exclusions with no restriction on the center. The remaining 957 rank upper bounds leave the corresponding slopes undecided by this certificate.

## Scope of the inverse-linear witness construction

There is a finite check of how far this particular construction can reach. Consider a scale $t_0=1/(Au+Bv)$ with fixed rational $A,B$, viewed as a rational function of the slope. Multiplying $f(t_0)$ by $(Au+Bv)^8$ gives a product of eight homogeneous linear forms in $u,v$. Their coefficient vectors are the differences between the eight noncentral grid labels and a common center $q$ (the sign of the center is immaterial on this centrally symmetric grid). Discard a center equal to a grid label, which would give $f(t_0)=0$, and the origin, where the proposed scale is undefined. After removing square factors, a direction from $q$ contributes precisely when the corresponding line contains an odd number of the eight labels.

For at most two directions to survive, $q$ must be an intersection of two distinct lines through pairs of labels. Indeed a single line contains at most three labels, leaving at least five singleton directions if no other line contains a pair. Enumerating the intersections leaves just the scales
```math
\pm2/u,\quad\pm2/v,\quad\pm3/(u+v),\quad\pm3/(v-u).
```
For the ordering $0<u<v$ the cases $2/v$ and $3/(u+v)$ give negative products whenever the grid labels are distinct. For the former, swap $u,v$ in the [axis identity](two-adic-scale.md#an-infinite-family-of-slopes-and-two-rank-one-exclusions); for the latter, replace $u$ by $-u$ in the diagonal identity above. The two remaining cases each have exactly two odd directions. In particular no inverse-linear choice gives a nonzero square identically in the slope. The following homogeneous-coordinate enumeration verifies completeness.

~~~python
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd

def cross(p, q):
    a, b, c = p
    d, e, f = q
    return b*f-c*e, c*d-a*f, a*e-b*d

def normalize(p):
    h = gcd(*p)
    if next(x for x in p if x) < 0:
        h = -h
    return tuple(x//h for x in p)

labels = {normalize((a,b,1)) for a,b in product((-1,0,1), repeat=2) if a or b}
lines = {normalize(cross(p,q)) for p,q in combinations(labels,2)}
centers = {normalize(cross(l,m)) for l,m in combinations(lines,2)} - labels
found = set()
for q in centers:
    if q[2] == 0 or q == (0,0,1):
        continue
    sizes = Counter(normalize(cross(q,p)) for p in labels)
    if sum(size % 2 for size in sizes.values()) <= 2:
        assert sum(size % 2 for size in sizes.values()) == 2
        found.add((Fraction(q[0],q[2]), Fraction(q[1],q[2])))
half, third = Fraction(1,2), Fraction(1,3)
assert found == ({(x,0) for x in (-half,half)} | {(0,x) for x in (-half,half)}
                 | set(product((-third,third),repeat=2)))
~~~
