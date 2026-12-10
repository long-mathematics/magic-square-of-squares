# The curves cut out by a Gaussian valuation relation

**Research note · 8 December 2026.** A single integral relation on the four valuation columns cuts out curves of explicitly bounded degree. For a relation on two columns we prove finiteness for each fixed ratio directly, without the recent classification of low-genus curves. We also exclude two ratios outright by elliptic quotients. These arguments were developed with AI and have not been independently refereed. No priority claim is made.

| Relation on valuation columns, up to signs | Result |
|---|---|
| Any fixed two-column ratio | Finitely many primitive squares |
| Ratio $2:1$ between the two corner columns | None |
| Ratio $3:1$ between the two edge columns | None |
| Arbitrary primitive relation | Finitely many squares per direction with at most finitely many exceptional directions, using the [rank bound](valuation-rank.md) |
| Arbitrary fixed relation assuming [Carlson's classification](../audits/carlson-curves.md) | Finitely many squares in that direction |

The separate [character note](rank-three-characters.md) addresses three- and four-column patterns. All finiteness statements here count primitive squares, equivalently rational squares up to common square scaling. Neither the number of primes in the center nor their exponents are restricted.

## 1. The character and its pole divisor

Use projective root coordinates $e,x_j,y_j$ with $x_j^2=e^2+D_j$, $y_j^2=e^2-D_j$, and $(D_1,D_2,D_3,D_4)=(a,b,a+b,a-b)$. The first two labels are corners, the last two edges. On $e\ne0$ put
```math
z_j=\frac{x_j+y_j+i(x_j-y_j)}{2e},\qquad
F_h=\prod_{j=1}^4 z_j^{h_j},\quad h\in\mathbf Z^4\setminus\{0\}.
```
These are units over $K=\mathbf Q(i)$ since conjugating the coefficients sends $z_j$ to its inverse. The normalized offset $D_j/e^2$ is the imaginary part of $z_j^2$ at rational points. By Gaussian unique factorization, a rational point has $Nh=0$ for the [valuation matrix](valuation-rank.md) exactly when $F_h\in\mu_4$. Sign choices for roots may change column signs. We keep the chosen signs when specifying a direction.

Let $Y$ be the smooth resolution, and $H$ the pullback of a hyperplane in the space of roots. Over the geometric generic point of $e=0$ each pair has $y_j=\pm i x_j$. The sixteen sign choices give sixteen irreducible curves $R_\epsilon$. For each choice the remaining four roots are square roots of the four distinct linear forms $a,b,a+b,a-b$ on the projective line. Independence of the three ratios modulo squares follows from the distinct simple zeros. This gives a connected cover of degree eight. Since its map to the line uses quadratic forms, $H\cdot R_\epsilon=4$. These are the genus-one components counted in the [surface audit](../audits/varilly-alvarado.md#5-which-of-the-surveys-sections-actually-have-low-genus).

At the generic point of each component $e$ is a local parameter in a projective chart, since the central square is the sole vanishing cell form there. The two conjugate numerators, including the factors $1/2$, have product $e^2$. Exactly one is nonzero modulo $e$, so their orders are zero and two. Index the components by $`\epsilon_j=\mathop{\mathrm{ord}}\nolimits_{R_\epsilon} z_j\in\{1,-1\}`$. Thus
```math
\mathop{\mathrm{ord}}\nolimits_{R_\epsilon} F_h=\epsilon\cdot h.
```
This also proves that $F_h$ is nonconstant, since the sign rows span four-space.

For completeness, at a node on $e=0$ precisely one other pair $j$ vanishes. The three vanishing coordinates satisfy $x_j^2+y_j^2=2e^2$ locally, with the remaining roots étale locally determined. In the blowup of this quadric cone, $e$ and each nonzero linear form in the three coordinates have generic exceptional order one. Thus $z_j$ has exceptional order zero and the other three orders are signs. This matches the possibility of one exceptional coordinate in a valuation row. Exceptional curves have $H$-degree zero.

For every $\eta\in\mu_4$ the zero divisor of $F_h-\eta$ is linearly equivalent to its pole divisor, which coincides with that of $F_h$. Its exact $H$-degree, **including any boundary components and multiplicities**, is
```math
4\sum_\epsilon\max(0,-\epsilon\cdot h)
=2\sum_\epsilon|\epsilon\cdot h|
\le32\|h\|_2.
```
The last inequality follows from Cauchy–Schwarz and $`\sum_\epsilon(\epsilon\cdot h)^2=16\|h\|_2^2`$. Components meeting the open set may have smaller total degree. A bound on degree alone supplies no effective height bound.

## 2. A uniform statement about exceptions

Take primitive $h$ up to overall sign. If its four fibers contain infinitely many valid rational points, one geometric irreducible component contains infinitely many. Normalize over a finite extension defining that component. Its geometric genus is at most one by [Faltings' theorem](https://doi.org/10.1007/BF01388432), since the singular points are finite in number.

[Bruin, Thomas and Várilly-Alvarado, Theorem 1.5](https://arxiv.org/pdf/1912.08908v3#page=7) give only finitely many such curves on the whole surface. A curve meeting the valid rational locus cannot lie in fibers for two independent directions. At a valid rational point on it the matrix would have rank at most two, contradicting the [rank-three lower bound](valuation-rank.md). Therefore only finitely many primitive directions can have infinitely many solutions. This does not identify the exceptional directions or bound their coefficients.

If [Carlson's Theorem 1.1](https://aixiv.online/pdf/2612.02329#page=2) holds, every curve of genus at most one is disjoint from the valid locus. In that case there are no exceptional directions. Even then, the union over infinitely many directions need not be finite. For example, the argument would imply that any infinite sequence of distinct rank-three solutions eventually leaves every bounded range of primitive relation coefficients.

## 3. An unconditional genus bound for every two-column ratio

Suppose two columns are proportional. Neither vanishes and they cannot be equal up to sign, since those cases give a zero offset or repeated absolute offsets. Write them up to signs as $nV,mV$ with integral $V$ and coprime $n>m\ge1$. This is possible by Bézout's identity. Unique factorization writes the corresponding two $z$'s as powers $t^n,t^m$ up to inversion and fourth roots of unity, where $t\in K$ has norm one. Specifically take $t=\prod_p(\pi_p/\bar\pi_p)^{V_p}$.

Write $q=t^2$ and $s_r(q)=(q^r-q^{-r})/(2i)$. The two normalized offsets are $\pm s_n(q),\pm s_m(q)$. One remaining offset, up to sign, is
```math
f(q)=\lambda(s_n(q)+\delta s_m(q)),\qquad
\delta=\pm1,\qquad
\lambda=\begin{cases}1/2&\text{both given labels are edges},\\ 1&\text{otherwise}.\end{cases}
```
For two corners take an edge. For one corner and one edge take the other corner, which is a signed sum of the given two. For two edges take a corner. Multiplying the two root equations for this remaining pair shows that
```math
Y^2=1-f(t^2)^2
```
must have a point over $K$. We show the smooth projective model of this double cover of the $t$-line has genus at least three for **both** signs.

**Case $\lambda=1$.** On $q=\exp(i\theta)$ we have $s_r=\sin(r\theta)$. Among the $n$ maxima of $\sin(n\theta)$ there is one where $\delta\sin(m\theta)>0$. The values of the latter sum to zero by coprimality and cannot all vanish, since the corresponding $n$ unit vectors are distinct and for $n=2,m=1$ they are $\pm i$. At that maximum $f>1$, while at either neighboring minimum $f\le0$. There are therefore at least two distinct odd-multiplicity zeros of $f-1$. Inversion of $q$ gives two more for $f+1$.

**Case $\lambda=1/2$.** A multiple root of $f-1$ has $X=s_n(q)$, $Z=\delta s_m(q)$ with
```math
X+Z=2,\qquad n^2(1-X^2)=m^2(1-Z^2).
```
The second equation follows by squaring the logarithmic derivative equation. Either $X=Z=1$ or $X=-(n^2+3m^2)/(n^2-m^2)<-1$, $Z=2-X>|X|$. The latter is impossible. For $|q|=1$ both absolute values are at most one. Otherwise reality of $s_r(q)$ forces $q^r$ to be purely imaginary, giving $|s_r(q)|=\cosh(r\log|q|)$, strictly increasing in $r>0$.

At $X=Z=1$ the two powers $q^n=i$ and $q^m=\delta i$ determine at most one $q$. The second angular derivative of $f$ there is $-(n^2+m^2)/2$, so the multiplicity is two. Clearing the pole at zero gives a polynomial of degree $2n$ with nonzero constant term. Hence at least $2n-2$ roots are simple, and inversion gives the same bound for $f+1$.

In both cases there are at least four distinct odd zeros in $q\ne0$. Each gives two distinct odd zeros after $q=t^2$. Riemann–Hurwitz yields genus at least three, and at least $4n-5$ in the edge case. Faltings now gives only finitely many possible $t$ for each ratio. The two labeled offsets determine the full array up to finitely many sign choices. No low-genus classification of the surface was used.

## 4. Two small ratios with no solutions

In each calculation put $`x=\mathop{\mathrm{Re}}\nolimits(q)`$, $`y=\mathop{\mathrm{Im}}\nolimits(q)`$ and $r=x^2$, so $x,y$ are rational and $x^2+y^2=1$.

**Two corners in ratio $2:1$ at the level of valuations.** The two corner offsets are $2xy,y$ up to signs. The edges therefore require both $1-y^2(2x\pm1)^2$ to be squares. Multiplying gives
```math
V^2=16r^4-40r^3+41r^2-16r.
```
Neither $r=0$ nor $r=1$ gives a valid square. For $r\ne0$ put $X=-16/r$, $Y=-16V/r^2$. This gives
```math
E_{58}:\qquad Y^2=X^3+41X^2+640X+4096.
```
Its only affine rational points are $(0,\pm64)$ and $(-16,\pm16)$, forcing $r=1$ whenever defined.

**Two edges in ratio $3:1$ at the level of valuations.** One of the corners has absolute offset $|\sin(3\theta)+\sin\theta|/2=|2yr|$, regardless of the choices of signs, since both the sum and difference occur. Thus $V^2=1-4(1-r)r^2$. Taking $X=r$, $Y=(V-1)/2$ gives
```math
E_{11}:\qquad Y^2+Y=X^3-X^2.
```
Its four affine rational points have $`X\in\{0,1\}`$ and $`Y\in\{0,-1\}`$. Both possible values of $r$ force a zero offset.

### Rank and torsion certificates

Here is a proof without a numerical rank estimate. For $E_{58}$ put $X=4u-12$, $Y=8v+4u+4$ to get $v^2+uv+v=u^3+u^2+5u+9$. Its discriminant is $-2^{10}\cdot29$ and $c_4=-239$. The displayed model for $E_{11}$ has discriminant $-11$ and $c_4=16$. Both models are semistable and minimal, since $c_4$ is a unit at every bad prime. Counting the singular cubics including infinity gives $`a_p=p+1-\#E(\mathbf F_p)`$ equal to $1,-1$ at $2,29$ for the first model and $1$ at 11 for the second. The conductors are 58 and 11. The sign in each functional equation is $-\prod_{p\mid N}(-a_p)=+1$.

For a semistable modular elliptic curve of sign $+1$, splitting the Mellin integral at the Fricke fixed point gives [Cremona's central-value formula, §2.13](https://wstein.org/edu/Fall2003/252/references/cremona-algs/Cremona-Algorithms_for_modular_elliptic_curves.pdf#page=44)
```math
L(E,1)=2\sum_{j\ge1}a_j q_0^j/j,\qquad q_0=\exp(-2\pi/\sqrt N).
```
By the Hasse bound and the Euler factors, $|a_j|\le d(j)\sqrt j\le2j$, where $d$ counts divisors. At 58, $q_0<1/2$ and $a_2=1$, so the absolute tail starting at three inside the sum is at most $2q_0^3/(1-q_0)<q_0$. At 11, $q_0<1/4$ and the tail starting at two is at most $2q_0^2/(1-q_0)<q_0$. Both central values are positive. By semistable modularity and the [rank-zero theorem of Kolyvagin](https://wstein.org/edu/Fall2003/252/references/rubin-kolyvagin/), both Mordell–Weil ranks vanish.

For each curve the good reductions at 3 and 5 both have five points. Prime-to-residue-characteristic torsion injects under good reduction, so rational torsion has order at most five. The four affine points listed for each model and the point at infinity attain that bound. The [exact check script](../code/check_rank_geometry.py) verifies the equations, discriminants, bad-prime counts and torsion bounds. It does not implement the modularity, Kolyvagin or Faltings theorems.

These two exclusions concern proportional valuation columns, not a numerical ratio of the offsets. The general fixed-ratio finiteness theorem is ineffective and gives no uniform exclusion as $m,n$ vary.
