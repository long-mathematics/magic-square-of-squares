# Generic ranks of the 126 elliptic quotients

**9 December 2026.** Among the 126 elliptic quotients of the [slope Jacobian](slope-jacobian.md), **22 have generic geometric rank zero, 76 have rank one and 28 have rank two**. Here the field is $\overline{\mathbf Q}(s)$, with $s$ the variable slope. The 22 rank-zero families correspond exactly to parallelograms in the coefficient grid. Every family's $j$-invariant varies with $s$.

These calculations identify families with no nontorsion section even after extending the field of constants. At a particular rational slope, a family of generic rank zero can acquire nontorsion points. An obstruction at that slope needs a rank bound on the specialized curve, as in the [arithmetic slope tests](slope-ranks.md).

## The elliptic surface

Let $`M=\{-1,0,1\}^2`$. For each four-element subset $`B=\{p_1,p_2,p_3,p_4\}`$ of $M$, put $a_i=p_i\cdot(u,v)$ on the slope line $(u:v)$. On the chart $u=1$ write $s=v/u$. A degree-three or degree-four hyperelliptic quotient in the $T$-coordinate has branch labels $B$. In the cubic case include the zero label. Substituting $z=1/T$ and multiplying its ordinate by $z^2$ gives the monic quartic $w^2=\prod_i(z+a_i)$. Reflecting $z$ if necessary lets us write the quartic as $w^2=\prod_i(z-a_i)$.

This quartic has a rational branch point. Put $d_i=a_1-a_i$ for $2\le i\le4$, $D=d_2d_3d_4$, $X=D/(z-a_1)$ and $Y=Dw/(z-a_1)^2$. Its elliptic model is
```math
Y^2=\prod_{i=2}^4(X+D/d_i).
```
Translating one cubic root to zero puts it in the form $Y^2=X(X-A)(X-B')$. The three differences $A,B',A-B'$ are, up to signs and permutation, the three products $(a_i-a_j)(a_k-a_l)$ associated to the three pairings of the four labels. In particular each is homogeneous of degree two in $(u,v)$. This gives a global Weierstrass equation with fundamental line bundle $\mathcal O_{\mathbf P^1}(1)$. The invariants are
```math
\Delta=16A^2(B')^2(A-B')^2,\qquad c_4=16(A^2-AB'+(B')^2).
```
All six pair differences are genuine homogeneous linear forms. Their zeros include the base point $u=0$ whenever it is a collision direction. Local orders there are computed in the chart $v=1$, just as at every other point.

A direction is recorded once for each parallelism class among the six segments joining two labels. Its orthogonal parameter on the slope line makes the endpoints of those segments project to the same value. The grid contains no four collinear points, and a line contains at most three. All possibilities are as follows.

| Configuration at a direction | Local orders | Fiber type | Contribution to Shioda–Tate |
|---|---|---|---:|
| One pair of labels coincides | $v(\Delta)=2$, $v(c_4)=0$ | $I_2$ | 1 |
| Two disjoint pairs coincide at two distinct values | $v(\Delta)=4$, $v(c_4)=0$ | $I_4$ | 3 |
| Three labels coincide | $v(\Delta)=6$, $v(c_4)\ge2$ | $I_0^*$ | 4 |

Indeed disjoint pairs occur in the same pairing product, which has a double zero. For a triple, each pairing product has exactly one simple zero. Dividing each cubic root by a local uniformizer gives three distinct residues because all three pairwise differences have order one. Equivalently, this is a ramified quadratic twist of a curve with good reduction. All listed equations are minimal since the discriminant order is below 12. Outside these directions the fibers are smooth. [Schütt and Shioda, §§4.2–4.5](https://arxiv.org/pdf/0907.0298#page=11)

For completeness, consider the cross-ratio $(a_1-a_3)(a_2-a_4)/((a_1-a_4)(a_2-a_3))$. If it were constant, unique factorization of the binary linear forms would match the two factors upstairs with the two downstairs. One matching makes $p_1,p_3,p_4$ and $p_2,p_3,p_4$ collinear. The other makes $p_1,p_2,p_3$ and $p_1,p_2,p_4$ collinear. Both require four collinear labels. Thus the cross-ratio varies, and so does $j$, since only finitely many cross-ratios give any fixed $j$.

## Rank and enumeration

Write $n_1,n_2,n_3$ for the numbers of single-pair, disjoint-pair and triple directions respectively. Counting the six segments gives $n_1+2n_2+3n_3=6$. The minimal discriminant has degree 12, so the elliptic surface over $\mathbf P^1$ has $\chi(\mathcal O)=1$ and is rational. Over $\overline{\mathbf Q}$ its Picard number is 10. Shioda–Tate now gives
```math
\mathop{\mathrm{rank}}\nolimits E(\overline{\mathbf Q}(s))
=10-2-n_1-3n_2-4n_3=2-n_2-n_3 .
```
[Schütt and Shioda, Corollary 6.13](https://arxiv.org/pdf/0907.0298#page=29) · [Sections 8.2–8.6 on rational elliptic surfaces](https://arxiv.org/pdf/0907.0298#page=38)

| $n_1$ | $n_2$ | $n_3$ | Four-label subsets | Generic geometric rank |
|---:|---:|---:|---:|---:|
| 6 | 0 | 0 | 28 | 2 |
| 4 | 1 | 0 | 28 | 1 |
| 3 | 0 | 1 | 48 | 1 |
| 2 | 2 | 0 | 22 | 0 |

Here is a finite count independent of any elliptic-curve computation. There are $\binom94=126$ quartets. The grid's eight collinear triples each extend to six quartets, giving the 48 with $n_3=1$. Such a quartet has $n_2=0$. A quartet with two disjoint-pair directions is a parallelogram, because the pairs in the two directions form its opposite sides. Its two diagonals have the same midpoint; conversely two different unordered pairs with the same midpoint determine a parallelogram. There are no degeneracies because four grid points cannot be collinear. For $`q=(a,b)\in\{-2,-1,0,1,2\}^2`$, the number of unordered distinct pairs with sum $q$ is
```math
L_q=\frac{(3-|a|)(3-|b|)-\mathbf 1_{2\mid a,\,2\mid b}}{2}.
```
Summing $\binom{L_q}{2}$ gives 22 parallelograms.

To count occurrences of a single disjoint-pair direction across all quartets, group the 36 segments by slope. The two axis directions have nine segments each, the two diagonals have five each, and the other four directions have two each. Among unordered pairs of parallel segments, a pair sharing an endpoint comes from a collinear triple. Every triple accounts for three such pairs. This gives $2\binom92+2\binom52+4\binom22-3\cdot8=72$ pairs of disjoint parallel segments. The parallelograms account for $2\cdot22$ of these, leaving 28 quartets with $n_2=1$. The remaining 28 have six distinct directions. This proves the table.

## Which quartets can give a rational rank-zero specialization?

Put $s=v/u>1$, with $u,v$ coprime and $s\ne2$. For all $v>16$, **only the 22 parallelogram quartets can have rational rank zero**. In each of the other 104 families a specified rational point has infinite order. Translations and common scalings identify the 22 parallelograms with at most twelve quartic models at a given slope. All remaining slopes of the magic-square problem have $v>16$ by the [finite exclusion through 100](slope-ranks.md).

To see the rank assertion, start with four labels $r_0,r_1,r_2,r_3$ evaluated at $s$. Write $a=r_1-r_0,b=r_2-r_0,c=r_3-r_0$, $L=abc$ and $m=(a+b+c)/2$. Inverting $z-r_0$ with $T=-1/(z-r_0)$ gives the cubic $w^2=(1+aT)(1+bT)(1+cT)$. Set $X=LT,Y=Lw$. The curve and the point above infinity become

$$
Y^2=X^3+a_2X^2+a_4X+L^2,\quad a_2=ab+ac+bc,\quad a_4=2mL,\quad Q=(0,L).
$$

The abscissa and ordinate of $R=2Q$ are $x=m^2-a_2$ and $y=-L-mx$. The three roots of the cubic are distinct and rational. By Mazur's theorem a rational torsion subgroup containing full 2-torsion has exponent 2, 4, 6 or 8. Hence $Q$ is torsion precisely when $3R=0$ or $4R=0$. The point $R$ is finite because $L\ne0$. Put

$$
D=3x^2+2a_2x+a_4,\qquad F_3=D^2-4y^2(a_2+3x),\qquad F_4=D F_3+8y^4 .
$$

For $y\ne0$, duplication gives $x(2R)-x(R)=F_3/(4y^2)$ and $y(2R)=-F_4/(8y^3)$. Thus $Q$ is torsion exactly when $yF_3F_4=0$. All three expressions are polynomials in $s$ over the rationals. [Mazur, *Modular curves and the Eisenstein ideal*](https://www.numdam.org/item/PMIHES_1977__47__33_0/)

The [polynomial checker](../code/check_slope_torsion.gp) checks the 126 generic identities and finds **all** rational roots for each nonzero polynomial using PARI's exact `nfroots`. The product vanishes identically precisely on the 22 parallelograms. Among the remaining quartets the admissible specializations with $y=0$ are $s=3/2,3,4$. Those with $F_3=0$ occur at $s=5/4,8/7,8/5,16/7,4,5,7,8,16$. There are no admissible roots of $F_4$. A torsion specialization of this particular point permits, but does not prove, rank zero.

For the twelve-model reduction, translate any parallelogram to $`\{0,A,B,A+B\}`$, where its two edge steps $A,B$ are linear forms in $u,v$. Swapping the steps, negating either one, or multiplying both by the same nonzero rational gives an isomorphic monic quartic. The following pairs exhaust the 22 parallelograms under these identifications.

| First edge | Possible second edges |
|---|---|
| $v$ | $u-v, u, u+v, 2u-v, 2u, 2u+v$ |
| $2v$ | $u$ |
| $u$ | $u-2v, u-v, u+v, u+2v$ |
| $u-v$ | $u+v$ |

Run `gp -fq code/check_slope_torsion.gp` from the repository root to verify the torsion calculation. This reduction concerns the 126 elliptic quotients from four grid labels. Higher-genus subcovers can have additional elliptic quotients.
