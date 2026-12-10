# Toward a uniform rank obstruction

**9 December 2026.** The uniform statement is open. We verified it for all **30,718** admissible reduced ratios $0<u<v\le317$ with $v\ne2u$, at every center size and Gaussian valuation rank. We also obtained two restrictions on a possible uniform proof.

* Among the 126 elliptic quotients from four entries, only 22 can have rank zero at a reduced slope of height greater than 16. At $237:317$ **all 126 have positive rank**. An additional elliptic quotient of a genus-two curve gives an obstruction even there. [Classification](generic-slope-ranks.md)
* Four of the 84 genus-two quotients have generic rank exactly one. They give two Jacobians up to reflection at a particular slope. Both acquire rank at least two on an [explicit infinite family of rational slopes](simultaneous-rank-jumps.md). The other six-entry quotients and further elliptic quotients remain relevant. [Generic genus-two ranks](generic-genus-two-ranks.md)

Here a quotient must come with an argument showing that a square forces sufficient rank on it. For the four-entry and six-entry curves this follows from the [2-adic logarithms at the points supplied by a square](slope-jacobian.md). We spell out the corresponding argument for the additional elliptic curves below.

## How the range was proved

The [extension through denominator 330](slope-bound-330.md) adds 2,386 slopes to the original range below. The range checker verifies both sets of certificates together.

Let $`C=\{0,\pm u,\pm v,\pm(u+v),\pm(v-u)\}`$. A primitive square gives nine rational squares $1+ct$ for $c\in C$ and $0\ne t\in8\mathbf Z_2$. The parity argument uses the identity that opposite entries sum to twice the center.

| Witness used first | Number of ratios |
|---|---:|
| Two pairs of offsets with the same sum, elliptic rank zero | 30,406 |
| Additional elliptic rank-zero curves certified by descent | 37 |
| Six-entry genus-two Jacobian of rank at most one | 274 |
| Elliptic central value certified nonzero | 1 |
| Total | 30,718 |

The quantifier here allows elliptic quotients of six- and eight-entry curves as well as the 126 four-entry quotients. The range verification uses that distinction. At a slope where all 126 have positive rank it is still possible to find a rank-zero elliptic factor of a higher-genus quotient.

The [range checker](../code/check_slope_range.py) repeats the first test on every admissible ratio. It checks the remaining ratios against the [witness data](../code/slope-witnesses-317.json), reconstructs each selected curve from its slope and verifies the rank upper bound. The [earlier note](slope-ranks.md) gives the elliptic and genus-two descents. All elliptic descent exclusions use the upper endpoint returned by PARI/GP. [PARI's ellrank documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

For the additional tests, fix an integer $h$ and pairs $a<b$ in $C$ with $a+b=h$. Put $Z=2/t+h$. For each distance $d=b-a$ we have
```math
Z^2-d^2=4(1+at)(1+bt)/t^2.
```
Thus each $Z^2-d^2$ is a rational square. Include $d=0$, since $Z^2$ itself is a square. For three selected distances $d_0<d_1<d_2$ set
```math
X=Z^2-d_0^2,\qquad A=d_1^2-d_0^2,\qquad B=d_2^2-d_0^2.
```
Multiplying the three square roots gives a rational point on $Y^2=X(X-A)(X-B)$. The pair products give a nonconstant map from the fixed-slope curve. As $v_2(Z)\le-2$, the abscissa has valuation $-2k<0$. The duplication formula $(X^2-AB)^2/(4Y^2)$ has valuation $-2k-2$. Repeated doubling proves the point has infinite order.

The other elliptic test takes four distinct distances and forms the squares $1-d_j^2/Z^2$. This gives a point on the four-factor quotient at the parameter $-1/Z^2\in16\mathbf Z_2$. The first logarithm in the [fixed-slope proof](slope-jacobian.md) has valuation exactly that of the parameter and yields a nontorsion class relative to the point at zero. That same proof works on any four of the original nine cells at $t$. Each resulting cubic is reconstructed by moving one of the four branch points to infinity, as in the [quartic models](generic-slope-ranks.md).

## Why the slope 237:317 matters

At this slope the 126 four-entry elliptic curves have 54 distinct models after translating a rational root to zero and dividing out common square scale factors. The [point data](../code/slope-points-237-317.json) give one rational point on each model. The [checker](../code/check_slope_points.py) verifies the curve equations and that $[24]P\ne O$. Mazur's torsion theorem then gives positive rank on each curve because all of them have full rational 2-torsion.

Nevertheless the pairs $(0,237),(-80,317),(-317,554)$ have common sum 237 and distances 237, 397, 871. With $d_0=237$ the cubic above becomes
```math
E:\quad Y^2=X(X-101440)(X-702472).
```
Equivalently its Weierstrass coefficients are $[0,-803912,0,71258759680,0]$. This elliptic curve is a quotient of the six-entry curve for these three pairs. Its rank is zero.

The [central-value checker](../code/check_slope_central.gp) proves $L(E,1)>1967/125$. The conductor is $N=2111040755520$, and the sign of the functional equation is $+1$. By modularity and the weight-two Mellin transform,
```math
L(E,1)=2\sum_{n\ge1}\frac{a_n}{n}q^n,\qquad q=\exp(-2\pi/\sqrt N).
```
The Euler factors and the Hasse bound give $|a_n|\le d(n)\sqrt n\le2n$. The checker computes the first four million integer coefficients using PARI's `ellan`. It brackets $q$ between the dyadic numerators $72057282428651727$ and $72057282428651729$ over $Q=2^{56}$, using rational alternating bounds for Machin's formula and for the exponential. If $R,S$ denote these lower and upper numerators and $M=4000000$, Horner evaluation at $R/Q$ incurs absolute error at most $2M/Q$ before the outside factor two. Moving to $q$ contributes at most $2(S-R)/(Q(1-S/Q)^2)$. Finally $M(1-S/Q)>16$ and $e^{16}>2^{22}$ give a tail bound $2/(2^{22}(1-S/Q))$. The strictly positive lower bound proves analytic rank zero. The analytic-rank-zero theorem for modular elliptic curves gives algebraic rank zero unconditionally. [Cremona, *Algorithms for Modular Elliptic Curves*, §2.13](https://wstein.org/edu/Fall2003/252/references/cremona-algs/Cremona-Algorithms_for_modular_elliptic_curves.pdf) · [Rubin, *The work of Kolyvagin on the arithmetic of elliptic curves*](https://wstein.org/edu/Fall2003/252/references/rubin-kolyvagin/)

## Reproduction and open question

Run with Python 3.10 or later and PARI/GP. The optional worker count controls the number of simultaneous first-stage GP processes. The largest central-value computation uses a 160 MB PARI stack.

~~~sh
python3 code/check_slope_range.py --jobs 4
python3 code/check_slope_points.py
gp -fq code/check_slope_torsion.gp
~~~

The remaining question is whether, for every rational slope of unbounded height, at least one suitable quotient has rank below the minimum forced by a square. Generic rank determines what happens over a rational function field. Individual specialized ranks, and the possibility that several rise together, determine the arithmetic obstruction. The finite verification and the simultaneous-jump construction address different parts of this gap.
