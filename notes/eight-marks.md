# A joint rank bound for the eight progression points

26 December 2026 · AI-assisted working note, unrefereed

Write $X_{ij}^2=e^2+i u+j v$ for the primitive coefficient grid with positive roots and distinct entries. Put $H=\log e$, $r=u/e^2$, $s=v/e^2$. Each three-term progression with midpoint $A$ and step $d$ gives a mark on $E_1:y^2=x^3-x$ with abscissa $A/d$ and ordinate the product of the three roots divided by $d\sqrt d$. Use the three progressions of step $u$, the three of step $v$, and the two central progressions with steps $u+v,u-v$. Choose $u>v>0$ so that the marks are real. Reversing a step changes the mark by a Gaussian unit. All ranks below are modulo torsion.

Write $M$ for the real Gram matrix of the eight marks for the Néron–Tate height normalized by $\widehat h=\tfrac12 h(x)+O(1)$. Write $g_b$ for each of the [twelve two-cell gcds](mixed-collision.md).

**Theorem.** For every $\epsilon>0$ there exist a nonzero rational polynomial in $r,s$ and a height cutoff such that, away from its zeros and above the cutoff,

$$
 \left\|I_8-\frac{M}{H}\right\|_F^2+
 \sum_b\left(\frac{\log g_b}{H}\right)^2\le 1+\epsilon.
 \tag{1}
$$

The squared Frobenius norm includes both orders off the diagonal. Neither Gaussian phase rank nor an elliptic relation is assumed. By [Carlson's classification](https://aixiv.online/abs/2612.02329v2) and Faltings the exceptional equation contains only finitely many primitive proper grids. Without those inputs the equation stays in the statement.

* For $\epsilon<1$ the marks have rank at least **seven**, even over $\mathbb Z[\mathrm i]$. Indeed two kernel directions would cost two in (1). A Gaussian-integer relation among real points splits into two integer relations modulo torsion by complex conjugation. This rank over the complex multiplication ring is separate from the rank of the four multiplicative phases.
* If a relation has real unit direction $c$, then
  $$
  \left\|\frac M H-(I_8-cc^{\mathsf T})\right\|_F^2+
  \sum_b\left(\frac{\log g_b}{H}\right)^2\le\epsilon.
  $$
  This follows by orthogonality of the two terms in $I_8-M/H=cc^{\mathsf T}+(I_8-cc^{\mathsf T}-M/H)$. In mixed rank the one relation on a dependent triple accounts for the whole kernel. The two added diagonal marks contribute two independent directions even modulo the six axial points. The [individual gcd estimate](mixed-collision.md) is stronger for that part and has no exceptional set.
* In the $(3,3)$ case at phase rank three, [the Gaussian divisor limit](gaussian-section.md#7-the-gram-matrix-of-eight-elliptic-marks) gives a diagonal limit for $M/H$. Along a generic sequence with a relation among the eight marks, pass to convergent subsequences of both normalized relation directions. The limiting diagonal matrix kills the limiting elliptic direction. By (10) there, a zero diagonal requires the limiting phase relation to be a coordinate direction, and the elliptic direction must be supported on that same **central** progression. This concerns limiting directions only.

This extends [Dzoba B46, S130](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B46-sol2-denom-s-AXIAL-GRAM-POSITIVE-CONE.md) and [B62, S119](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B62-sol2-denom-s-MIXED-GRAM-RIGIDITY.md) from six marks to eight. Dzoba uses the logarithm of the center **entry**, equal to $2H$. The norm inequality restricted to the original six marks is his.

## Proof

Use the [resolved signed surface $Y$](gaussian-section.md#2-the-boundary-on-the-signed-surface) and normalize it in the extension adjoining $\sqrt r,\sqrt s,\sqrt{r+s},\sqrt{r-s}$. Take a smooth projective resolution $Z$ with map $\pi:Z\to Y$. Use the minimal resolution of the normal surface so the sign group lifts. Use $L$ for the pulled-back root hyperplane, so $L^2=64\deg\pi$.

For a mark map $f_i:Z\to E_1$ let $D_i=f_i^*[O]$. The maps and resolved abscissa pencils are described in [§7 of the Gaussian note](gaussian-section.md#7-the-gram-matrix-of-eight-elliptic-marks). In particular $D_i$ is numerically $L$ minus the pullback of the sum of the conics over the triple point of progression $i$, since the abscissa has polar divisor $2[O]$. These eight sets of conics are disjoint and orthogonal to the root hyperplane on $Y$. Also $D_i^2=0$. Hence $A_i=L-D_i$ are mutually orthogonal, of square $-L^2$, and $D_i\cdot D_j=L^2$ for $i\ne j$.

Let $K_{ij}=((f_i+f_j)^*[O]-D_i-D_j)/2$ for $i<j$. By the theorem of the square its sign character is the product of the ordinate characters. All eight noncentral cell roots and the four step roots have independent signs in the function field, by the distinct affine branch lines. The eight ordinate characters use the cells of their progression other than the center, and the corresponding step. No two are equal and no four distinct ones multiply to the trivial character. Indeed each diagonal step occurs just once. Four axial progressions with even step counts would be two rows and two columns, leaving some noncentral cell covered just once. Thus all 28 pair characters are distinct and nontrivial. Sign invariance of intersections makes the $K_{ij}$ mutually orthogonal and orthogonal to $L$ and all $D_i$. Squaring $D_i+D_j+2K_{ij}$ gives zero as a pullback from a curve, whence $K_{ij}^2=-L^2/2$.

For each of the twelve pairs $b$, blow up the common zeros of its two root coordinates on $Y$. These are 64 smooth points per pair. The two zero roots are independent local parameters, and the other seven roots have independent signs modulo overall sign at the fixed parameter point. The twelve centers of blowup are disjoint by the [reduction table](mixed-collision.md). Pass to a common smooth model dominating these blowups and $Z$, retaining notation for pullbacks. The pulled-back exceptional sums $W_b$ are mutually orthogonal of square $-L^2$. They are orthogonal to the previous classes since all mark maps are constant on curves mapping to points on $Y$. The pencil of the two roots has fibre class $L-W_b$. Therefore at a grid

$$
 h_{W_b}=h_L-h([X_{ij}:X_{kl}])+O(1)\ \ge\ \log g_b-O(1)
$$

by primitivity and the formula for the height of a rational pair.

For a rational symmetric matrix $S$ and nonnegative rational vector $t$ put

$$
 A=\sum_i S_{ii}A_i-2\sum_{i<j}S_{ij}K_{ij}+\sum_b t_b W_b.
$$

Then $A\cdot L=0$ and $A^2=-L^2(\|S\|_F^2+\|t\|^2)$. For rational $q>\sqrt{\|S\|_F^2+\|t\|^2}$ a multiple of $qL-A$ has a section by surface Riemann–Roch, since its square and intersection with the nef class $L$ are positive. On a generic sequence the lifts eventually avoid the fixed effective divisor. Using $h_L=H+O(1)$ and the canonical height formula, we get

$$
 \langle S,I_8-M/H\rangle_F+\sum_b t_b\log(g_b)/H\ \le\ q+o(1).
$$

The matrices and gcd coordinates remain bounded by the abscissa formulas and Cauchy–Schwarz. Pass to a convergent subsequence, take the infimum over $q$, and use duality of the Euclidean norm by density of rational coefficients. Nonnegative $t$ suffice because gcd logarithms are nonnegative. This proves the limiting inequality. The [generic-sequence argument](gaussian-section.md#6-from-generic-sequences-to-a-fixed-equation) converts it to (1), also allowing an invariant exceptional equation. The proof gives no explicit equation or height cutoff.
