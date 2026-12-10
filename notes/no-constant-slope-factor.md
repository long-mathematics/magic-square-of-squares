# The slope Jacobian has no constant abelian factor after finite base change

Let $K=\overline{\mathbf Q}(s)$ and let $C/K$ be the genus-321 curve for the generic slope, with offsets $0,\pm1,\pm s,\pm(s+1),\pm(s-1)$. Let $\bar K$ be an algebraic closure of $K$. **There is no positive-dimensional abelian variety $A/\overline{\mathbf Q}$ that is an isogeny factor of $`\mathop{\mathrm{Jac}}\nolimits(C)_{\bar K}`$.** In particular there is no nonconstant map from $C_{\bar K}$ to a fixed positive-genus curve defined over $\overline{\mathbf Q}$. Such a map would supply an isogeny factor through pullback on Jacobians.

This rules out obtaining a single fixed low-rank elliptic curve or Jacobian by formulas varying algebraically in the slope, even if those formulas require a finite cover of the slope line. Quotients whose isomorphism class varies with the slope and arithmetic tests imposed separately at each rational slope remain available. The result concerns the generic curve and makes no point-count assertion on an individual slope.

## Specialization of an isogeny factor

For every subset $I$ of $`G=\{-1,0,1\}^2`$ of size $4,6,8$, define
```math
D_I(s):\quad z^2=\prod_{(a,b)\in I}(x-as-b),\qquad J_I(s)=\mathop{\mathrm{Jac}}\nolimits(D_I(s)).
```
The character decomposition of the cover gives a $K$-isogeny from the product of these 219 Jacobians to $`\mathop{\mathrm{Jac}}\nolimits(C)`$. It is enough to exclude a simple constant abelian factor from each $J_I(s)$. A simple factor of a product has nonzero projection onto at least one factor after using an isogeny inverse. [Character decomposition and reciprocal-coordinate models](nonabelian-slope-descent.md)

Suppose $A$ is such a factor. The inclusion and projection up to isogeny are defined on a finite extension of $K$, with their composition on $A$ equal to multiplication by some positive integer. At a point of the normalized base above any good characteristic-zero slope $s_0$, both the constant family $A$ and $J_I$ have good reduction. The two homomorphisms extend over its local ring by the Néron mapping property, and their composition on the special fiber is still multiplication by the same integer. Thus $A$ occurs in $J_I(s_0)$ over $\overline{\mathbf Q}$. In particular any two such fibers would have a nonzero homomorphism between them, through $A$. [Abelian schemes and the Néron mapping property](https://www.normalesup.org/~robert/pro/publications/books/avtheory.pdf#page=33)

At a common prime of good reduction of two abelian varieties, specialization on geometric homomorphisms is injective. One can first extend the number field to define the homomorphism and then use the étale $\ell$-power torsion for $\ell$ different from the residue characteristic. Specialization identifies the generic and special geometric $\ell$-power torsion. A homomorphism specializing to zero kills this torsion in characteristic zero and hence vanishes. Thus a nonzero map between the two characteristic-zero fibers would induce a nonzero map over $\overline{\mathbf F}_{31}$. [Milne, specialization of prime-to-characteristic torsion, Proposition 6.9](https://www.jmilne.org/math/CourseNotes/CM.pdf#page=50)

## A finite certificate at 31

Fix $s_0=3$. For the second slope use $s_1=4,5,6,7,11$ in that order. The nine grid labels are distinct modulo 31 at all six slopes. Every branch configuration used below is therefore smooth in characteristic zero and has good reduction at 31.

Write $P$ and $Q$ for the Frobenius characteristic polynomials of the two reductions for the *same* $I$. A geometric homomorphism would be defined over $\mathbf F_{31^k}$ for some $k$. Its action on rational $\ell$-adic Tate modules would intertwine the $k$-th powers of Frobenius. A nonzero intertwiner requires a common eigenvalue, so $\alpha^k=\beta^k$ for some roots $P(\alpha)=Q(\beta)=0$. It suffices to show that no ratio $\alpha/\beta$ is a root of unity.

The ratios are exactly the roots of
```math
R(Y)=\mathop{\mathrm{Res}}\nolimits_X\big(P(X),Y^d Q(X/Y)\big),\qquad d=\deg Q.
```
All Frobenius roots are nonzero. This resultant has degree $(\deg P)(\deg Q)\le36$. If a primitive $n$-th root of unity is a root of $R$, then $\varphi(n)\le36$. The inequality $\varphi(n)^2\ge n/2$ follows by multiplying the prime-power factors $p^{k-2}(p-1)^2$ of $\varphi(n)^2/n$. Only $2^1$ contributes less than one and its factor is $1/2$. It is therefore enough to divide $R$ by the cyclotomic polynomials with $n\le2592$ and $\varphi(n)\le36$, checking that none divides it.

The table assigns each subset to its first successful comparison. The counts total $126+84+9=219$, comprising every subset of size four, six or eight.

| Second slope with first slope 3 | Subsets certified |
|---:|---:|
| 4 | 154 |
| 5 | 56 |
| 6 | 6 |
| 7 | 2 |
| 11 | 1 |

Run the [exact PARI/GP verifier](../code/check_slope_constant_factors.gp) from the repository root. It computes the Frobenius polynomials with `hyperellcharpoly`, tests the resultant and checks the complete table. All uses of Frobenius here involve necessary conditions on a homomorphism. [PARI/GP documentation](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#hyperellcharpoly)

~~~sh
gp -fq code/check_slope_constant_factors.gp
~~~
