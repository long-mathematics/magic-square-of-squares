# A conditional upper bound for the largest root

> **12 December 2026.** The [effective enumeration paper](../paper/) gives a separate conditional procedure over number fields using the prescribed-constant form of effective Vojta.

**9 December 2026.** Assume the projective special-set height statement announced by Levent Alpöge and the classification of geometric genus-zero and genus-one curves claimed by Drew Carlson. For a magic square of nine distinct positive squares, take relatively prime integer roots and write $M$ for their maximum absolute value. Under these assumptions,

```math
\log M\le \mathop{\mathrm{Ack}}\nolimits(21,14).
```

Here $\log$ is the natural logarithm and $`\mathop{\mathrm{Ack}}\nolimits`$ is the two-argument Ackermann function used in Mathlib. This is a conditional finite upper bound for *all* primitive squares, including both remaining Gaussian valuation ranks. The author's downloadable Lean archive contains statements with proof placeholders. This note checks the specialization on paper. [Alpöge's archive](https://alpo.ge/statements_only.tar.gz) · [Browsable height statement, lines 313–335](https://huggingface.co/datasets/nielsr/alpoge-lean-statements/blob/main/statements_only/BombieriLangHeights.lean#L313) · [Carlson, Theorem 1.1 and Corollary 1.3](https://aixiv.online/pdf/2612.02329#page=2)

## The equations and the height

Index the nine entries by the coefficients $`(i,j)\in\{-1,0,1\}^2`$ in the usual description $E+iA+jB$ of a magic square, with $E=e^2$ the center. In projective root coordinates $z_{ij}$, six quadrics cut out the surface $V$. For all coefficient pairs other than $(0,0),(1,0),(0,1)$ they are

$$
z_{ij}^2=(1-i-j)z_{00}^2+i z_{10}^2+j z_{01}^2 .
$$

Their total degree is two and each sum of absolute coefficients is at most six. The surface is geometrically integral. Its resolution $\pi:Y\to V$ has $K_Y=\pi^*\mathcal O_V(3)$, which is big. The canonical sections given by the pullbacks of $z_{00}^3,z_{00}^2z_{10},z_{00}^2z_{01}$ already have two algebraically independent ratios. Indeed, their squared ratios are $1+A/E$ and $1+B/E$. [Auel and Singer, §1](https://arxiv.org/abs/2609.09351)

Put the center coordinate first and divide every root by $e$. The first coordinate of the resulting tuple $y$ is one. Projective logarithmic height is invariant under this scaling and equals $\log M$ on the primitive integral representative. Also $M^2=E+|A|+|B|$ and positivity gives $|A|+|B|<E$. In particular $`e\lt M<\sqrt{2}\,e`$. [Mathlib's rational height formula](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/Height/NumberField.html#Rat.logHeight_eq_max_abs_of_gcd_eq_one)

## Why the exceptional alternative cannot contain a square

Apply `Arithmetic.ProjectiveHeights.Special` with ambient projective dimension 8, complexity parameter $g=8$, and field $F=\mathbf Q$. The discriminant factor is $1+\log 1=1$, and the bound is $G(8+1)$ with $`G(n)=\mathop{\mathrm{Ack}}\nolimits(21,n+5)`$. The alternative to the height inequality supplies a positive-dimensional site of non-general type specializing to $y$. Every integer polynomial relation through $y$ of degree at most eight and coefficient sum at most $2^8$ holds at its generic coordinates. In particular all six quadrics hold there. [Archived definitions of bounded relations and specialization](https://huggingface.co/datasets/nielsr/alpoge-lean-statements/blob/main/statements_only/BombieriLangHeights.lean#L13)

Take the closure $W$ of those generic coordinates on the affine chart $z_{00}=1$. It is irreducible over $\mathbf Q$, has the site's function field, lies in $V$, and contains $y$. In dimension two it has the function field of $V$. The canonical sections above witness general type even in the formulation using valuation rings. Properness gives a center on the smooth resolution for each valuation, and a regular differential has a local expression in regular functions and their differentials there.

In dimension one, pass to the finite field of constants of the function field over $\mathbf Q$. The smooth projective curve over this field is geometrically integral. If its genus were at least two, two independent regular differentials would have a transcendental ratio, witnessing general type. These differentials are over $\mathbf Q$ as well because the constant extension is separable. Thus all geometric components have genus at most one. Carlson places every such curve on $V$ either in the repeated-entry locus or in the zero-center locus. Their union misses $y$, including at intersections of conjugate components. This excludes the alternative. [Archived function-field definition](https://huggingface.co/datasets/nielsr/alpoge-lean-statements/blob/main/statements_only/BombieriLangHeights.lean#L45) · [Carlson's classification](https://aixiv.online/abs/2612.02329)

## The remaining numerical gap

Qualitative Bombieri–Lang and the same classification already imply finiteness, as Carlson explains. Non-density puts rational points on finitely many curves and isolated points, and Faltings gives finiteness on the higher-genus curves. The explicit bound above uses the stronger special-set statement. It makes exhaustive decision possible in principle. The largest complete center search we located reports $e\le 10^{15}$, whose logarithm is about $34.54$. An upper bound of that size for $e$ would settle the question together with verification of the search. The Ackermann bound leaves an enormous interval open. We have not reproduced the reported center search. [Search project's validation report](https://labs.ofertiber.com/magic-square/research?doc=research%2Fcompleted-validation-20261004%2FREADME.md)

For the archive used in this calculation the SHA-256 digest of `statements_only.tar.gz` is `8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796`. No assumption about the Riemann hypothesis or a separate $abc$ inequality enters the specialization.
