# Auditing the finiteness theorem for the magic-square surface

**8 December 2026.** The argument for finiteness of curves of geometric genus 0 or 1 survives the checks below. Several intermediate statements need qualification or correction in the version examined. We give a replacement for the affected steps, an explicit bound for differentials vanishing on a hyperplane, and a count of the genera in the survey's examples. The existence of a square of nine distinct positive squares remains undecided.

**Versions and scope.** Page numbers refer to [Bruin, Thomas and Várilly-Alvarado, arXiv:1912.08908v3](https://arxiv.org/pdf/1912.08908v3) (BTVA), especially Theorems 1.4–1.5, §§2–4, 6–7 and Appendix A, and [Várilly-Alvarado, *The geometric disposition of Diophantine equations*, §§4.2–4.3](https://par.nsf.gov/servlets/purl/10339137#page=13). We have not compared all journal versions. This is an AI-assisted mathematical audit, without external peer review or a priority claim. It does not check the cuboid or Barth-surface computations.

## 1. The surface and its 256 nodes

Work over the complex numbers unless a field is specified. The entries of an ordinary magic square of order three, in a suitable fixed order, are the nine forms
```math
\ell_{ij}=E+iA+jB,\qquad i,j\in\{-1,0,1\}.
```
Indeed, adding the four lines through the center and subtracting the three rows gives the magic sum $3E$. Opposite entries therefore sum to $2E$, and two adjacent corner offsets determine the rest. Equating the three row sums, the first two column sums and the two diagonal sums suffices, since the third column follows by subtraction. This verifies the survey's six independent equations.

Coordinatewise squaring on $\mathbf P^8$ pulls the plane of entries back to a surface $X$ of square roots, cut out by six quadrics. The map to the plane is finite of generic degree $2^8$. The eight ratios of the other forms to a fixed one are independent modulo squares in the function field, by their valuations on the eight corresponding lines. Hence the generic cover is irreducible. The finite flat squaring map and the local description below give a reduced irreducible complete intersection.

The nine lines $\ell_{ij}=0$ have eight triple points, twelve double points and no higher concurrence. In the dual grid the collinear triples are the three rows, three columns and two diagonals. At a point with one or two vanishing forms, taking square roots of independent local coordinates leaves a smooth chart. At a triple point choose two of the forms as parameters. After taking roots of the units étale locally, the equation becomes $w^2=au^2+bv^2$ with $ab\ne0$. This is an ordinary double point. The six nonzero coordinates have $2^5$ sign choices up to common sign. This gives $8\cdot32=256$ nodes as in [BTVA, p. 7](https://arxiv.org/pdf/1912.08908v3#page=7).

Write $\tau:Y\to X$ for the minimal resolution and $H$ for the hyperplane class or its pullback. Adjunction and crepancy give $K_Y=3H$, $H^2=64$ and $K_Y^2=576$. The degree-two coefficient of $(1+H)^9/(1+2H)^6$ is $12H^2$, so $c_2(Y)=768$. Here one can compute on a smoothing, since both the exceptional curve and the local Milnor fiber of a node have Euler number two. In particular $K_X$ is ample, whereas $H$ on $Y$ has degree zero on the exceptional curves.

## 2. The global estimate needs a hypothesis

[BTVA, Theorem 1.4, p. 5](https://arxiv.org/pdf/1912.08908v3#page=5) states (1.1) beyond the positivity assumptions used in Lemmas 2.2–2.3. Taken literally it fails for $X=Y=\mathbf P^2$ and $m=3$. The Euler sequence embeds $`\mathop{\mathrm{Sym}}\nolimits^3\Omega^1`$ in a sum of copies of $\mathcal O(-3)$, so it has no sections. Formula (A.5) gives Euler characteristic 10. The asserted inequality would read $0\ge10$. The same issue does not affect the extension-defect bound (1.2).

Here is a version sufficient for the surface and for twists. Put
```math
F_{m,t}=\mathop{\mathrm{Sym}}\nolimits^m\Omega_Y^1\otimes\mathcal O_Y(-tH),
\qquad t\ge0,\quad 2t<3(m-2).
```
The sheaf $\tau_*F_{m,t}$ and its reflexive hull have the same second cohomology, since their quotient has finite support. By Serre duality on the Gorenstein surface $X$, the dual of that cohomology is the space of sections of
```math
(\mathop{\mathrm{Sym}}\nolimits^m T_X)^{**}\otimes\mathcal O_X((3+t)H).
```
This identification holds on the smooth locus and extends by reflexivity. The tangent sheaf is semistable by [Guenancia, Theorem A](https://arxiv.org/pdf/1502.03711#page=3) with empty boundary. Reflexive symmetric powers preserve semistability by [Greb, Kebekus and Peternell, §4](https://arxiv.org/pdf/1408.4308#page=12), applicable since nodes are quotient singularities and $X$ is $\mathbf Q$-factorial. The displayed sheaf has slope $(3+t-3m/2)H^2<0$ with respect to $H$, hence no nonzero sections.

The resolution has fibers of dimension at most one, so $R^2\tau_*F_{m,t}=0$. This dimension argument supplies the justification missing from the spectral-sequence discussion on p. 8. Leray and the projection formula now give
```math
h^0(Y,F_{m,t})=\chi(Y,F_{m,t})+256\,\chi^1_m+h^1(X,\tau_*F_{m,t}),
```
where $\chi^1_m$ is the local first-cohomology contribution of one node. The twist pulled from the base is locally trivial at the node. Dropping the final nonnegative term proves the needed inequality.

## 3. Local repairs and a check of the node contribution

In the notation of [BTVA, pp. 10–14](https://arxiv.org/pdf/1912.08908v3#page=10), the resolved affine node is the total space of $\mathcal O_{\mathbf P^1}(-2)$, with projection $q$ and zero section $D$. Put $`B_h=\mathop{\mathrm{Sym}}\nolimits^m(\Omega^1(\log D))(-hD)`$.

The logarithmic cotangent bundle is pulled back from $\mathcal O(-1)^{\oplus2}$. Indeed the changes of basis for $dt/t,du$ under $(s,v)=(tu^2,1/u)$ depend only on the base. The bundle on the base is an extension of $\mathcal O$ by $\mathcal O(-2)$, with off-diagonal term $`2\,du/u`$ up to sign. This is a nonzero class in $H^1(\mathbf P^1,\Omega^1)$, so the extension has splitting type $(-1,-1)$. This also fixes the order of the arguments of $`\mathop{\mathrm{Ext}}\nolimits^1`$ on p. 13.

The affine pushforward along $q$ has summands $\mathcal O(2r-m)^{\oplus(m+1)}$ for $r\ge h$, by fiber degree. Removing $D$ allows all integer degrees. Thus
```math
\chi^0(B_h)=(m+1)\sum_{r\lt h}\max(2r-m+1,0),\qquad
\chi^1(B_h)=(m+1)\sum_{r\ge h}\max(m-2r-1,0).
```
Only finitely many nonzero summands enter either calculation. This computation on the affine cone measures the local defects because the contraction is an isomorphism away from its vertex and the base of the contraction is affine.

Three corrections follow.

1. Lemma 3.2 should give $h\le\lceil m/2\rceil$ for vanishing of $\chi^0$. Lemma 3.5 gives $h\ge\lfloor m/2\rfloor$ for vanishing of $\chi^1$. Both vanish for **either** rounded half when $m$ is odd, contrary to the uniqueness in Corollary 3.6. The choice of the ceiling used in Proposition 3.7 still works.
2. In Lemma 3.5 the thickening sequence goes from the larger neighborhood to the smaller one. It is $0\to\mathcal O_D(-nD)\to\mathcal O_{(n+1)D}\to\mathcal O_{nD}\to0$. The pushforward computation above bypasses this reversal.
3. Substitution in (A.4) gives the following correction to [equation (A.6), p. 28](https://arxiv.org/pdf/1912.08908v3#page=28), where $B_h$ is formed on a projective resolution at a single exceptional curve. The mixed term has positive sign after expansion.
```math
\chi(Y,B_h)-\chi(Y,\mathop{\mathrm{Sym}}\nolimits^m\Omega_Y^1)
=(m+1)\bigl(h(m-h)+m/2\bigr).
```
Indeed the logarithmic bundle has Chern classes $K_Y+D,c_2(Y)-2$, and $K_YD=0$, $D^2=-2$. The right side is invariant under $h\mapsto m-h$.

For $h=\lceil m/2\rceil$ this difference equals the total local defect of the ordinary symmetric power, since both sheaves have the same reflexive pushforward and $B_h$ has zero defect. To subtract the extension defect, pull back through $`\mathbf A^2/\{\pm1\}`$. At coefficient degree $n<m$ of the same parity as $m$, put $j=(m-n)/2$. In the chart $z_1=\sqrt t,z_2=u\sqrt t$ the initial order is $-j$. The leading coefficient vanishes precisely when the bihomogeneous polynomial is divisible by $`z_1\,dz_2-z_2\,dz_1`$, the equation for proportional vectors. That factor pulls back to $`t\,du`$. Repetition gives the dimension of the extending subspace as $(m-j+1)\max(n-j+1,0)$. Subtracting this from $(m+1)(n+1)$ and summing gives Proposition 3.3. Subtraction from the total yields
```math
27\chi^1_m=4m^3+12m^2+
\begin{cases}
9m & m\equiv0\pmod3,\\[0pt]
9m+2 & m\equiv1\pmod3,\\[0pt]
3m-5 & m\equiv2\pmod3.
\end{cases}
```
This agrees with (3.8). The local errors above do not change the final contribution.

## 4. A quantitative extension to vanishing differentials

Riemann–Roch (A.5) gives $\chi(Y,F_{m,0})=-32m^3-384m^2-240m+112$. The constant inside the parentheses on [p. 21, §7](https://arxiv.org/pdf/1912.08908v3#page=21) should read $3n^2-27n+66$. The same page drops the symmetric exponent 47 from the dimension claim. The intended reading appears on p. 7.

Twisting contributes $(m+1)(32t^2-96(m-1)t)$ by Riemann–Roch, using $`c_1(\mathop{\mathrm{Sym}}\nolimits^m\Omega_Y^1)=m(m+1)K_Y/2`$. Thus under the slope condition of §2 we have
```math
h^0(Y,F_{m,t})\ge -32m^3-384m^2-240m+112
+256\chi^1_m+(m+1)(32t^2-96(m-1)t).
```

| $m$ | $t$ | Lower bound | Consequence |
|---:|---:|---:|---|
| 46 | 0 | −1,968 | Inconclusive |
| 47 | 0 | 8,448 | Recovers the bound on p. 7 |
| 63 | 1 | 20,736 | Differentials vanishing along a hyperplane section |

For $t=0$ the leading coefficient is $160/27$. Positivity for all $m\ge47$ follows by taking forward differences of step three in each residue class. The first positive lower bound need not be the first order at which sections exist. More generally, for $t=\lfloor m/16\rfloor$ the cubic coefficient is still positive, namely $160/27-96/16+32/16^2=11/216$. This gives a linear rate of prescribed vanishing.

For a curve of degree $d>0$ on $X$ and normalization of genus $g$, a section of $F_{m,t}$ restricts along the normalized strict transform to a line bundle of degree $m(2g-2)-td$. Negative degree forces the induced differential to vanish. In particular the order-63 twist works simultaneously for all curves of genus 0 or 1. It removes any need to infer the exact asymptotic equality in Lemma 6.1 from a one-sided bound. The standard foliation argument of Proposition 6.2 requires a **nonzero** differential. Off its zero divisors, lift the tangent direction of each integral curve to the corresponding component of the web of roots. After resolving a generically finite component dominating $Y$, one has a surface of general type. Infinitely many invariant curves would give a rational first integral by the foliation theorem cited there. The general fiber has genus at least two by adjunction on a resolved fibration of general type. The lifted tangent curve is birational to its original curve, so only exceptional fibers and finitely many discarded components can supply genus 0 or 1. This uses the cited foliation theorem as an external input.

**A family beyond the grid.** The same proof works for nine distinct lines of the projective plane with only double and triple intersections. With $s$ triple points, the surface obtained by taking their simultaneous square roots has $32s$ nodes, the same Chern numbers and cubic coefficient $-32+128s/27$. Seven triple points suffice for positivity, hence for finiteness of low-genus curves. This is a sufficient condition, with no assertion of necessity.

## 5. Which of the survey's sections actually have low genus?

The [survey, p. 14](https://par.nsf.gov/servlets/purl/10339137#page=14) mentions sections $x_i\pm x_j=0$. A collision of two squared entries always forces a repeated value, but a component need not have genus 0 or 1. Count the reduced preimage of each distinct line on the entry plane, combining both signs of an equality. For a zero coordinate omit its identically zero form. If $N$ nonzero restrictions give $r$ distinct forms up to proportionality, there are $2^{N-r}$ geometric components. Indeed the $r-1$ ratios to one chosen form are independent modulo squares by their simple zeros. Each component has degree $2^{r-1}$ over the line, with inertia two at its $r$ branch points. Riemann–Hurwitz gives geometric genus $1+2^{r-3}(r-4)$.

| Entry-plane condition | Lines | $r$ | Components per line | Genus |
|---|---:|---:|---:|---:|
| $A=0$ or $B=0$ | 2 | 3 | 64 | 0 |
| $A=\pm B$ | 2 | 5 | 16 | 5 |
| $A=\pm2B$ or $B=\pm2A$ | 4 | 7 | 4 | 49 |
| Zero at the center of the coefficient grid | 1 | 4 | 16 | 1 |
| Zero at a corner of the coefficient grid | 4 | 5 | 8 | 5 |
| Zero at an edge midpoint of the coefficient grid | 4 | 6 | 4 | 17 |

The coefficient grid refers to $(i,j)$, not the visual placement of a cell in the magic square. This accounts for 128 rational conics and 16 genus-one curves on these sections. There are also 256 exceptional curves on $Y$ over the nodes. No count of sections alone proves there are no other curves. Neither cited paper establishes a count of 368.

## 6. Arithmetic limits and reproducibility

The survey's Theorem 4.2 is the geometric finiteness result. Its Conjecture 4.1 is stronger than what one needs over $\mathbf Q$. If rational points on $Y$ are not Zariski dense, they lie on finitely many curves and points. Faltings' theorem on normalizations then leaves at most finitely many rational points outside the low-genus curves. If all those curves miss the valid locus, this gives finiteness up to scaling. It gives neither emptiness nor a height bound. No arithmetic non-density conjecture is assumed in §§1–5.

From the repository root run `python3 code/audit_btva.py` with assertions enabled. The [check script](../code/audit_btva.py) enumerates line intersections and section genera, compares the local formulas through $m=300$, and checks the global bounds with exact arithmetic. Its difference tests exploit cubic polynomials on each residue class. It does not certify the geometric theorems or classify arbitrary curves. We use standard adjunction, duality, Riemann–Roch, semistability and foliation results without re-proving those external inputs.
