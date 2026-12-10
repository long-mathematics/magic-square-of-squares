# Carlson’s classification of curves on the magic-square surface

**Independent audit · 8 December 2026.** The genus-zero argument survived the checks below. For genus at most one, we independently verified the regularity calculation and reproduced the upper bound at a different prime. For the lower bound we reduced the number of slopes needed to 305 and recomputed both the shorter certificate and the original 544-slope calculation from the tensor data. We found no fatal gap in the steps reviewed.

## Scope and sources

- **R** is Drew Carlson’s [*Rational curves on the surface of 3 × 3 magic squares of squares*](https://aixiv.online/pdf/2612.00004), manuscript dated 6 December. Theorem 1.1 credits Dzoba with the genus-zero classification.
- **G** is Carlson’s [*Curves of genus at most one on the surface of 3 × 3 magic squares of squares*](https://aixiv.online/abs/2612.02329), [7 December revision](https://aixiv.online/pdf/2612.02329). The classification is Theorem 1.1. The arithmetic conclusions are Corollaries 1.2 and 1.3.

Write $V$ for the projective surface of the nine square roots. Their squares are $E+i\alpha+j\beta$, with $i,j$ running from $-1$ to $1$. The proposed classification counts **128 conics and 16 genus-one curves on $V$**. Resolving the 256 nodes introduces **256 additional rational curves**. The conics have repeated entries, the genus-one curves have zero center and the exceptional curves contract to points. These counts give 144 on the original surface and 400 on the resolution. Neither paper establishes a count of 368 distinct low-genus curves.

## Testing the genus-zero proof

**Regularity at the nodes.** One risk in R §§3–4 is that checking the smooth locus could miss poles on exceptional curves. There is a separate check using G’s first tensor. Substituting $(E,\alpha,\beta)=(x+y,y-x,2)$ and $(dx,dy)=(1,u)$ into R (2), we verified that $(x+y)^6 N_1$ is proportional over the rationals to $(D\widetilde N)^6$, in G’s notation. The regularity calculation below checks $N_1$ with its denominator on the resolution. A pole of the quartic tensor would give a pole in its sixth power. In a local frame over a discrete valuation ring, a primitive polynomial in the symmetric algebra remains nonzero modulo the uniformizer when raised to the sixth power. Thus this checks the quartic independently of R’s local-order argument, using the tensor data of G.

**Missing branches of the first integral.** In R §§5.2–5.3 set $p=db/da$ and $u=ap-b$. Direct expansion and differentiation give

$$
F=2apu(p^2-1)+(u^2-1)(u^2-3p^2),\qquad
(\partial_p+a\partial_u)\frac{p(p^2-u^2)}{u^2-1}=-\frac{F}{(u^2-1)^2}.
$$

The denominator cannot vanish identically on a nonlinear branch. Otherwise $u'=ap'=0$ and characteristic zero forces a line. Vertical lines and the line at infinity must be tested separately, as in Lemma 5.2. For a nonlinear curve $p$ varies, so the map to a smooth cubic in the pencil is nonconstant. Riemann–Hurwitz precludes rational normalization. At the two reducible fibers with a conic component, the dual conics each touch six branch lines. The other three lines give six odd intersections, of parity rank three, hence genus five upstairs. We checked the identities and tangency counts in code. This explains why finding rational integral curves in the plane alone does not give rational curves on the surface.

## Testing the genus-one proof

**Regularity and tangent directions.** We expanded all nine pinned integer tensors and checked the divisorial inequalities of G Proposition 3.1 and Appendix A. The program verifies both symmetries before using them to reduce the 18 divisors to 12 checks per tensor. It uses polynomial substitutions in blow-up charts, retaining cancellations across differential coefficients. Every minimum was zero. In Lemma 3.3, at vertical tangents the change $w=1/u$ supplies powers $24,25,22$ in the determinant after subtracting a multiple of the first row. Their sum is 71. Treating the minors as degree-72 forms would introduce a spurious root at infinity.

**Upper bound.** We rebuilt the three determinants from the seeded matrices of G §8.2. At slope $-2$ we used the independent prime $998244353$ and a length-$`65536`$ number-theoretic transform. Evaluating at $3$ times each root of unity avoids leading-coefficient drops, which the code checks at every evaluation. The interpolation is exact since the formal resultant degree is at most $2\cdot71\cdot233=33086$. Each interpolated resultant has degree 30164. Their affine gcd has degree 24262. Adding the common multiplicity $33086-30164=2922$ at infinity gives **27184**, as in Computation 4.9. Specialization can introduce extra common factors. The direction of Lemma 4.4 is therefore essential. A primitive homogeneous common divisor retains its degree because the specialized resultant is nonzero.

**Lower bound.** With the general multivariate implementation at slopes $-2,7,153$ we obtained all the Newton chains in G Table 1 for each of the three minors over the integers. The code computes the lower convex hull after shifting each center, including the reciprocal direction and the moving center at infinity. Adding the content terms and twice the polygon areas gives

$$
4\cdot 2809+4\cdot 2539+2565+295+5+5+2922=27184.
$$

A single specialized equality would not suffice. A nonspecial component could disappear at that slope. G Lemma 4.7 and Computation 4.8 address this by transferring coefficient vanishing to the generic line. We checked the argument in Proposition 4.11 including the pencil’s base point, which is off all special lines. The argument allows isolated nonspecial points of the projected rank locus.

## A shorter certificate for the generic lower bound

The interpolation in G Lemma 4.7 can use **305 good slopes** in place of the reported 544. We ran all 305 and separately checked the original 544. Both runs passed. The reduction concerns the interpolation step. The input tensors and the formulas for the local charts remain the paper’s.

For a moving special point write $x_0=P/Q$ and $y_0=R/Q$. All three polynomials have degree at most one in the slope $c$. Indeed the line $y=c(x-2)+5$ meets a fixed line $y=mx+d$ at $x_0=(2c+d-5)/(c-m)$ and $y_0=mx_0+d$. Use the rescaled local coordinate $e$ given by

$$
x=(P+e)/Q,\qquad y=(R+ce)/Q.
$$

The transformation multiplies the original local parameter by a nonzero scalar over the slope field, so it preserves content and all support exponents. After multiplication by $Q^{233}$ a monomial $x^i y^j$ of total degree at most 233 has slope degree at most 233, since it becomes $(P+e)^i(R+ce)^j Q^{233-i-j}$. A moving direction adds at most 71 after clearing its denominator. Thus the largest degree is 304. The fixed abscissae and the point at infinity retain G’s bounds of 192 and 263. At 305 distinct good slopes all required zero coefficients therefore vanish identically. One reference slope witnesses the nonzero vertices. This deduction uses the **total** plane-degree bound on the minors before restriction, which follows from the three row bounds $78,77,78$.

## Arithmetic extension and limit

Assuming G Theorem 1.1, let $K$ be any number field and restrict to the open set where the nine squares are distinct and nonzero. Every individual geometric curve contains only finitely many such $K$-points. Pass to a finite extension defining the curve and its normalization, apply Faltings in genus at least two and use the classification in lower genus. Singular points add only a finite set. The nonzero condition matters over fields containing $\sqrt{-1}$, where the real-point exclusion in G Proposition 5.4 is unavailable.

Consequently infinitely many admissible points over a fixed number field would have to be Zariski dense. No height bound or nonexistence statement follows. Another small extension uses the branch counts alone. On **any** non-cell line, the incident groups partition nine forms into $b$ blocks of size at most three. Their parity rank modulo the all-ones vector is $b-1$. Thus $g=1+2^{b-3}(b-4)$, so a lift of a line cannot have genus two, three or four. The same argument with eight remaining forms applies on cell lines. For lines through an actual solution, [parity strengthens this genus bound to 49](../notes/lines-through-solutions.md). This does not constrain higher-degree plane images.

## Reproduction

The [audit script](../code/audit_carlson_curves.py) uses only the [pinned upstream tensor data](https://raw.githubusercontent.com/drew2apps/magic-square-of-squares-lean/5322aec9036da2e8e88cdb1e300ac5bc059c0f1d/experiments/curves_on_the_surface/round17/round17_tensor_scan/new24_exact.json) from G §8.2. It checks the SHA-256 digest before parsing. With Python 3.13, python-flint 0.9.0 and NumPy 2.5.5, run from the repository root after saving the linked file locally.

```sh
python code/audit_carlson_curves.py new24_exact.json
```

The default run uses three slopes. To run just the reference slope, append `--slopes -2`. The script does not use Carlson’s resultant outputs or archived slope records. It does not replay the Lean files or certify every step of either paper.


### Independent sweep and checks against the supplement

[The sweep program](../code/check_pencil.py) uses the same independently rebuilt minors as the audit script. Run it with the same tensor file. Adjust the process count to match local resources.

~~~sh
python code/check_pencil.py new24_exact.json --jobs 4
python code/check_pencil.py new24_exact.json --original --jobs 4
~~~

The first command uses 193 slopes for constant abscissae, 234 for moving points with constant directions, 305 for moving directions and 264 at infinity. The second uses the original counts 240, 473, 544 and 311. In each case the slopes are the eligible integers in the paper's order. Slopes with colliding points are removed by computing the abscissae, not by copying the exclusion list.

For each minor the script shifts the polynomial one coordinate at a time over the integers. For each local exponent in the base coordinate, only the smallest exponent of the direction coordinate with a nonzero coefficient can affect the lower Newton boundary. The check retains all base exponents up to and including the predicted horizontal intercept plus the content. Terms farther right cannot affect the boundary once the intercept is witnessed. At infinity the substitution in the direction variable is the sum of a constant and a multiple of the reversed base variable. Homogeneous slices give the latter shift without lowering any base exponent. The code checks the actual hull against every listed vertex and recomputes twice its area. The equality of the three chains at each center implies the same boundary for each pairwise union.

As an additional check, we reran the [author's supplement](https://github.com/drew2apps/magic-square-of-squares-lean/tree/e0b37ddd8f8e8353c0dac4898ad3455e600e99b5/experiments/curves_on_the_surface/genus1_classification/G1E_supplement) at slopes $-2$ and $-5$ with primes 67108763 and 67108859 respectively. Both upper and lower calculations returned 27184 and the affine gcd had no residual factor outside the listed points. The supplementary regularity and symmetry checks also passed.

**Negative control.** At the expressly excluded slope $3$, the points $x=0$ and $y=-1$ coincide. The supplement's diagnostic sum counts the same multiplicity 5390 twice and reports a negative residual degree. This is an input-domain issue, not a counterexample to the theorem. It illustrates why the general-position condition is necessary. The sweep script excludes this slope before testing.
