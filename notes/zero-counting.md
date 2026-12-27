# Zero counting for the sixteen Gaussian norms

26 December 2026 · AI-assisted research draft · Unrefereed

The [boundary note](boundary-ties.pdf) gives necessary conditions on a single low-genus curve in degrees of arbitrary size. This companion records a global count, an open inequality and a finite-field calculation that distinguishes pair cancellation from cancellation of a whole triple.

## 1. A necessary bound

Use the setting of [§1 of the boundary note](boundary-ties.tex) over an algebraic closure of the number field. Assume there are $n>0$ geometric marks for each of the sixteen oriented sign rows. At such a mark $P$ the orders of $Z_j$ are $s_j=\pm1$, and $W_j=Z_j^2$. There are no other zeros or poles of these coordinates.

For one coefficient row $\lambda$ and one choice of signs on its three slots, put $c_j=\lambda_j\sigma_j$ and
$$
 F=\sum_j c_j W_j^{\sigma_j},\qquad
 G=\sum_j c_j W_j^{-\sigma_j}.
$$
Use only the three nonzero slots throughout. At every point define
$$
 \mu_P(F)=\operatorname{ord}_P F-
   \min_j \operatorname{ord}_P(W_j^{\sigma_j}),
 \qquad D_F=\sum_P\mu_P(F)[P].
$$
Define $D_G$ by reversing the signs in the powers. Both sums are nonzero functions, since each has a unique lowest-order summand on some row. The divisors are effective, and their definitions include all extra cancellation at the marks.

For $F$ the minimum is $+2$ at $2n$ marks, $-2$ at $14n$ marks, and zero elsewhere. The same counts hold for $G$. Principal divisors have degree zero, so
$$
 \deg D_F=\deg D_G=24n.
$$
Both subtracted minima are even. If $FG$ is square, $D_F+D_G$ has even coefficients everywhere. In particular
$$
 \boxed{\#\operatorname{Supp}(D_F+D_G)\le 24n.}
$$
This holds separately for all sixteen tests. Equality requires multiplicity exactly two at each point of the union. The evenness condition alone need not certify a global square on an elliptic curve.

## 2. A sufficient exclusion still to prove

Work first with the phase functions, common support and signed fourth roots, before requiring $FG$ square. A sufficient result for the edgeless case would be that on every such genus-zero or genus-one curve with edgeless leading data at least one of the sixteen support sizes exceeds $24n$. **This strict inequality is open.** Even one odd coefficient in one combined divisor would suffice to exclude a proposed configuration.

At a mixed-sign mark the minimum is attained by one or two slots. In the second case cancellation in the factor with two polar slots is exactly a graph edge, using $V_j=s_j U_j$ as in the boundary note. Thus on an edgeless row only fully aligned triples can contribute extra boundary multiplicity. Interior common zeros have an independent restriction. Divide by the phase of the distinguished slot, choosing the weight-two slot in a weighted triple, and absorb signs into the two ratios $x,y$. The two equations become
$$
 a+x+y=a+x^{-1}+y^{-1}=0,\qquad a\in\{1,2\}.
$$
They force $xy=1$. For $a=1$ the two values are the primitive cube roots in either order. For $a=2$ they are both $-1$. These describe target values. A global estimate must still control their preimages and repeated zeros of either factor.

## 3. The first residue field beyond the sign test at 5

Suppose all the aligned ratios are units at one place above 5. For genus at most one, with the sixteen directions of common size, [Theorem 5](boundary-ties.pdf) forces some reduced graph to be disconnected. Over $\mathbf F_{25}$ the tests force signs and connectivity. The situation changes over $\mathbf F_{125}$.

Normalize $V_1=1$, set $s_1=1$ by projective reversal, and take $V_j\in s_j(\mathbf F_{125}^{\times})^4$. For each $\lambda$ test the three flipped expressions $\lambda_i\sum_{j\ne i}\lambda_j V_j$ and the aligned product
$$
 \left(\sum_j\lambda_j V_j\right)\left(\sum_j\lambda_j/V_j\right)
$$
for squareness, allowing zero. The counts are of tuples, before quotienting by Frobenius. They omit choices of roots.

| Oriented representatives | Surviving tuples per representative | Sole vanishing sum in the three cases with just one |
| --- | ---: | --- |
| $++++,\ +++-,\ +-++,\ +--+$ | 0 | — |
| $++-+,\ ++--$ | 6 | $-V_1+V_2+V_4$ |
| $+-+-,\ +---$ | 6 | $-V_1-V_2+V_3$ |

All 24 surviving graphs are edgeless. For each nonempty row, three tuples have just the indicated vanishing sum and three have all four sums $\sum_j\lambda_j V_j$ zero. None of the reciprocal sums vanishes. This calculation concerns leading data over the finite field. Whether the zeros lift with the required orders is a further condition.

The [verifier](../code/check_zero_counting.py) uses the irreducible cubic $t^3+t+1$ over $\mathbf F_5$. It also checks the sign counts in §1 and the distinct squares used in the order-35 example of the boundary note. [Reproduction and proof checks](../audits/boundary-ties.md)
