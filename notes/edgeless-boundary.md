# An edgeless boundary with full support

26 December 2026 · AI-assisted research note · Unrefereed

**Theorem.** On the [lifted cover of the sixteen norms](norm-curves.md#2-a-conditional-reduction-to-finitely-many-curves) there is a geometrically integral curve over $\mathbf Q$ with a rational point having all the following properties on its smooth projective model after extension to $K=\mathbf Q(\mathrm i)$.

* The entire support of the four coordinate divisors consists of sixteen closed points, one for each oriented sign row, with all orders equal to $1$ or $-1$.
* Every residue degree is $2^{16}=65536$. None of the residue fields contains $\sqrt2$.
* Every [cancellation graph](cubic-boundary.md#5-a-restriction-in-every-degree-for-curves-carrying-prime-values) is empty.

The genus is at least 212993. Thus the common-support and common-degree constraints and all sixteen norm equations together are insufficient for a degree-independent exclusion on curves of arbitrary genus. The genus bound is essential to interpretation. This example supplies no infinite sequence of prime configurations and no magic square.

## Construction

Order the eight sign rows $s_m=(1,\pm1,\pm1,\pm1)$ lexicographically with plus before minus, $1\le m\le8$. On the parameter line put
$$
 R_m=\frac{u-m\mathrm i}{u+m\mathrm i},\qquad
 Z_j=\prod_m R_m^{s_{mj}},\qquad W_j=Z_j^2.
$$
All phases have norm one under coefficient conjugation. Use the products of $R_m$ with integer exponents $(\epsilon s_{mj}-\delta s_{mk})/2$ for the required fourth roots of $W_j^\epsilon/W_k^\delta$. Adjoin the sixteen length roots over $\mathbf Q(u)$. The radicands are
$$
 L_{\lambda,\sigma}=
 \left(\sum c_j W_j^{\sigma_j}\right)
 \left(\sum c_j W_j^{-\sigma_j}\right),\qquad c_j=\lambda_j\sigma_j
$$
for the [four triples](simultaneous-norms.md#1-the-tests), with signs modulo common negation. They are rational over $\mathbf Q$.

At infinity, $W_j=1-4\mathrm i\sum_m m s_{mj}/u+O(u^{-2})$. If $\sum c_j\ne0$ the constant term of $L$ is its square. Otherwise its leading term is $16(\sum_m m\,\lambda\cdot s_m)^2/u^2$. The four moments in order $+,-,u,v$ are $-28,-56,84,-28$. Thus every quadratic splits in $\mathbf Q((1/u))$, giving a rational place and geometric integrality of the resulting function field.

## Local calculation and certificate

At $u=m\mathrm i$ write $s=s_m$. Then the four residues are
$$
 U_j=\operatorname{res}\frac{W_1}{W_j^{s_j}}
     =\prod_{\ell:\ s_{\ell j}\ne s_j}
       \left(\frac{m-\ell}{m+\ell}\right)^4,
 \qquad V_j=s_jU_j .
$$
For every triple take the following four rational numbers, the first type for each choice of flipped slot $i$ in that triple:
$$
 \lambda_i(\lambda_j V_j+\lambda_k V_k),\qquad
 \left(\sum_j\lambda_j V_j\right)\left(\sum_j\lambda_j/V_j\right).
$$
The first type is the leading squareclass by [the one-flip calculation](norm-curves.md#3-the-four-triples-rule-out-linear-and-quadratic-boundary-points). The second comes from the aligned signs after the common powers cancel.

**Exact finite calculation.** For each $m$ all sixteen numbers are nonzero, and together with 2 they have squareclass rank 17 over $K$. The [standard-library verifier](../code/check_edgeless.py) checks the formulas against direct Laurent coefficients. Here is also a short reproducible specification of a rank certificate. For every number $a/b$ use the column $|ab|$. At each prime $q\equiv1\bmod4$ through 337 dividing no column, form the bit row of Legendre nonsquares of the seventeen columns. Binary elimination gives rank 17 for each mark. The last prime needed, in order of $m$, is
$$
 281,\ 281,\ 293,\ 293,\ 277,\ 257,\ 281,\ 337 .
$$
These are valid characters on the generated subgroup since $q$ splits in $K$ and all generators are units there. The code independently verifies the ranks with valuation parities.

## Passage to the lifted image

All orders of the radicands at a mark are even, being zero or $-4$. Over the completed local field the extension is therefore unramified of residue degree $2^{16}$ by the independent squareclasses and Hensel lifting. The extra column excludes $\sqrt2$. Since the total extension degree is at most $2^{16}$, equality holds, with one place above the mark. Conjugation gives the same conclusion at the negative marks. The supports of the $R_m$ exhaust all possible zeros and poles.

There is no loss on passage to the image. Already on the parameter line the tuple of the four $Z_j$ generates $K(u)$. Indeed above the image on the normalized intermediate curve of any one marked place, every place would have the same oriented sign row since the orders are primitive. There is only one such mark, it is rational over $K$, and the ramification index is one. The degree formula gives degree one. Adjoining the lengths now recovers the full field. This also proves birationality over $\mathbf Q$.

Geometrically the cover of the line has group $(\mathbf Z/2)^{16}$ since the field is geometrically integral. All nontrivial inertia groups have order two. They generate the group since the line has no nontrivial connected unramified covers. The branch generators have product one, so there are at least seventeen branch values. Riemann–Hurwitz gives
$$
 g\ge1+2^{16}(17-4)/4=212993.
$$

[Quartic restrictions and sharp degree-eight family](quartic-rows.md) · [Audit and priority](../audits/quartic-rows.md)
