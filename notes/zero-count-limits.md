# What a global zero count must use

27 December 2026 · AI-assisted research note · Unrefereed

The [zero-counting draft](zero-counting.md) asks for a curve-independent proof that, on a curve of genus at most one with common support and edgeless leading data, at least one of the sixteen tests has $\#\operatorname{Supp}(D_F+D_G)>24n$. Since every square norm forces $\#\operatorname{Supp}(D_F+D_G)\le24n$, such a proof would exclude the curve. This note records three results bearing on that program.

* **One test is sharp in genus one.** An explicit elliptic curve and its unramified covers satisfy one unit test with the full six-direction boundary structure, and attain $\#\operatorname{Supp}(D_F+D_G)=24n$ for every $n$. No argument that uses a single test can give the strict inequality in genus one.
* **Where a single test sits.** For one test the strict inequality is an instance of the function-field Vojta conjecture with a margin linear in $n$, off an exceptional set that contains the curve above. Unconditional hyperbolicity results give bounds of the right shape but not the constant that is needed.
* **A reciprocity constraint.** Weil reciprocity applied to the same divisors gives a new global restriction on the leading data. It does not exclude the order-35 example of the [boundary draft](boundary-ties.tex).

The open problem is therefore **simultaneous**: each test can satisfy its bound, even with equality, and a proof must show that the sixteen bounds cannot hold together on one curve of low genus.

## 1. One test is sharp in genus one

Fix a unit triple $T=\{i,j,k\}$ and signs $\sigma$, with $c_t=\lambda_t\sigma_t=\pm1$. Choose fourth roots $x,y$ of $(c_i/c_k)W_i^{\sigma_i}/W_k^{\sigma_k}$ and $(c_j/c_k)W_j^{\sigma_j}/W_k^{\sigma_k}$, scaling the lifted-cover roots by eighth roots of unity. Then

$$
 \frac{F}{c_kW_k^{\sigma_k}}=1+x^4+y^4,\qquad
 \frac{G\,W_k^{\sigma_k}}{c_k}=1+x^{-4}+y^{-4}.
$$

At a mark with pattern $\epsilon_t=\sigma_t s_t$ the orders of $x,y$ are $\tfrac12(\epsilon_i-\epsilon_k)$ and $\tfrac12(\epsilon_j-\epsilon_k)$. The twelve non-aligned rows therefore give $2n$ marks in each of the six hexagon directions $(1,0),(1,1),(0,1),(-1,0),(-1,-1),(0,-1)$. The $4n$ aligned and anti-aligned marks map into the torus. Without edges or aligned cancellation, $D_F$ is exactly the zero divisor of $1+x^4+y^4$ off the boundary marks, and likewise for $D_G$.

**Theorem 1.** Let $E$ be the closure in $\mathbf P^1\times\mathbf P^1$ of $(1+x+y)(x+y+xy)=2xy$.

1. $E$ is smooth of genus one. It meets the toric boundary in six points, one in each hexagon direction. At each the vanishing coordinates have simple zeros or poles and the remaining coordinate is a unit.
2. On $E$,
   $$
   (1+x^4+y^4)(1+x^{-4}+y^{-4})=2\left(\frac{z^2-4z+8}{z}\right)^2,\qquad z=\frac{(1+x+y)^3}{xy}.
   $$
3. The two factors have the same twelve simple zeros on $E$, where $x^4$ and $y^4$ are the two primitive cube roots of unity, and their ratio is $(xy(1+x+y))^2/2$.
4. No boundary cancellation occurs: at each of the six boundary points the tied terms of $F$ or $G$ add to twice a monomial.
5. For every even $e=2n$ and every unramified cover $E_e\to E$ of degree $e$, the pulled-back coordinates satisfy the test over $\overline{\mathbf Q}$ with $2n$ marks in each direction, and
   $$
   \#\operatorname{Supp}(D_F+D_G)=12e=24n .
   $$

*Proof.* The curve has bidegree $(2,2)$, and the verifier checks smoothness in all four charts, so adjunction gives genus one. On $x=0$ the equation becomes $y(y+1)=0$, and symmetrically for the other boundary lines, giving the six points. The local claims in (1) follow from nonvanishing partial derivatives in the boundary charts. Items (2) and (3) are polynomial identities modulo the equation of $E$. The twelve zeros lie over the roots of $(x^2+x+1)(x^4-x^2+1)$, two over each, with transversal intersection. Item (4) follows by evaluating the tied terms along each branch: at $(0,0)$ and $(\infty,\infty)$ the branch has $y/x\to-1$. For (5), an unramified map preserves orders at the boundary and multiplicities of zeros. $\square$

The curve $E$ is the level-two curve of [norm-curves §1](norm-curves.md#1-a-family-of-genus-13-curves), where it was excluded for prime configurations by a dyadic argument. Over $\mathbf Q(\mathrm i)$ the norm is twice a square, and $2$ is not a square there, so here $E$ is only a geometric witness. Every hypothesis visible on the two-dimensional torus of one test holds on $E_e$: genus one, transversal marks in the six directions, fourth roots, no boundary cancellation, and a square norm. The bound of the zero-counting draft is attained, with every zero shared between $F$ and $G$.

**Consequence.** A proof of the strict inequality must use at least two of the sixteen tests, or data invisible on one test's torus, such as the aligned marks, the remaining coordinate or the arithmetic of the residue fields. In genus zero the example does not apply.

## 2. Where a single test sits

Let $S$ be the toric del Pezzo surface of degree six, whose fan is the hexagon above, and $B=F_4+F'\in|-4K_S|$ the closure of the two factors. Here $F_4$ is the Fermat quartic and $F'$ its transform by inversion, as in [norm-curves §2](norm-curves.md#2-a-conditional-reduction-to-finitely-many-curves). Let $\pi:V\to S$ be the double cover branched along $B$, with boundary $\partial_V=\pi^{-1}(\partial S)$. Since $K_S+\partial S=0$,

$$
 K_V+\partial_V=\pi^*(-2K_S).
$$

A curve of genus $g$ with the boundary structure of §1 pushes forward to the class $2n(-K_S)$, because it meets each of the six boundary curves in $2n$ points. The square norm lifts it to $V$. If the lift is birational onto its image $\widetilde C$, then $(K_V+\partial_V)\cdot\widetilde C=24n$, while $\widetilde C$ meets $\partial_V$ in $12n$ points.

* **Vojta's prediction.** The function-field form of Vojta's conjecture with truncated counting functions, as discussed in the introduction of [Capuano–Turchet](https://arxiv.org/abs/1911.07562), gives for each $\epsilon>0$ a proper closed $Z\subset V$ off which $(K_V+\partial_V)\cdot\widetilde C\le 2g-2+\#(\widetilde C\cap\partial_V)+\epsilon\deg\widetilde C+O_\epsilon(1)$. For our curves this reads $24n\le12n+2g-2+O(\epsilon n)+O(1)$, false for small $\epsilon$ and large $n$. Conditionally, one test already confines all large configurations to curves in $Z$. Theorem 1 shows that $Z$ contains $E$.
* **Bogomolov's method does not reach it.** The orbifold pair $(S,\partial S+\tfrac12B)$ has $c_1^2=(-2K_S)^2=24$. Its orbifold Euler number is $e(T\setminus B)+\tfrac12e(B^\circ\setminus\mathrm{nodes})+\tfrac14\cdot32=64-48+8=24$. Here $B^\circ=B\cap T$ consists of two genus-three curves, each meeting the boundary in twelve points, joined at 32 transverse nodes. Thus $c_1^2=c_2$. At this borderline the Riemann–Roch lower bound for orbifold symmetric differentials, the first step of Bogomolov's argument, gives nothing.
* **Known hyperbolicity has the wrong constant.** [Corvaja–Zannier (2013)](https://doi.org/10.4310/jdg/1361844938) and [Capuano–Turchet (2021)](https://doi.org/10.1007/s40879-021-00502-8) prove bounds $\deg\le C\max\{1,\chi_S\}$ for integral curves on ramified covers of $\mathbf G_m^2$, with hypotheses on the branch locus at the torus-fixed points. A linear bound is consistent with our curves, for which degree and Euler characteristic are both proportional to $n$. Measured by $K_V+\partial_V$, a contradiction needs a constant below $2$.

So even one test asks for a sharp-constant hyperbolicity statement, and in genus one no single test can supply it. Summing, the squares force $\sum_{\text{tests}}\#\operatorname{Supp}(D_F+D_G)\le384n$. Since Theorem 1 lets a single summand equal $24n$, a proof must bound the sum, or some other combination of the tests, from below.

## 3. A reciprocity constraint

Work over $K=\mathbf Q(\mathrm i)$ on a smooth projective curve $Y$ carrying the lifted structure: common support at closed marks with sign rows, all sixteen radicands squares and all signed fourth roots present. For a mark $P$ write $V_t(P)=s_t(P)U_t(P)$ as in the boundary draft.

**Lemma 2.** Fix a test $(\lambda,\sigma)$ with support $T$ and suppose there is no edge and no aligned cancellation at the marks. Let $\operatorname{lead}_PF$ be the leading coefficient of $F$ for a uniformizer at $P$. Then modulo $K(P)^{\times2}$,

$$
 \operatorname{lead}_PF\equiv
 \begin{cases}
 \lambda_{t_P} & P\text{ non-aligned},\\
 \sum_{t\in T}\lambda_t/V_t(P) & P\text{ aligned},\\
 \sum_{t\in T}\lambda_tV_t(P) & P\text{ anti-aligned}.
 \end{cases}
$$

Here $t_P$ is the flipped slot at a one-flip mark and the aligned slot at a two-flip mark. For every $h\in K(Y)^\times$ supported on the marks, Weil reciprocity gives

$$
 \prod_P \mathrm N_{K(P)/K}\bigl((F,h)_P\bigr)
 \equiv\prod_{\rho\ \text{interior}} \mathrm N_{K(\rho)/K}\bigl(h(\rho)\bigr)^{\operatorname{ord}_\rho F}
 \pmod{K^{\times2}},
$$

with $(F,h)_P\equiv(\operatorname{lead}_PF)^{\operatorname{ord}_Ph}$ because every $\operatorname{ord}_PF$ is even.

*Proof.* Recall that $-1$ is a square in $K$. At a one-flip mark the dominant term is $c_tW_t^{\sigma_t}$, and $W_t$ is a square. At a two-flip mark the leading coefficient is $-(\lambda_jV_j+\lambda_kV_k)$ times a square, and the one-flip test at that row makes $\lambda_t(\lambda_jV_j+\lambda_kV_k)$ a square. At aligned and anti-aligned marks the common power of $W_1^{s_1}$ is a square. The displayed identity is Weil reciprocity for the tame symbol, summed with norms over closed points. Interior points contribute $h(\rho)^{\operatorname{ord}_\rho F}$ up to sign. $\square$

**Corollary 3.** Keep the hypotheses of Lemma 2. Suppose also that each oriented row is one closed point $P_s$ of degree $n$ with residue field $M_s$, and coefficient conjugation sends $Z_j$ to $Z_j^{-1}$, as in the lifted problem. Fix $\lambda$ and a row $s$, and put $x_s=\sum_{t\in T}\lambda_tV_t(P_s)$. Let $F,G$ be the factors of the test with $\sigma=s|_T$, for which $s$ is aligned. If $F$ and $G$ have no common zero of odd order, then

$$
 \mathrm N_{M_s/\mathbf Q}(x_s)\in\mathbf Q^{\times2}.
$$

*Proof.* Let $l'$ be the slot outside $T$ and $i\in T$. Take $h=\xi$, the chosen fourth root of $W_i^{\varepsilon}/W_{l'}^{\delta}$, with $\operatorname{ord}\xi=\tfrac12(\varepsilon s_i-\delta s_{l'})$. Choose $\varepsilon,\delta$ so that, among the four aligned and anti-aligned rows, $\operatorname{ord}\xi$ is odd exactly on $s$ and $-s$. At a non-aligned mark with odd $\operatorname{ord}\xi$ the symbol contributes $\lambda_{t_P}^{\,n}$. These multiply to a square: for a weighted triple the weight-two slot is $t_P$ at exactly two such rows, giving $2^{2n}$. Interior points contribute squares, because the hypothesis and $FG=w^2$ make every interior order of $F$ even. The aligned test gives $\sum\lambda/V\equiv\sum\lambda V$. Conjugation gives $x_{-s}=-\overline{x_s}$, so the product of the two norms is $(-1)^n\,\mathrm N_{M_s/\mathbf Q}(x_s)$. Hence $\mathrm N_{M_s/\mathbf Q}(x_s)\in K^{\times2}$. It is positive, being a norm from the imaginary quadratic field $K$, so it is a rational square. $\square$

**Limitation.** $\mathrm N_{M_s/\mathbf Q}(x_s)=\mathrm N_{K(x_s)/\mathbf Q}(x_s)^{[M_s:K(x_s)]}$ is automatically a square when $[M_s:K(x_s)]$ is even. For the order-35 data, $M_s$ contains $K(\zeta_{35})$ and square roots of tests that are not squares there. Reduction at 5 shows that only 7 to 9 of the sixteen tests are squares in $\mathbf F_{5^6}$, so $[M_s:K(\zeta_{35})]$ is even and the corollary is vacuous for that example. It has content when the residue field is generated by the leading data over an odd-degree extension.

## 4. Reproduction and next steps

From the repository root, with Python 3 and SymPy:

```sh
python3 -B code/check_single_test.py
python3 -B code/check_weil_reciprocity.py
```

The first verifies Theorem 1 exactly: the identity modulo the curve, smoothness, the boundary directions and the twelve transversal common zeros. The second checks the tame-symbol bookkeeping behind Lemma 2 in exact Gaussian arithmetic. On two random genus-zero configurations with sixteen marks it confirms the full reciprocity identity for all sixteen tests and eight functions $h$, 256 identities in all, including the parity rule for $\operatorname{ord}\xi$ on the aligned rows. It also checks the parity and weight counts used for Corollary 3, for all 192 choices of test, slot and exponents.

* **Exceptional curves of one test.** Classify the curves of genus at most one with the six-direction boundary structure on $V$. $E$ is one, and the weighted tests have their own analogues. Under Vojta for single tests, this would reduce the low-genus problem to these classes and bounded $n$.
* **Two tests at once.** Show that a curve on which one test is extremal, for instance a cover of $E$ in that test's coordinates, cannot carry a second test within the bound. On $E$ the zeros sit over the special points where $x^4,y^4$ are cube roots of unity, which gives a concrete starting point.

[Disconnected reductions at five](disconnected-reductions.md) · [Audit](../audits/boundary-ties.md)
