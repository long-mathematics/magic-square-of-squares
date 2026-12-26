# Equations for the two remaining rank cases

26 December 2026 · AI-assisted working note, unrefereed

See also [the eight-point rank bound](eight-marks.md) and [the elementary Gaussian gcd estimates](gaussian-gcd.md). The other companion notes give [mixed-rank divisibility](mixed-collision.md) and [a restriction on the prime powers of the center](gaussian-section.md). We give the equations behind the height consequences here. The counting theorem in §3 uses a curve estimate and does not require a height theorem for surfaces or the plane Mordell bound. The quantitative height conclusions in §4 state exactly which additional input is used.

Use coefficient order $X_{ij}^2=e^2+i u+j v$ with $i,j\in\{-1,0,1\}$. The roots are primitive positive integers. We may take $u,v>0$. Put $H=\log e$, $r=u/e^2$, $s=v/e^2$, $D=(r,s,r+s,r-s)$. Use $x_j,y_j$ for the opposite roots at offsets $\pm D_j$, indexed from 1 to 4, and set

$$
 z_j=\frac{x_j+y_j+\mathrm i(x_j-y_j)}{2e}.
$$

A **cut** below means a nonzero equation in $r,s$ containing the specified grids. Its zero set can be larger. None of the cuts is asserted to contain every proper grid.

## 1. Gaussian relation

Suppose the Gaussian valuation matrix has rank three. Let $n$ generate its primitive integer kernel and $R=\|n\|_\infty$. Then $z^n\in\mu_4$ by unique factorization. For each $j$, $U_j=z_j^2$ satisfies $U_j^2-2\mathrm i D_j U_j-1=0$. Use the product

$$
 F_n=\prod_{\text{16 choices}}\left(\prod_j U_j^{2n_j}-1\right)
$$

over the two roots of each quadratic. This belongs to $\mathbb Z[\mathrm i][r,s]$. Negation of all $U_j$ identifies the conjugate product with the original, so $F_n\in\mathbb Z[r,s]$. Its total degree and log coefficient one-norm are $O(R)$. Indeed $U_j^{-1}=U_j-2\mathrm i D_j$, and reduction in the squarefree monomial basis after each multiplication increases coefficient one-norm by at most an absolute factor. Equivalently take the determinant of multiplication in the free algebra of rank 16.

The product is nonzero. Over $\mathbb C(r,s)$ the four square roots of $1-D_j^2$ have independent signs because each pair of branch lines is disjoint as a set of factors from the others. If a monomial were identically one, exchanging one pair of roots $U_j,-U_j^{-1}$ at a nonzero coefficient would make a nonconstant $U_j$ torsion. The product vanishes at the grid.

## 2. Elliptic relation

On $E_1:y^2=x^3-x$ write $P_j$ for the points with $x(P_j)=(1+js)/r$, $j=-1,0,1$. In mixed rank choose the dependent direction first. Let $m$ be a primitive relation and $B=\|m\|_\infty$. The marks are nontorsion by [the twist argument](mixed-collision.md). Put $a_j=x([|m_j|]P_j)$ at the active slots. For two active slots take the numerator of $a_i-a_j$. For three take the numerator of

$$
 (a_1a_2+a_2a_3+a_3a_1+1)^2
 -4(a_1+a_2+a_3)a_1a_2a_3 ,
$$

where here $a_1,a_2,a_3$ enumerate the three active abscissas. This is the usual third summation polynomial for $E_1$, obtained by intersecting a line $y=h x+k$ with the cubic and eliminating $h,k$. It vanishes precisely when a choice of signs sums to zero. In fact the elementary symmetric functions of the three roots give $h^2$, $-1-2hk$, $k^2$ respectively. This handles repeated roots by tangency.

Neither formula vanishes identically. Over the plane the three ordinate square classes are independent by their distinct cell factors, each of which occurs in just one numerator $(1+js)((1+js)^2-r^2)$. An identity gives one signed relation at the generic point. Changing just one ordinate sign would force a nonzero multiple of a nonconstant point to vanish. Denominators can be taken from the ordinary multiplication formula, which has no pole at the given nontorsion points.

The degrees and log coefficient one-norms after clearing denominators are $O(B^2)$. For details, on $E_1$ use $x([b]P)=x-\psi_{b-1}\psi_{b+1}/\psi_b^2$. The division polynomials have $x$-degree $O(b^2)$ after reducing $y^2=x^3-x$, with at most a factor of $y$ remaining. The same quadratic bound holds for log one-norm. In the odd recursion the two products have four indices of the form $(k+2,k,k,k)$ and $(k-1,k+1,k+1,k+1)$ for $b=2k+1$. In the even recursion the indices are $(k,k+2,k-1,k-1)$ and $(k,k-2,k+1,k+1)$ for $b=2k$, with a division by $2y$. In each even product one can remove a factor $y$ before reducing the others. Reducing and subtracting costs an absolute additive constant in log one-norm. The maximum child index is at most $b/2+2$, so the recursion for a majorant has branching four and depth $\log_2 b+O(1)$ upon stopping at $b\le8$. The final substitutions of linear forms preserve these bounds.

For reference, the elliptic and toric cuts are individual instances of a common construction. To cover bounded coefficient boxes multiply the finitely many cuts, optionally also over signed permutations of $r,s$. The latter product lies in $\mathbb Z[r^2+s^2,r^2s^2]$ and is nonzero. Weighted degree with weights 1 and 2 is $O(B^5)$ for the elliptic box and $O(R^5)$ for the Gaussian box, by summing degrees. Multiplication by $rs$ includes both degenerate axes. Over the rationals, the remaining possible repeated-entry lines have no nonzero points with all entries squares, by four squares in arithmetic progression. This is the symmetry reduction of [Long, Theorem 1.1](https://hexagonmath.org/2612.01455v1) applied only to the covered subset. No bounded coefficient box is known to suffice from this construction alone.

## 3. Counting all Gaussian-rank-three grids with unrestricted step classes

Let $N_3(X,T)$ count primitive proper grids with $e\le X$, Gaussian rank three and $R\ge T$, for $X\ge2,\ T\ge1$. Up to an absolute constant, counting the eight symmetries separately makes no difference. Assuming Carlson's low-genus classification, we obtain

$$
 N_3(X,T) \ll 1+(1+\log X)^{24}
 X^{(2/3)(6/T)^{1/3}},
 \qquad N_3(X,1)\ll_\epsilon X^\epsilon.
$$

The constant term allows a fixed finite exceptional set. Before invoking Carlson and Faltings the same tail bound holds **off a fixed finite union of explicit curves**, with no height conjecture.

Indeed, $R\le6(\log_2 X)^3$ by three independent valuation rows and their signed minors, since each exponent has magnitude at most $v_p(e)$. There are $O((1+\log X)^{12})$ possible rows $n$. On the geometrically integral signed surface $V\subset\mathbf P^8$ of degree 64, the equation $z^n=\eta$ for a fourth root of unity cuts curves of total degree at most $64\|n\|_1$. Clear with $e^{\|n\|_1}$ and use the conjugate linear numerator for negative powers. Nonconstancy follows from §1. We only count components meeting the open set of nonzero distinct entries.

On the normalization of such a geometric curve $C$ of degree $d$, take the rows $(\operatorname{ord}_P z_j)_j$. Their maximum absolute norms sum to at most $d$. In fact, both $z_j$ and its inverse have linear numerator and denominator $e$, whose zero divisor has degree $d$. If these rows have rank three, any independent triple gives

$$
 R\le 6(d/3)^3
$$

by minors and the arithmetic-geometric mean. They cannot have rank four since $n$ kills them.

If the order rank is at most two, two independent integral rows $a,b$ give characters constant on $C$. Their logarithmic differentials both kill its generic tangent. Their wedge on the surface is nonzero. Indeed in the chart $e=1$, $d\log z_j=\mathrm i\,dD_j/(2x_jy_j)$. Clearing the denominators gives a quartic

$$
 \sum_{i<j}(a_i b_j-a_j b_i)
 \det(\nabla D_i,\nabla D_j)\prod_{k\ne i,j} x_k y_k .
$$

The six terms have different root-sign characters, and every displayed determinant is nonzero. The chart is étale over $(r,s)$ away from the zero entries. Hence $C$ lies in a proper quartic section and $d\le256$. Now all order rows have entries in $[-256,256]$. There are finitely many possible row spaces, so choosing one annihilating pair per space gives a **fixed** finite list of quartics. This last step matters because the initial pair could depend on the curve.

For the other components, [Castryck, Cluckers, Dittmann and Nguyen, Theorem 2](https://arxiv.org/abs/1904.13109) bounds the rational points on a rationally defined integral curve by $O(d^4(\sqrt2 X)^{2/d})$, since the primitive roots have maximum at most $\sqrt2 X$. A geometric curve with a distinct Galois conjugate contributes at most $d^2$ by Bézout. Summing fourth powers costs at most $O((1+\log X)^{12})$ per relation. This proves the tail estimate off the fixed union.

On any fixed proper curve section there are only finitely many primitive proper grids by [Carlson, Theorem 1.1](https://aixiv.online/abs/2612.02329v2) and Faltings on normalizations, allowing also the finite singular loci. This handles the quartics and any bounded list of relations. For the second bound fix $T$ large in terms of $\epsilon$, absorb the logarithm, and use the fixed-list argument below $T$. No bound on either squarefree spacing kernel is imposed.

## 4. Quantitative use of the plane Mordell input

The following deductions assume Carlson's classification and the **plane curve** height inequality quoted by [Lavault, §8](https://hexagonmath.org/pdf/2612.08411v1), for rational points over $\mathbb Q$. Explicitly, for an absolutely irreducible plane curve of degree $\delta$, logarithmic coefficient height $\eta$, geometric genus at least two and nonconstant first coordinate, use

$$
 h(x)\le (15\delta)^{2\cdot10^8}\eta+(15\delta)^L,
 \qquad L=10^{15}.
$$

One may instead use his looser statement (M) in §2.2 with $L=4\cdot10^{16}$, replacing the first exponent by $2\cdot10^9$ and $\eta$ by $1+\eta$. We do not use the surface non-density input (BL) for these deductions.

In the notation of the [projection lemma in our earlier note](tower-bound.tex) (section “Keeping the genus in a plane projection”), homogenize the cut in the entry plane. Let $D_0$ bound its degree, $h_0$ its log one-norm and $N=256D_0$. The vector $(e^2,u,v)$ is primitive. The lemma either bounds $2\log\max X_{ij}$ by $N^{50}(1+h_0)$ or gives a rational plane model of degree at most $N$ with coefficient height at most $N^{50}(1+h_0)$, and first-coordinate height within that much of $2\log\max X_{ij}$. It lifts the eight root ratios **before** projecting, so the genus estimate applies to the correct curve. A non-rational geometric factor through the rational point is handled by a discriminant zero, in the small-height alternative. Only the genus-at-least-two part of that lemma is needed.

Consequently, with effective absolute implied constants,

$$
 H\ll B^{2L}\quad\text{in mixed rank},\qquad
 H\ll R^{L}\quad\text{in Gaussian rank three}.
$$

These polynomial bounds cost enormous exponents. They are useful for separating growth regimes and do not yield practical search bounds.

* **Mixed rank.** Put $u=d b^2$ and let $C_u,C_v$ be the products of the three progression gcds of roots in each direction. Put $g_u=b/C_u$. Write $k_p=v_p(e)$ and $a_{pj}=v_p(\gcd(x_j,y_j))$. Set $\Delta=\sum_{p\mid e,j}\min(a_{pj},k_p-a_{pj})\log p$. The [Dzoba mixed estimates, B10](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B10-claude-denom-mixed2-P3-MIX2.md) and [B63](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B63-sol2-denom-s-MIXED-LARGE-RELATIONS.md) give $\Delta+\log(d g_u C_v)\ll H/B$. Together these yield $\Delta+\log(d g_u C_v)\ll H^{1-1/(2L)}$. The separate $H^{2/3}$ estimate for the twelve collision gcds in the companion note needs none of these inputs.
* **Gaussian rank three.** For a prime $p\mid e$ the width is $k_p$ divided by the gcd of the four signed valuations at a Gaussian prime over $p$. If the rows of width at most $K$ span rank three then $R\le6K^3$ by taking their primitive minors. Thus for any $0<\alpha<1/(3L)$, sufficiently large $H$ gives $6H^{3\alpha}<R$. The [section estimate](gaussian-section.md) forces primes of width exceeding $H^\alpha$ to contribute at least $(1/3-\epsilon)H$ for any fixed $\epsilon>0$ outside its exceptions. In particular these primes have $k_p>H^\alpha$ and genuinely intermediate valuations. The [endpoint theorem](rational-points.md) already excludes rank three when every width is one.
* **Counting with a logarithmic saving.** Use dyadic intervals $Y/2<\log e\le Y$ down to a fixed small height. On each interval apply §3 with upper bound $\exp(Y)$ and $T=\max(1,c(Y/2)^{1/L})$, with $c>0$ sufficiently small for the lower bound on $R$. This gives $N_3(X,1)\le \exp(O((1+\log X)^{1-1/(3L)}))$. Likewise [Dzoba B60, S132](https://github.com/dzoba/magic-squares/blob/6d8c412d036a9f320d82308a0896311c30f1a512/squares-of-squares/ancillary/B/B60-sol2-denom-s-MIXED-COEFFICIENT-TAIL-COUNT.md) with center **entry** cutoff $\exp(2Y)$ and the analogous threshold $\max(1,c(Y/2)^{1/(2L)})$ for $B$ on each block gives $\exp(O((1+\log X)^{1-1/(2L)}))$ in mixed rank. These are estimates from restricted inputs. Accepting Lavault's entire qualitative theorem already gives $O(1)$ in both cases.

A full proof of nonexistence would need a further step. In particular, even a finite exceptional set cannot be discarded when the desired conclusion is emptiness.

[Verification and prior work](../audits/rank-strata.md)
