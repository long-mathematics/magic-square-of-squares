# Finiteness on every fixed squareclass of the axial step

**Theorem.** Fix a positive squarefree integer $d$. Only finitely many distinct normalized pairs $(a,b)$ with $a\in d\mathbf Q^{\times2}$ and $b\ne0$ can give nine positive rational squares. In fact their number is at most $C^{3r+1}$ for an absolute constant $C$, where $r$ is the Mordell–Weil rank of $E_d:y^2=x^3-d^2x$.

Write $a=dq^2$. For each $i=-1,0,1$, the three entries $1+ib-a,1+ib,1+ib+a$ are squares on the untwisted degree-eight cover. Dividing by $q^2$ gives three squares $x_i-d,x_i,x_i+d$, where $x_i=(1+ib)/q^2$. Their positive roots give a point
```math
P_i=(x_i,\sqrt{(x_i-d)x_i(x_i+d)})\in E_d(\mathbf Q).
```
Hence its three row centers satisfy
```math
x(P_{-1})+x(P_1)=2x(P_0).
```
All three abscissas are positive and distinct. The triple determines $a=d/x(P_0)$ and $b=x(P_1)/x(P_0)-1$. It suffices to count such triples on the fixed elliptic curve.

Caro and García-Fritz classify the translates of positive-dimensional abelian subvarieties on the surface of a linear relation between three elliptic abscissas. For coefficients $(1,-2,1)$ on $E_d$, none of their four cases contains our triple.

* Case (a) has two points at infinity.
* Case (b) has a constant abscissa equal to zero because the coefficient of $x^2$ in the Weierstrass cubic is zero.
* In case (c) the coordinates come from $P$ by automorphisms fixing the origin. The complex multiplication ring of $E_d$ is $\mathbf Z[i]$, whose units act on $x$ as $x\mapsto x$ or $x\mapsto -x$. Three positive abscissas on such a curve must coincide.
* Case (d) requires that, after permutation, one coefficient equal twice each of the other two. The coefficients here have opposite signs.

Their Theorem 1.3 bounds the number of remaining triples in the subgroup $E_d(\mathbf Q)^3$ by $C^{3r+1}$. This is a uniform Mordell–Lang bound for the surface inside $E_d^3$. It gives a bound on the number of normalized pairs but does not give the pairs or their heights. [Caro and García-Fritz, Theorems 1.2 and 1.3](https://arxiv.org/pdf/2310.17592#page=2)

If $r>0$, this fixed squareclass already contains infinitely many positive admissible first steps. For a point $P$ of infinite order, the standard duplication formula on a split cubic makes $x(2nP)-e$ a rational square for every $`e\in\{-d,0,d\}`$. All three are nonzero, so $x(2nP)>d$. The distinct numbers $a_n=d/x(2nP)$ lie in $(0,1)$, have squareclass $d$, and make $1\pm a_n$ squares. The theorem excludes all but finitely many of them.

The use of the cover is essential to this argument. Constructing $P_{-1}$ and $P_1$ requires the individual corner roots on those rows. The genus-seven curve supplies their combined product. The theorem concerns completions on the untwisted cover and leaves open whether a nontrivial twist has a rational point.
