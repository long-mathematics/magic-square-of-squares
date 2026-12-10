# How often can an elliptic step class contain a square?

Normalize the central entry to one and write the nine entries as $1+ia+jb$, $`i,j\in\{-1,0,1\}`$. Let $M(d)$ count the ordered positive pairs $(a,b)$ giving nine distinct positive rational squares with $a=dq^2$ for some $q\in\mathbf Q^\times$, where $d$ is positive and squarefree. Center size, partner squareclass and denominators are unrestricted. Clearing root denominators and removing a common factor recovers a primitive integer square. Marking the step and choosing a symmetry changes counts by at most an absolute factor.

**Proposition.** There is a constant $\eta>0$ such that for every fixed real $k>0$ and all sufficiently large $X$,

```math
\sum_{\substack{d\le X\\ d\ {\rm squarefree}}}M(d)^k
\ll_k X\exp\!\left(-\eta\sqrt{\log\log\log X}\right).
```

In particular the average number of completions per squarefree class tends to zero. This counts completions with multiplicity. A density estimate for the classes supporting a completion would allow an arbitrarily large number of completions in each exceptional class.

## Two rank estimates

Let $E_d:y^2=x^3-d^2x$ and $`r_d=\mathop{\mathrm{rank}}\nolimits E_d(\mathbf Q)`$. For a completion the points with abscissas $(1+ib)/q^2$, $i=-1,0,1$, are doubles on $E_d$. Indeed each abscissa and its two translates by $\pm d$ are rational squares. The abscissas are positive, distinct and in arithmetic progression. In rank zero there are no such doubles since the rational torsion is killed by two. In rank one Heard's obstruction rules out this progression. Uniform Mordell–Lang on the surface $x(P_-)+x(P_+)=2x(P_0)$ bounds the number of triples of this type on every $E_d$. Thus for an absolute $C\ge 1$,

$$
M(d)=0\ \text{if } r_d<2,\qquad M(d)\le C^{3r_d+1}.
$$

The triple with positive ordinates determines $(a,b)$. The restrictions on the abscissas exclude the positive-dimensional exceptional translates in the uniform bound. [Proof of the rank-one obstruction](rank-one-step-families.md) · [Check of the exceptional translates and the injection](fixed-squareclass-descent.md) · [Caro and García-Fritz, Theorems 1.2–1.3](https://arxiv.org/pdf/2310.17592#page=2)

Smith's quantitative density theorem applies to the twists of $E_1$. The base curve has full rational two-torsion and no rational cyclic isogeny of degree four. For the latter check, a generator $Q$ of a rational cyclic subgroup of order four must have rational abscissa since its conjugates are $\pm Q$. If $2Q=(e,0)$ then $(x(Q)-e)^2=(e-e')(e-e'')$, where $e,e',e''$ are the three roots of the cubic. This follows from the duplication formula after translating $e$ to zero. The three right sides for $E_1$ are $2,-1,2$. The rational rank is bounded by the $2^\infty$-Selmer corank unconditionally. Restricting Smith's exceptional-set bound on signed integer twist parameters to positive squarefree $d$ gives

```math
R(X)=\#\{d\le X:\ d\ \text{positive squarefree},\ r_d\ge2\}
\ll X\exp\!\left(-c\sqrt{\log\log\log X}\right).
```

Smith also bounds exponential moments of the rank of a fixed abelian variety over cyclic number fields. For $d>1$, $E_d$ is isomorphic to $E_1$ over $\mathbf Q(\sqrt d)$, so $`r_d\le\mathop{\mathrm{rank}}\nolimits E_1(\mathbf Q(\sqrt d))`$. Distinct positive squarefree $d>1$ give distinct quadratic fields with discriminant at most $4X$. There are $O(X)$ quadratic fields of absolute discriminant at most $4X$. Taking degree two and any *fixed* $m>0$ in Smith's theorem therefore gives

```math
\sum_{\substack{d\le X\\d\ {\rm squarefree}}}\exp(mr_d)\ll_m X .
```

This includes even $d$. The restriction on $m$ in Smith's theorem holds for sufficiently large $X$ once $m$ is fixed. [Smith, Part I, Theorem 1.2 and Remark 1.3](https://arxiv.org/pdf/2207.05674#page=3) · [Smith, Part II, Theorem 1.1](https://arxiv.org/pdf/2207.05143#page=2)

Choose $m>6k\log C$. By Cauchy–Schwarz,

```math
\sum_{d\le X} M(d)^k
\le C^k R(X)^{1/2}
\left(\sum_{\substack{d\le X\\d\ {\rm squarefree}}}\exp(mr_d)\right)^{1/2}.
```

The sum on the left runs over positive squarefree $d$. Substitution proves the proposition with $\eta=c/2$. It uses no assumption on BSD or on the distribution of heights of a first square.

## What the announced Goldfeld theorem adds

A positive squarefree $d$ admits a single nonzero axial step precisely when $r_d>0$. One direction follows from the point of abscissa $1/q^2$ above. Conversely, if $P$ is nontorsion, $a_n=d/x(2nP)$ gives infinitely many distinct axial steps, since $x(2nP)$ and $x(2nP)\pm d$ are squares. Smith's separate positive-proportion result for congruent numbers already gives $\gg X$ admissible classes up to $X$. Thus even among classes supporting infinitely many axial steps, the average number of completions tends to zero. [Smith on positive density](https://arxiv.org/abs/1603.08479)

Grant the announced analytic Goldfeld density theorem for signed squarefree twists. For this curve the two signs of the twisting parameter give the identical equation $E_{-d}=E_d$, so the densities carry over to positive squarefree $d$. Analytic ranks zero and one each occur with density one half and in these cases equal the rational ranks by Gross–Zagier and Kolyvagin. Under the announcement, exactly half the positive squarefree classes in the density sense admit an axial step, and relative density one among those classes have rank one. Each rank-one class supplies infinitely many axial steps and every one of them is excluded at every center height. [Announced analytic density theorem](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Goldfelds-analytic-density-conjecture-and-the-2-converse-for-elliptic-curves-October-7-2026/paper.pdf) · [Gross–Zagier–Kolyvagin theorem](https://math.mcgill.ca/darmon/pub/Articles/Research/36.NSF-CBMS/chapter.pdf#page=50)

## Fixed high-rank classes can pass every prescribed finite list of local tests

Fix any positive squarefree $d,f$ of positive rank and a finite set $S$ of primes. There are infinitely many rational axial pairs with these prescribed classes, $0<b<a/3$ and $a+b<1$, for which all four corners are squares in $\mathbf Q_p$ for every $p\in S$. In particular one may prescribe $d=1254$ and $f=34$, whose ranks are three and two. [Exact rank checks](bsd-and-the-two-steps.md)

For a nontorsion $P\in E_d(\mathbf Q)$, consider the diagonal image of the multiples of $2P$ in the compact group $E_d(\mathbf R)\times\prod_{p\in S}E_d(\mathbf Q_p)$. An increasing subsequence converges. Its pairwise differences give nonzero multiples approaching the identity, with infinitely many distinct multiples since $P$ is nontorsion. At the identity the abscissa has a pole. Thus $a=d/x(2nP)$ can be arbitrarily small at all the listed places simultaneously. At the real place $x(2nP)>d$, and the split halving criterion makes $1\pm a$ squares over $\mathbf Q$. Apply the same construction independently on $E_f$, choosing $b<a/3$ and making $a+b<1$ at the real place. At every finite place the four numbers $1\pm a\pm b$ can be made to lie in the open square subgroup around one. The strict inequalities also make all nine entries positive and distinct. Varying $b$ gives infinitely many pairs.

The quantifiers matter. The pairs can vary with $S$. For each fixed $a$ only finitely many partners give a global completion, by the [genus-seven argument](corner-product-fibers.md). Even exact knowledge of both ordinary elliptic ranks together with tests at arbitrarily many *fixed* primes leaves a common rational partner to determine. A pointwise way to bring additional quotients into this question is the [simultaneous nonvanishing criterion](bsd-and-the-two-steps.md).
