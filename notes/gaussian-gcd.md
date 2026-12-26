# Root gcds from a short Gaussian approximation

26 December 2026 · AI-assisted working note, unrefereed

Use $e,H,r,s,z,n,R$ as in [the rank equations](rank-equations.md), in Gaussian rank three. These estimates hold at every height. There is no assumption about the two elliptic ranks or about low-genus curves.

Let $C$ be the product of the four gcds of the three roots on each of the outer lines $i=\pm1$, $j=\pm1$ in the **coefficient** grid. Let $G$ be the product of the [twelve off-axis gcds](mixed-collision.md). We obtain

$$
 \log C\ll 1+H/R^{1/3},\qquad
 \log G\ll (1+H)^{3/4}+H/R^{1/3}.
 \tag{1}
$$

The constants are effective. In particular the four outer progressions have a separate bound even when the two marked elliptic triples are independent. The mixed-rank result for $G$ has a better exponent when it applies.

## A short monomial

Take any integer $T\ge1$ with $T^3<R$. Orient $n$ so $n_i=R$ at a maximal slot. Put the fractional parts of $q n_{-i}/R$, $0\le q\le T^3$, into $T^3$ half-open boxes of side $1/T$. Subtract two representatives in one box. This gives $m\in\mathbb Z^4$ with
$m_i=q\in[1,T^3]$, $\|m\|_\infty\le T^3$ and $\|m-qn/R\|_1\le3/T$.
It cannot be parallel to $n$ by primitivity. Hence $W=z^m$ has nonzero order at some prime. Write $W=\alpha/\beta$ in relatively prime Gaussian integers. Then $|\alpha|=|\beta|$, and [the valuation formula](gaussian-section.md) gives

$$
 h(W)=\log|\beta|=\tfrac12\sum_{p\mid e}|m\cdot a_p|\log p
 \le \frac{3H}{2T}.
$$

## The outer lines

A prime power $p^a$ dividing all three roots on one outer line is prime to $6e$. Indeed the roots are units at 2 and 3, and if $p\mid e$, the line equations force $p\mid u,v$ as well, contradicting primitivity. Modulo $p^{2a}$ the parameter point is one of $(\pm1,0),(0,\pm1)$, different for each line. Thus these four gcds are pairwise coprime.

All normalized offsets $D_j$ specialize to $0$ or $\pm1$. For $U_j=z_j^2$, the identity $U_j^2-2\mathrm i D_j U_j-1=0$ gives $U_j^2\equiv1$ at zero, or $(U_j\mp\mathrm i)^2\equiv0$ at $\pm1$, modulo $p^{2a}$. Thus $z_j^8\equiv1\bmod p^a$ in either case, using unramifiedness. All the phases and $\beta$ are units above $p$. Consequently $C$ divides the nonzero Gaussian integer $\alpha^8-\beta^8$ and

$$
 \log C\le 8h(W)+\log2\le12H/T+\log2.
$$

## The twelve two-cell gcds

Let $g$ be any one of the twelve gcds. The parameter point modulo $g^2$ is one of the twelve integral points in [the reduction table](mixed-collision.md), by the two linear equations alone. In particular $g$ is prime to $6e$ and the four specialized offsets $D_j^*$ have absolute value at most three.

In the free rank-16 algebra over $\mathbb Z[\mathrm i]$ defined by $U_j^2-2\mathrm iD_j^*U_j-1=0$, take the characteristic polynomial $F$ of multiplication by $\prod_j U_j^{m_j}$. Each factor is a unit. The complex eigenvalues are the 16 products of the two choices of root in each slot, counted with multiplicity, by triangularizing the four two-dimensional factors. Each root and its inverse have modulus at most $9$, so all products have modulus at most $9^{4T^3}$. The eigenvalues are algebraic units. Thus $F(W^2)\ne0$ since $W$ has nonzero valuation at a finite prime.

Cayley–Hamilton followed by evaluating $U_j$ at $z_j^2$ modulo $g^2$ gives $g^2\mid\beta^{32}F(W^2)$ in the Gaussian integers. Bounding its complex modulus yields

$$
 2\log g\le16(2h(W)+8T^3\log3+\log2).
$$

Choose $T=\lfloor(R-1)^{1/3}\rfloor$ for $C$, capping it also at $\lfloor(1+H)^{1/4}\rfloor$ for $G$. Summing the twelve inequalities proves (1) for $R\ge2$. At $R=1$ the size of the roots suffices.

Under the plane height assumptions of [§4 of the rank equations](rank-equations.md), $H\ll R^L$ turns both estimates into $O((1+H)^{1-1/(3L)})$. The elementary bounds (1) themselves have no such dependence.
