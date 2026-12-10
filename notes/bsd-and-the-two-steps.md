# What BSD detects about two admissible steps

Write the nine entries after division by the center square as $1+ia+jb$, for $`i,j\in\{-1,0,1\}`$. A positive step $s$ is *admissible* if $1-s$ and $1+s$ are rational squares. A magic square requires admissibility of $a,b,a+b,|a-b|$, after choosing $a,b$ positive and distinct. The last two are the diagonal directions in this coefficient grid.

Let $d(s)$ be the positive squarefree integer representing $s$ modulo rational squares. Admissibility implies that $d(s)$ is a congruent number. Indeed, writing $s=dq^2$ gives three rational squares $(1-s)/q^2,1/q^2,(1+s)/q^2$ in arithmetic progression with difference $d$. Equivalently $E_d:y^2=x^3-d^2x$ has positive rational rank. For a full square Heard proves the stronger lower bound two on each of the two axis curves. A December 2026 preprint of Kacper Bąk claims that at least one of the two triples of points supplied by the square generates a subgroup of rank three. The preprint reports that it has not been refereed. The examples below concern the ambient ranks. [Heard, Theorem 1.1](https://github.com/rheard/magic-squares-rank-one/blob/e44c180ad1143aef70456d52901ff90bf248933d/paper/rank1-exclusion.pdf) · [Bąk, *The marked ranks of magic squares of squares*](https://aixiv.online/pdf/2612.02222)

## A pair that passes four rank tests

Take $a=4896/21025$ and $b=20064/34225$. Both are admissible, with $0<a<b$ and $a+b<1$. The square roots of $1-a,1+a$ are $127/145,161/145$. Those of $1-b,1+b$ are $119/185,233/185$. The four step classes and their ranks are

| Direction | Squareclass decomposition | Rank of $E_d(\mathbf Q)$ |
|---|---|---:|
| $a$ | $34(12/145)^2$ | 2 |
| $b$ | $1254(4/185)^2$ | 3 |
| $a+b$ | $7518(56/5365)^2$ | 1 |
| $b-a$ | $6357(8/1073)^2$ | 1 |

Nevertheless the corner $1+a+b=(7236^2-23)/5365^2$ reduces to $5$ modulo $13$, a quadratic nonresidue. The rank of a diagonal curve detects whether its class admits *some* progression of three squares. Here the progression required at the prescribed center fails. All four displayed ranks can be checked without BSD.

**Infinitely many such pairs under rank BSD.** Fix this $b$ and put $a_0=a$. On $E_{34}$ take the point $P$ with $x(P)=34/a_0=(145/12)^2$ and positive ordinate. The three quantities $x(P),x(P)\pm34$ are nonzero rational squares. The split-cubic halving criterion gives $P\in2E_{34}(\mathbf Q)$, and $P$ has infinite order since the rational torsion consists of the points of order dividing two. [Halving criterion](https://arxiv.org/abs/1702.02255) · [Torsion calculation](rank-one-step-families.md#three-points-on-a-single-curve)

There are strictly increasing positive integers $n_j$ with $n_jP\to P$ simultaneously in $E_{34}(\mathbf R)$, $E_{34}(\mathbf Q_2)$ and $E_{34}(\mathbf Q_{13})$. Indeed, in the compact product choose a convergent subsequence $k_jP$ with gaps tending to infinity. Then $(1+k_{j+1}-k_j)P\to P$, and the indices have an increasing subsequence. Set $a_j=34/x(n_jP)$. Each $n_jP$ is a double, so its abscissa and that abscissa plus or minus $34$ are rational squares. Thus each $a_j$ is admissible and $d(a_j)=34$. These steps are distinct because $x(nP)=x(mP)$ implies $nP=\pm mP$.

For large $j$ the real inequalities $0<a_j<b$ and $a_j+b<1$ persist. Squareclasses form open subsets of $\mathbf Q_2^\times$, so $a_j+b$ and $b-a_j$ remain in the dyadic squareclasses of $7518$ and $6357$, respectively. Their positive squarefree representatives are therefore $6$ and $5$ modulo $8$. Both congruent-number curves have root number $-1$. Under the rank part of BSD they have positive rational rank. At $13$ the value $1+a_j+b$ still reduces to $5$. This gives infinitely many pairs passing the same four rank inequalities and failing a common corner condition. [Root numbers of congruent-number curves, Tian–Yuan–Zhang, p. 2](https://web.math.princeton.edu/~shouwu/publications/cn.pdf#page=2)

## A diagonal class that eliminates a pair

Take $a=20064/34225$ and $b=29760/231361=465(8/481)^2$. The roots of $1-b,1+b$ are $449/481,511/481$. The axis ranks are three and two. Now $a+b=586(84/2405)^2$. For $k=8,32$, let $R_k$ count the integral triples satisfying $293=x^2+4y^2+kz^2$. The counts are $36$ and $20$. Since $36\ne 2\cdot20$, Tunnell's theorem for the even squarefree integer $586$ proves it is noncongruent and rules out this pair unconditionally. [Tunnell's original paper](https://doi.org/10.1007/BF01389327)

These PARI/GP commands reproduce the rank intervals in both examples and the exact ternary counts. The first two entries of each `ellrank` result are lower and upper bounds. [PARI/GP documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank)

~~~gp
for(i=1,6,d=[34,1254,7518,6357,465,586][i]; print(d," ",ellrank(ellinit([0,0,0,-d^2,0]))[1..2]))
R(k)=sum(x=-17,17,sum(y=-8,8,sum(z=-6,6,x^2+4*y^2+k*z^2==293)));
print([R(8),R(32)])
~~~

## An analytic nonvanishing target at fixed slope

The reduced slope $u:v$ determines curves that retain more of the common-center conditions. Let $`S=\{\pm u,\pm v,\pm(u+v),\pm(v-u)\}`$ for $0<u<v$, $v\ne2u$. A square gives a common nonzero $t\in8\mathbf Z_2$ for which all $1+ct$, $c\in S$, are rational squares. For $I\subset S$ take the Jacobian of the smooth projective model of $y^2=\prod_{c\in I}(1+cT)$. Use the elliptic curves with $|I|=3,4$ and the genus-two Jacobians with $|I|=5,6$. Include the additional elliptic curves constructed from pairs of offsets with the same midpoint in the fixed-slope tests. A square forces rank at least one on each selected elliptic curve and at least two on each selected genus-two Jacobian. The latter bound comes from independent $2$-adic logarithms at $T=t,-t$. [Logarithm argument](slope-jacobian.md) · [Additional elliptic quotients](uniform-rank.md)

For this finite list of elliptic curves $E$ and genus-two Jacobians $J$, consider

$$
W(u,v)=\sum_E |L(E,1)|^2+
\sum_J\bigl(|L(J,1)|^2+|L'(J,1)|^2\bigr).
$$

Assume the analytic continuation at the center and the rank part of BSD for these abelian varieties. A square forces $W(u,v)=0$. **It would suffice to prove $W(u,v)>0$ at every remaining slope.** This is a simultaneous nonvanishing problem indexed solely by $u:v$. The uniform assertion is open. For an individual elliptic quotient a certified nonzero central value already forces algebraic rank zero unconditionally. At $237:317$ all 126 elliptic quotients from the three- and four-factor products have positive rank, while an additional quotient from three pairs has $L(E,1)>1967/125$. [Certified computation](uniform-rank.md#why-the-slope-237317-matters)

Existing mixed rank certificates exclude all slopes with $v\le317$. If one also assumes the separate special-set height bound and curve classification giving $`\log M\le A=\mathop{\mathrm{Ack}}\nolimits(21,14)`$ for the largest primitive root, the target reduces to the finite interval $317<v<\exp(2A)/8$. Indeed, write the primitive integral steps as $hu,hv$ after choosing their signs. Positivity gives $hv<e^2$ where $e^2$ is the center, and primitivity forces $8\mid h$. Thus $v<e^2/8\le M^2/8$. The interval far exceeds the verified range. [Finite slope certificates](uniform-rank.md) · [Conditional height bound](conditional-height.md)
