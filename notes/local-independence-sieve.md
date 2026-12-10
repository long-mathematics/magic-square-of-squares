# Local independence and a height bound for the number of candidates

Normalize the central entry to $1$. Call a rational step $a$ *axial* if $1+a$ and $1-a$ are rational squares. A positive axial step has a unique parameter in $0<s<\sqrt2-1$ with
```math
a=\delta(s),\qquad \delta(s)=\frac{4s(1-s^2)}{(1+s^2)^2}.
```
Indeed $x=\sqrt{1+a}$ and $y=\sqrt{1-a}$, with positive roots, satisfy $x^2+y^2=2$ and $s=(x-y)/(2+x+y)$. Use $t$ for the parameter of a second axial step $b$. A completion requires the four corners $1\pm a\pm b$ to be squares. The conclusions below concern local square tests and counts of rational pairs ordered by the denominators of $s,t$.

## The four local signs

Fix an odd prime $p$ and $a\in\mathbf F_p$ outside $`\{0,\pm1,\pm2\}`$. Sample $b$ uniformly from the residues for which $1+b$ and $1-b$ are nonzero squares. For each of the sixteen specified vectors of quadratic characters of the four corners, the probability is
```math
\frac1{16}+O(p^{-1/2}),
```
uniformly in $a$ and in the sign vector as $p\to\infty$.

To see this, multiply each corner form by a unit having the prescribed quadratic character. Adjoin the square roots of those four forms and of $1+b,1-b$ to $\mathbf F_p(b)$. The six distinct simple zeros give six independent squareclasses even over $\overline{\mathbf F}_p(b)$. The smooth projective cover has degree $64$ and is geometrically connected. It branches at those six zeros and at infinity, with inertia of order two at each. At infinity all six forms have a simple pole and their ratios are units with square roots in the geometric completed local field. Riemann–Hurwitz gives $2g-2=-128+7\cdot32=96$.

If $B_6$ counts the finite residues giving all six twisted forms nonzero square values, then
```math
64 B_6=p+1+e-R_6,\qquad |e|\le98\sqrt p,\qquad 0\le R_6\le224 .
```
Indeed $R_6$ counts the rational points above the seven branch values, with at most $32$ above each. The analogous degree-four cover from the two axial roots is a rational conic with point $(x,y)=(1,1)$. It has three branch values, each with two geometric points above it. Consequently $4B_2=p+1-R_2$ with $0\le R_2\le6$, for the number $B_2$ of residues in the sampling set. The stated probability follows by division. The finitely many residues at which a corner is zero were included in $B_2$. [Hasse–Weil bound for curves](https://stacks.math.columbia.edu/tag/03W2)

## Counting rational pairs with bounded parameter denominators

Let $N_{16}(H)$ count ordered canonical axial parameter pairs $(s,t)$ of reduced denominators at most $H$ for which all four corners are rational squares. Let $N_2(H)$ impose just the necessary condition that their product is a rational square. For $H\ge2$,
```math
N_{16}(H)\ll H^{17/8}\log(3H),\qquad N_2(H)\ll H^3\log(3H).
```
Additional requirements such as positivity and distinctness of the nine entries can only decrease either count. There are $\asymp H^4$ axial parameter pairs before the corner tests, by counting reduced fractions in a fixed interval. Even after imposing $0<b<a$, $a+b<1$, and $a\ne2b$, a fixed open rectangle of canonical parameters remains.

**Reduction modulo good primes.** Fix $s$ and write $a=A/D$ in lowest terms. The numerator and denominator of $\delta(s)$ are $O(H^4)$. Exclude the primes dividing
```math
M=2AD(A^2-D^2)(A^2-4D^2).
```
Here $M\ne0$ and $\log|M|\ll\log(3H)$. At every remaining prime, $t\mapsto b$ realizes the axial conic as a degree-four cover with branch values $1,-1,\infty$. This follows from $\sqrt{1\pm b}=(1-t^2\pm2t)/(1+t^2)$ and the inverse formula for $t$.

Over the $t$-line the cover with all four corner roots has degree $k=16$ and genus $g=49$ by the six-root construction. The cover adjoining only the square root of the product has $k=2$ and $g=7$. Each of the four distinct corner zeros has four simple preimages on the $t$-line, and the poles of the product have even order. Thus the double cover branches at sixteen geometric points. These reductions are smooth projective normalizations in odd characteristic. [Fixed-step curve calculations](corner-product-fibers.md)

Write $\nu_p$ for an upper bound on the number of possible reductions in $\mathbf P^1(\mathbf F_p)$ of the rational parameters $t$ that pass the chosen global test. Away from the sixteen preimages of the corner zeros and the poles of $\delta$, every passing value reduces to a direction with $k$ rational points above it. This follows by reducing the rational square equations at unit radicands. There are at most two poles. Allowing also the direction $t=\infty$ separately covers denominators divisible by $p$. We can therefore use
```math
\nu_p=(p+1+2g\sqrt p)/k+19 =p/k+O(\sqrt p)
```
as a real upper bound, with absolute constants for each test.

**The larger sieve.** For the fixed $s$, suppose $N>0$ distinct reduced fractions $t_i=u_i/v_i$ pass the test. For $i\ne j$, their determinant $u_iv_j-u_jv_i$ is nonzero with absolute value at most $2H^2$. Directions collide modulo $p$ exactly when $p$ divides the determinant. By Cauchy–Schwarz, at least $N^2/\nu_p-N$ ordered pairs of distinct fractions collide modulo a good $p$. Summing with weight $\log p$ and bounding the prime divisors of each determinant gives
```math
N\left(\sum_{\substack{p\le Q\\p\nmid M}}\frac{\log p}{\nu_p}-\log(2H^2)\right)
\le \sum_{\substack{p\le Q\\p\nmid M}}\log p-\log(2H^2).
```
This argument uses projective reductions, including fractions whose denominators vanish modulo $p$. [Zywina, *Hilbert's irreducibility theorem and the larger sieve*, §3](https://davidzywina.github.io/papers/Quantitative-HIT.pdf#page=9)

The elementary prime estimates $\sum_{p\le x}(\log p)/p=\log x+O(1)$ and $\sum_{p\le x}\log p\ll x$ suffice. The error in replacing $1/\nu_p$ by $k/p$ contributes $O(1)$ to the weighted sum by convergence of $\sum_{n\ge2}(\log n)/n^{3/2}$. The omitted primes cost at most
```math
\sum_{p\mid M}\frac{\log p}{p}
\le \sum_{p\le Y}\frac{\log p}{p}+\frac{\log|M|}{Y}
\le \log\log(3H)+O(1),\qquad Y=\log(3H).
```
Taking $Q=C H^{2/k}\log(3H)$ with an absolute sufficiently large $C$ makes the bracket multiplying $N$ at least one. We obtain $N\ll H^{2/k}\log(3H)$ uniformly in $s$. There are $O(H^2)$ choices of $s$, giving the two claimed estimates. Neither estimate requires independence between different primes.

## A stronger count with no bound on the second denominator

For a fixed canonical parameter $s$ of denominator at most $H$, the number of positive axial partners $b$ of **any height** with square corner product is at most
```math
c^{1+4\omega(|M|)}\le \exp\!\left(O\!\left(\frac{\log H}{\log\log H}\right)\right)
\quad(H\to\infty).
```
Here $\omega$ counts distinct prime factors and $c$ is an absolute constant. Summing over $s$ bounds the total number of such ordered pairs by $H^{2+o(1)}$ even with the height of $t$ unrestricted.

Indeed, write $P_a(b)=((1-a)^2-b^2)((1+a)^2-b^2)$. Each such $b$ occurs as the first coordinate of a rational point on
```math
C_a:\quad h^2=(1+b)P_a(b)
```
because $1+b$ is itself square. The smooth projective curve has genus two. Its finite Weierstrass points have coordinates $-1,\ \pm(1-a),\ \pm(1+a)$, and the sixth lies at infinity. In particular the Jacobian $J_a$ has all of its $2$-torsion rational. At every $p\nmid M$ the monic quintic is integral with distinct roots modulo $p$. The double cover has good reduction there, as does its Jacobian.

Let $S$ be the set of prime divisors of $M$. The Kummer injection sends $J_a(\mathbf Q)/2J_a(\mathbf Q)$ into $H^1(\mathbf Q,J_a[2])\cong(\mathbf Q^\times/\mathbf Q^{\times2})^4$. Its classes are unramified outside $S$ among the finite primes. Indeed, for $p\notin S$ every rational point of the Jacobian extends to a section of its abelian scheme over $\mathbf Z_p$ by properness. Its inverse image under multiplication by two is finite étale there. Since $p$ is odd, unramified quadratic classes have even valuation at $p$. Each of the four resulting squareclasses is therefore generated by $-1$ and the primes in $S$. This bounds the dimension of $J_a(\mathbf Q)/2J_a(\mathbf Q)$ by $4(1+|S|)$. Subtract the four dimensions of rational $2$-torsion to obtain
```math
\mathop{\mathrm{rank}}\nolimits J_a(\mathbf Q)\le4\omega(|M|).
```
The uniform Mordell theorem of Dimitrov, Gao and Habegger bounds $`\#C_a(\mathbf Q)`$ by $`c^{1+\mathop{\mathrm{rank}}\nolimits J_a(\mathbf Q)}`$, with $c=c(2,1)$ common to all these curves. Finally $|M|\ll H^{24}$, and an integer with $r$ distinct prime factors is at least $(r+1)!$. This proves the displayed subpolynomial bound. It controls the number of possible partners for each first step and leaves their individual heights undetermined. [Dimitrov, Gao and Habegger, *Uniformity in Mordell–Lang for curves*, Theorem 1.1](https://annals.math.princeton.edu/2021/194-1/p04)

One can improve the sum over $s$ to **$O(H^2(\log H)^K)$ for an absolute $K$**, still counting partners of all heights. Write $s=u/v$ in lowest terms. The unreduced numerator and denominator of $a$ are the binary quartics $A_0=4uv(v^2-u^2)$ and $D_0=(u^2+v^2)^2$. Hence $M$ divides the value of the fixed nonzero degree-$`24`$ binary form
```math
F=2A_0D_0(A_0^2-D_0^2)(A_0^2-4D_0^2).
```
Write $F=fG$ with $G$ primitive and $f$ its positive integer content. The primes of $f$ change $z^{\omega(|F(u,v)|)}$ by at most a fixed factor compared with $z^{\omega(|G(u,v)|)}$, where $z=c^4\ge1$. For canonical pairs and all large $H$, $n=|G(u,v)|$ satisfies $1\le n\le H^{25}$.

There are at most $25$ prime divisors of $n$ exceeding $H$. Group the others greedily into squarefree products of size at most $H$, starting a new group whenever the next prime would exceed this limit. Each two consecutive groups together have product greater than $H$, so there are at most $51$ groups. Some squarefree divisor $d\le H$ of $n$ therefore contains at least one fifty-first of the primes of $n$ up to $H$ (take $d=1$ for the empty collection). It follows that
```math
z^{\omega(n)}\le z^{25}\sum_{\substack{d\mid n,\ d\le H\\d\ {\rm squarefree}}}(z^{51})^{\omega(d)}.
```
For each $p\mid d$, $G\bmod p$ is a nonzero homogeneous polynomial with at most $24$ root directions in $\mathbf P^1(\mathbf F_p)$. Primitivity of $(u,v)$ gives a nonzero vector at every $p$. By the Chinese remainder theorem at most $`d\,24^{\omega(d)}`$ possible vector classes modulo $d$ occur. Each has at most $(H/d+1)^2$ representatives in the parameter box. Summing the last display over primitive canonical $(u,v)$ consequently costs at most a constant times
```math
H^2\prod_{p\le H}\left(1+\frac{24z^{51}}p\right)\ll H^2(\log H)^{24z^{51}}.
```
Here the final bound follows from $\sum_{p\le H}1/p=\log\log H+O(1)$. This gives the claimed averaged estimate without knowing the numerical value of the uniform Mordell constant.

## Why finite local tests leave candidates

For any finite set $S$ of primes, set $m=8\prod_{p\in S}p$. Take $s=4m/n$ and $t=m/n$ for integers $n\equiv1\bmod m$ tending to infinity. Both steps are axial over $\mathbf Q$. For every odd $p\in S$, $\delta(s),\delta(t)\in p\mathbf Z_p$, so the four corners lie in $1+p\mathbf Z_p$ and have square roots in $\mathbf Q_p$. At $2$ they lie in $1+8\mathbf Z_2$ and also have square roots. For large $n$ the nine rational entries are positive and distinct since $a,b\to0$ and $a/b\to4$. Thus every fixed finite list of local square tests accepts infinitely many distinct rational parameter pairs. The sieve still proves that the fraction of rational pairs admitting a completion tends to zero. Deciding whether even one admissible global pair exists requires a further argument.
