# A single diagonal descent excludes almost every locally soluble edge ratio

**12 December 2026 · Proposed proof, AI-assisted and unrefereed.** [Research guide](../RESEARCH.md) · [The curves, local classification and descent](edge-local-global.md) · [Test for an individual ratio](../code/check_edge_descent.py)

## Statement

Let $x,y$ be coprime positive integers with $x$ odd, $y$ even and $x,y\le B$. Put $L=x^2+y^2$ and $m=x^2-y^2$. Write $\chi_p$ for the Legendre symbol. Call an odd prime **eligible** if $\chi_p(2)=1$. Consider these two tests.

* No prime $5\bmod8$ occurs to odd exponent in $L$.
* Some squarefree $d\mid xy$ supported on eligible primes satisfies

$$
\chi_p(d)=\chi_p(2)\quad(p\mid m,\ p\equiv1\bmod4),\qquad
\chi_p(d)=1\quad(p\mid L).
$$

**Theorem.** The number of pairs passing both tests is at most

$$
B^2(\log B)^{-3+\sqrt6+o(1)}.
$$

The same bound applies to the number of diagonal curves with a rational point, counted by their parameters. In contrast, at least $B^2(\log B)^{-1/2+o(1)}$ pairs of nonsquare norm give full curves with points everywhere locally. Consequently the proportion surviving the two tests among those locally soluble pairs tends to zero, with upper bound

$$
(\log B)^{-(5/2-\sqrt6)+o(1)}.
$$

The conclusion also holds when ordering partner classes by $L\le X$ and replacing $B$ by $\sqrt X$ in the count. In each ordering we use the opposite-parity representative, with the odd coordinate first. Thus a proportion tending to one of the locally soluble full curves fail the Hasse principle already on the diagonal of that representative. The same assertion holds if we start with locally soluble diagonal curves.

The tests come from [three of the five forms](edge-local-global.md#a-computable-global-obstruction). The theorem counts the survivors of a **specified finite calculation for each ratio**. It needs no finiteness theorem for the magic-square surface, bounds on elliptic ranks or conjectures on pairings. [Carlson, ``5–7](https://aixiv.online/pdf/2612.02330), computed a positive proportion excluded by particular Cassels–Tate signs and counted admissible partner classes. Our estimate is for the Gaussian test, which can miss individual classes irrespective of its limiting density. The exponent $5/2-\sqrt6$ is only about $0.05051$. The result gives no cutoff beyond which every ratio fails.

## 1. Prime counts and the size of the local family

We use the [prime number theorem in arithmetic progressions for fixed modulus, Theorem 4.12 in Kedlaya's notes](https://kskedlaya.org/ant/chap-primes-in-ap.html), only for modulus 8 and the ordinary prime number theorem. In particular each odd residue class modulo 8 contributes $(1/4+o(1))\log\log t$ to the sum of $1/p$ through $t$ by partial summation. We give the lower bound here to make the comparison independent of more precise asymptotics.

Fix $M$ divisible by 8 and by every odd prime through 10,000. Take Gaussian primes of norm $p\equiv1\bmod8$ outside this finite support, choosing both conjugate directions with odd real part and a fixed sign convention. Their residues are units modulo $M$. Discard all rational primes involved in any residue occurring only finitely often. For each remaining residue reserve one representative, choosing distinct rational prime norms. This is possible since each occurs infinitely often. Remove the reserved rational primes from the variable choices as well.

A product of variable primes, one direction per rational prime, can now be multiplied by a bounded product of the reserved primes to be $1\bmod M$. For each residue take its representative to an exponent canceling the multiplicity of that residue modulo its order. Use a fixed rule for the exponents. This keeps the Gaussian product primitive, since no prime and its conjugate occur together. Let $C$ bound the norms of the correcting products.

Put $X=B^2/C$. Take a squarefree product $n\le X^{1/4}$ of available rational primes up to $X^{1/10}$, with either direction allowed at each. Adjoin one prime of norm $q\equiv1\bmod8$ in $(X/(2n),X/n]$, with one direction fixed. There are $\gg X/(n\log X)$ choices uniformly here. The norm after correction is nonsquare because $q$ occurs once. Absolute coordinates give $x,y>0$ of the required parity, with $L\le B^2$. Different choices have bounded multiplicity by unique factorization, since the large prime and all variable factors can be recovered before taking absolute values. Each curve is everywhere locally soluble by the direct choices in the [local proof](edge-local-global.md#local-classification). At the small odd primes use $t=0$, since the coordinates reduce to $(\pm1,0)$.

For available primes through $X^{1/10}$ the total weight of all products before imposing $n\le X^{1/4}$ is

$$
\prod_p(1+2/p)=(\log X)^{1/2+o(1)} .
$$

In the associated probability distribution the mean of $\log n$ is $\sum_p 2\log p/(p+2)=(1/20+o(1))\log X$. Hence a positive fraction of the weight has $n\le X^{1/4}$. This proves the stated lower bound, even for $L\le B^2$. It also gives a subfamily of that size with $8\mid y$ and no prime $5\bmod8$ dividing $L$, where Carlson's specified pairing signs are all positive.

## 2. Replacing a limited number of prime tests by independent residues

All logarithms are natural. Write

$$
T=\log\log B,\qquad W=(\log B)^{100},\qquad z=B^{1/T^4}.
$$

In the upper bound count only primes $W\lt p\le z$ when forming the statistics below. Their reciprocal sum in each odd class modulo 8 is $T/4+o(T)$.

We record precisely the independent-residue estimate used here. Choose two independent uniform integers in intervals starting at 1, each of length at least $\sqrt B/2$. At each prime take disjoint marked events on their residues modulo $p^2$, of total probability $\rho_p$ under uniform residues. Suppose $\mu=\sum_p\rho_p\le5T$. Give unmarked outcomes weight one and marked outcomes arbitrary weights in $[0,2]$.

* The proportion with more than $\lfloor40T\rfloor$ marks is $O(e^{-10T})$.
* The mean product of the weights, **restricted to at most $\lfloor40T\rfloor$ marks** and set to zero elsewhere, is at most the product of the local means plus $O(e^{-10T})$.

Indeed the joint law on any set of at most $1100T$ primes differs from uniform by $O(z^{2200T}/\sqrt B)$ in total variation, by counting residues modulo the product of their squares and using the Chinese remainder theorem. Even summed over all such sets, their subdivisions into two subsets and factors $2^{40T}$, the error is $B^{-1/2+o(1)}$. For the first assertion count subsets of $\lfloor40T\rfloor$ marked primes. The independent bound is $\mu^j/j!$ with $j=\lfloor40T\rfloor$.

For the second assertion specify the exact set of at most $\lfloor40T\rfloor$ marked primes, retaining their weights. Use upper Bonferroni inclusion-exclusion through the largest even integer $k\le1000T$ to exclude all further marks. Replace the resulting joint averages by independent ones as above. In the independent model the total excess over exact exclusion is at most

$$
\left(\sum_{j\ge0}\frac{(2\mu)^j}{j!}\right)\frac{\mu^{k+1}}{(k+1)!}=O(e^{-10T}).
$$

Removing the truncation in the independent model only increases its answer. Both estimates are uniform, including when the marks and weights depend on fixed parameters of the box.

## 3. A character estimate for the candidate divisors

Set $c_p=4$ for $p\equiv1\bmod8$, $c_p=-2$ for $p\equiv5\bmod8$ and $c_p=0$ otherwise. For squarefree $r\le B^2$ put

$$
\Delta(r)=\sum_{W\lt p\le z}\frac{c_p\chi_p(r)}p .
$$

We need the upper bound $\Delta(r)\le\sqrt T$ for $r\ge3$, apart from a set $\mathcal D$ satisfying

$$
\sum_{r\in\mathcal D}\frac{2^{\omega(r)}}r\ll(\log B)^{-30} .
$$

Here $\omega$ counts distinct prime divisors. The exceptions $1,2$ are kept separate.

**Small conductors.** For $3\le r\le W$ use

$$
c_p=\tfrac12(1+\chi_p(-1))(1+3\chi_p(2)).
$$

All four character twists by $r$ are nonprincipal real Dirichlet characters modulo $8r$ on primes prime to $8r$, by quadratic reciprocity and the odd prime factor of the squarefree $r$. Each has prime sum through $z$, weighted by $1/p$, bounded **above** by $\log\log(8r)+O(1)$. In detail, at $\sigma=1+1/\log z$ the log Euler product gives the prime sum with weights $p^{-\sigma}$ up to $O(1)$. The change to $1/p$ up to $z$ and deletion of the tail cost $O(1)$ by partial summation with $\pi(t)\ll t/\log t$. For modulus $q$ a nonprincipal character has partial sums bounded by $q$, so the Dirichlet series through $q$ and its remaining tail give $|L(\sigma,\chi)|\le\log q+O(1)$. Omitting primes through $W$ costs $O(\log\log W)$. Since all four coefficients are positive this gives $\Delta(r)\ll\log T$, as an upper bound, enough for large $B$.

**Larger conductors.** Work on $D\lt r\le2D$ with $D\ge W$, restricted to squarefree $r$. For primes at most $D^{1/4}$ the mean square over this interval, normalized by $D$, is

$$
\ll W^{-1}+D^{-1/2}.
$$

To see this, extend the nonnegative square to all integers in the interval. The diagonal sum is $O(\sum_{p>W}p^{-2})$. For distinct $p,q$ a product of the two symbols has mean zero over a period $pq$, leaving a sum $O(pq)$ before weighting by $1/(pq)$ and dividing by $D$. The intermediate range $D^{1/4}\lt p\le D^3$ contributes only $O(1)$ absolutely by the prime-counting upper bound.

For a block $P\lt p\le2P$ with $P\ge D^3$, intersected with the original prime range, write $b_p=c_p/p$ and extend by zero to the odd integers of that block. Then

$$
\sum_{D\lt r\le2D}^{*}
\left|\sum_p b_p\chi_p(r)\right|^2
\ll (P+D^3)\sum_p |b_p|^2\ll1 .
$$

The star restricts to squarefree integers. Indeed the matrix with rows $r$, columns odd integers $n$ in the block and entries the Jacobi symbols $(r/n)$ has row Gram matrix with diagonal at most $2P$. Off-diagonal entries are $O(D^2)$ by summing over complete periods of length $8rs$ for distinct rows $r,s$. The character $(rs/n)$ on odd $n$, extended by zero on even $n$, is nonprincipal because $rs$ is nonsquare. The maximum absolute row sum therefore bounds the squared operator norm by $O(P+D^3)$.

Adding $O(\log B)$ such blocks gives total squared norm $O((\log B)^2)$ before division by $D$. Thus the fraction, relative to $D$, with $\Delta(r)>\sqrt T$ is $O((\log B)^{-90})$. Cauchy–Schwarz and $\sum_{r\le2D}4^{\omega(r)}\ll D(1+\log D)^3$ give the claimed harmonic bound after summing the dyadic intervals. The last divisor estimate follows by majorizing with the number of ordered factorizations into four positive factors and summing three harmonic series.

## 4. Counting rows and available primes

Use residues of $(x,y)$ at primes in our range. Ignore the residue $(0,0)$ in all marks. Consider the following disjoint marks at a given prime.

| Mark | Condition | Sum of local probabilities |
| --- | --- | --- |
| $A$ | $p\equiv5\bmod8$ and $v_p(L)=1$ | $T/2+o(T)$ |
| $E$ | $p$ eligible and $p\mid xy$ | $T+o(T)$ |
| $C$ | $p\equiv1\bmod4$ and $p\mid m$, or $p\equiv1\bmod8$ and $p\mid L$ | $3T/2+o(T)$ |
| $I_x,I_y$ | $p$ ineligible and divides $x$ or $y$, respectively | $T/2+o(T)$ each |

Indeed each pair of distinct lines through the origin contributes $2/p+O(1/p^2)$. For $A$ exclude the lifts divisible by $p^2$, a loss of $O(1/p^2)$ since both lines are simple away from the origin. In the last row each single axis contributes $1/p+O(1/p^2)$.

Use the same letters for the counts. Discard more than $\lfloor40T\rfloor$ total marks at the cost in `2. Any survivor has $A=0$. If $C\lt E$, majorize its indicator by the weight $h^{E-C}$ on $A=0$ with $h=\sqrt{3/2}$. The log of the independent product of means is at most

$$
\left(-\tfrac12+(h-1)+\tfrac32(h^{-1}-1)\right)T+o(T)
=(-3+\sqrt6)T+o(T).
$$

Here and below we use $\log(1+t)\le t$. This proves the required bound in this case. We must still handle $C\ge E$. Merely counting more equations than variables does not prove inconsistency.

## 5. Counting solutions of the character equations

Choose a witnessing $d=d_1d_2$ with $d_1\mid x,\ d_2\mid y$. The split is unique by coprimality. Write $x=uX,\ y=vY$, where $u=\min(d_1,x/d_1)$ and $v=\min(d_2,y/d_2)$. Thus $u,v\le\sqrt B$. For each side there are two choices.

* In the direct choice $d_1=u$, so $u$ is squarefree with only eligible primes.
* In the reversed choice $d_1=X$, so $X$ has only eligible prime factors. In counting we relax the restriction on $u$ completely.

Use the same convention for $v,Y$. Let $k$ be the number of reversed choices. We may sum over all four patterns, allowing ties to be counted twice. For a fixed coprime $u,v$ we have an ample box $X\le B/u,\ Y\le B/v$. Omit primes dividing $uv$ from its local calculation. The loss in any sum of probabilities is $o(1)$ uniformly because $p>W$. On the primitive pairs we are counting, no such prime contributes to $C$ or $A$, and exactly $\omega_E(uv)$ contribute to $E$, where $\omega_E$ counts distinct eligible primes in $(W,z]$. Primes still in use see an invertible rescaling of the residue box.

Split $C$ into $C_+$ and $C_-$ according as the equation at that prime holds or fails. If neither side is reversed, the tested character is $\chi_p(uv)$. If both sides are reversed it is the same, since $xy$ is a square modulo every marked $C$ prime. Indeed $x/y=\pm1$ for the lines of $m$, and $x/y=\pm i$ for the lines of $L$ where $p\equiv1\bmod8$. With just one reversal, scaling both nonzero residues by a nonsquare interchanges the two outcomes, so the two probabilities are equal.

Consequently the sum over primes of the local probability of $C_+$ minus that of $C_-$ is $\Delta(r)+o(1)$ for $k=0,2$, where $r$ is the squarefree part of $uv$. At $p\equiv1\bmod8$ both pairs of lines have target sign $+1$, giving $4\chi_p(r)/p$ to first order. At $p\equiv5\bmod8$ the two lines of $m$ have sign $-1$, giving $-2\chi_p(r)/p$. For $k=1$ replace $\Delta$ by zero.

Take $w=\sqrt{8/3}$. Since $C\ge E$, use $w^{C-E}$ as a majorant on counted pairs. Give $A,C_-$ weight zero and also give $I_x$ or $I_y$ weight zero for each reversed side, as the corresponding cofactor must have only eligible primes. Give $C_+$ weight $w$, $E$ weight $1/w$ and all other outcomes weight one. Include the prefactor $w^{-\omega_E(uv)}$ for the omitted primes. The actual pairs have at most $\lfloor40T\rfloor$ marks even before omitting primes. We may use `2 for the remaining marks, dropping coprimality and parity when upper bounding in the enlarged box.

The resulting upper bound for the contribution of this box is

$$
\frac{B^2}{uv}w^{-\omega_E(uv)}
\left(\exp\left((J-k/2)T+(w/2)\Delta(r)+o(T)\right)+O(e^{-10T})\right),
$$

where

$$
J=-\tfrac12+(1/w-1)+\tfrac32(w/2-1).
$$

All errors are uniform. The additive errors summed over $u,v$ are negligible by the harmonic series.

**Ordinary squarefree parts.** For $k=1$, or for $r\ge3$ outside the exceptional set of `3, the character term is at most $o(T)$. The harmonic sum of $w^{-\omega_E(uv)}/(uv)$ is at most

$$
\exp\left((1/w+k/2)T+o(T)\right).
$$

Indeed for the coprime pairs the weight factors. On each direct side the Euler product over eligible primes gives $(1/(2w))T+o(T)$ in the logarithm. The primes outside $(W,z]$ up to $\sqrt B$ contribute $o(T)$. Each reversed side allows ineligible primes and thus adds $T/2+o(T)$, with higher prime powers costing $O(1)$.

The two costs involving $k$ cancel. The exponent is

$$
J+1/w=-3+2/w+3w/4=-3+\sqrt6 .
$$

**Exceptional squarefree parts.** For fixed $r$ the sum of $1/(uv)$ over pairs with squarefree part $r$ is at most

$$
\sum_{j\ge1}\frac{\tau(rj^2)}{rj^2}\ll\frac{2^{\omega(r)}}r,
$$

since $\sum_j\tau(j^2)/j^2$ converges. Here $\tau$ counts divisors. For the set $\mathcal D$ use the trivial box bound $B^2/(uv)$ and `3. If $k=0$ and $r\in\lbrace1,2\rbrace$, only $u=v=1$ is possible. Then $\Delta(1)=T/2+o(T)$ and $J+w/4\lt-0.75$. If $k=2$ and $r\in\lbrace1,2\rbrace$, use $\Delta(r)\le3T/2+o(T)$ and $J-1+3w/4\lt-0.93$. The harmonic sum is bounded for both fixed squarefree parts. Each exponent is strictly smaller than $-3+\sqrt6$.

This proves the upper bound. The local lower bound in `1 gives the stated relative density in both orderings. A surviving ratio still needs a rational point and the conditions for nine distinct positive squares.
