# The entire squareclass of the step 9240/48841 is excluded

**Theorem.** Let $0<a<1$ be axial, meaning $1-a$ and $1+a$ are rational squares. If $a=2310q^2$ for a rational $q$, the only rational second step on the untwisted degree-eight cover is $b=0$. There are exactly 64 rational points on that cover. This holds for infinitely many distinct $a$, including $9240/48841$, and uses no rank assumption on the three elliptic factors of the genus-seven curve.

More generally, replace $2310$ by any positive squarefree $d$ for which the congruent-number curve $E_d:y^2=x(x-d)(x+d)$ has rational rank one. The underlying rank-one obstruction for magic squares is due to Ryan Heard, based on Robertson's congruent-number correspondence and elliptic divisibility sequences. Here it applies to the entire rational locus of the untwisted cover and gives an explicit family through the original example. [Heard, Theorem 1.1 and proof](https://github.com/rheard/magic-squares-rank-one/blob/e44c180ad1143aef70456d52901ff90bf248933d/paper/rank1-exclusion.pdf)

## Three points on a single curve

On the cover, the three coefficient rows $1+ib-a,\ 1+ib,\ 1+ib+a$ consist of rational squares for $i=-1,0,1$. With $a=dq^2$ and $x_i=(1+ib)/q^2$, this makes $x_i-d,x_i,x_i+d$ squares. All are positive. Indeed $1\pm b$ are rational squares, so $b\in8\mathbf Z_2$ and $|b|\le1$; $a$ satisfies the same dyadic condition. The zero cases $b=\pm(1\pm a)$ are impossible by their 2-adic residues, and the remaining real square conditions give $|b|<1-a$.

The products of the three roots give $P_i\in E_d(\mathbf Q)$ with abscissa $x_i$. The split-cubic halving criterion says $P_i\in2E_d(\mathbf Q)$ because $x_i,x_i-d,x_i+d$ are all squares. The common center gives
```math
x_{-1}+x_1=2x_0 .
```
If $b\ne0$ these are three distinct abscissas. [Bekker and Zarhin, Theorem 2.1](https://arxiv.org/abs/1702.02255)

The rational torsion of $E_d$ is its full two-torsion. For example, at every good prime $p\equiv3\bmod4$, the odd cubic and the nonsquareness of $-1$ give $`\#E_d(\mathbf F_p)=p+1`$. Good primes $p\equiv3\bmod8$ bound the two-primary torsion order by four. For each odd prime $\ell$, choose by Dirichlet a good prime $p\equiv3\bmod4$ and $p\equiv1\bmod\ell$. Reduction then excludes $\ell$-torsion. Thus in rank one, choosing a generator $G$ modulo torsion, every $P_i$ is an even multiple of $G$.

Let $B_m$ be the positive square root of the reduced denominator of $x(mG)$. The primitive-divisor theorem for these curves gives a prime dividing $B_m$ and none of $B_1,\ldots,B_{m-1}$ at every even index $m>2$. The squarefree $d$ gives fourth-power-free coefficient $-d^2$. The short congruent-number equation is minimal, as checked for all squarefree $d$ in Heard's Lemma 2.1. For $d=2310$ the minimal model can also be checked directly. [Voutier and Yabuta, Theorem 1.3](https://arxiv.org/abs/1009.0872) · [Verzobio, proof for indices divisible by five](https://arxiv.org/abs/2001.09634)

Take the largest absolute index among the three multiples. The indices are distinct up to sign, so this is an even $m\ge6$. At a primitive prime of $B_m$ exactly one abscissa has negative valuation, at most $-2$. Its coefficient in the displayed relation is $1$ or $-2$. Even at the prime 2, that term still has negative valuation. The other two terms are integral at that prime. This contradiction proves $b=0$.

At zero the six radicals have independent sign choices, giving $2^6$ rational points. A point above $b=\infty$ would have a residue-field square root of $-1$ from the ratio of the two axial roots, so there are no further rational points on the smooth projective cover.

## An explicit sequence with no exceptions

PARI/GP gives $[1,1,0,[[-2100,44100]]]$ for the rank computation on $E_{2310}$. The upper bound is one and the listed point has infinite order. For $Q=(-2100,44100)$ one has $x(2Q)=221^2/4$. The sequence
```math
a_0=\frac{9240}{48841},\qquad
a_{n+1}=\frac{4a_n(1-a_n^2)}{(1+a_n^2)^2}\qquad(n\ge0)
```
is exactly $a_n=2310/x(2^{n+1}Q)$, by the duplication formula. For every root $e=0,\pm2310$, $x(2P)-e$ is a rational square. Consequently these $a_n$ are axial, strictly between zero and one, and in the squareclass $2310$. Equivalently $a_{n+1}/a_n=4(1-a_n^2)/(1+a_n^2)^2$ is a rational square whenever $a_n$ is axial. Finally $v_2(a_0)=3$, and the recurrence increases this valuation by two at every iteration. Hence all steps are distinct. The first successor is $4151994292934648160/6104955825985616161$.

The following GP commands verify the rank, minimality, starting point and first successor.

~~~gp
d=2310; E=ellinit([0,0,0,-d^2,0]); Q=[-2100,44100];
print([ellrank(E),elltors(E)[1..2],ellisoncurve(E,Q),ellorder(E,Q)]);
print([E.disc,ellminimalmodel(E).disc]);
print([d/ellmul(E,Q,2)[1],d/ellmul(E,Q,4)[1]]);
~~~

## Lifting the first two successors

Write $a^{(m)}=2310/x(2mQ)$, so $a_0,a_1,a_2$ correspond to $m=1,2,4$. For all three of these steps and for $m=3$, **every** rational point on the genus-seven curve lifts to the untwisted cover. Therefore each genus-seven curve has exactly eight rational points. In the usual parameter these have $t=0,\pm1,\infty$ and $z=\pm(1-a^2)$.

Here are the local tests. First compute the [matrix of local squareclass characters](cover-step-examples.md) for a single corner. If its kernel has dimension $k$, the four corners together have at most $2^{3k}$ possible ordered twists: the product is a square, so three classes determine the fourth. At an additional odd prime $p$ away from the denominator and corner support, test the whole tuple. For each $b\bmod p$ with $1\pm b$ squares, a nonzero corner residue must have the Legendre sign of its proposed class. A zero corner residue is allowed either sign. A pole of $b$ can occur only if $-1$ is a square modulo $p$. At a pole each corner differs from its corresponding axial square by a relative factor congruent to one, so all four signs must be positive. These are necessary conditions for rational points, making elimination by this sieve rigorous.

| $m$ | Initial candidate twists | Additional primes, in order | Counts after the successive tests |
|---:|---:|---|---|
| 1 | 1 | none | 1 |
| 2 | 512 | 19, 23, 29, 31, 41, 53 | 128, 48, 24, 6, 2, 1 |
| 3 | 1 | none | 1 |
| 4 | 4096 | 19, 23, 29, 31, 37, 41, 43, 53, 61, 79, 173, 241 | 1024, 384, 192, 144, 108, 70, 18, 8, 7, 5, 3, 1 |

The sole survivor in every row is the untwisted cover. Run the [family verifier](../code/check_step_2310_family.py) with `sage -python code/check_step_2310_family.py` to reproduce the rational steps, factorizations, kernels and counts. The infinitely many upstairs exclusions come from the primitive-divisor proof. The four downstairs classifications are exact individual computations.

## The original ranks and the lifting question

This gives an exclusion even when the three original elliptic factors have positive rank. At $9240/48841$ their positivity uses the [announced pointwise two-converse for the remaining factor](step-9240-rank.md). A second rank-one squareclass, $d=15$, gives an **unconditional example** at $a=240/289$, where explicit points and a certified central derivative establish positivity of all three original ranks. Each of these examples also has exactly eight rational points on the genus-seven curve before lifting. [Local criterion, four worked examples and verifier](cover-step-examples.md)

In fact $E_2$ has positive rank for every axial $a$. Put $L=(1-a)^2$, $M=(1+a)^2$ and $c=1-a^2$. The point $(0,c)$ on $Y^2=(X+1)(X+L)(X+M)$ has tangent slope $(L+M+LM)/(2c)$ of 2-adic valuation $-1$, since $L,M,c$ are odd units. Its double has abscissa of valuation $-2$, and repeated doubling decreases the valuation by two. Whether $E_0$ and $E_1$ are simultaneously positive at infinitely many steps in one excluded squareclass remains open in this work. [Geometric obstruction to a section-based proof](fixed-squareclass-rank-jumps.md)

The rank-one theorem uses the individual roots on the cover. For a general member of the sequence it computes all points upstairs. To obtain the eight-point assertion on the genus-seven curve also requires controlling the twists. The [local squareclass test](cover-step-examples.md) is sufficient on the steps where its matrix has full column rank. Weak Bombieri–Lang implies that at most finitely many steps in a fixed class can have any nonzero rational point downstairs, by the [fixed-squareclass surface argument](fixed-squareclass-rank-jumps.md#a-conditional-finiteness-result-before-lifting). For rank greater than one there is still an [unconditional finiteness theorem on the full cover](fixed-squareclass-descent.md).
