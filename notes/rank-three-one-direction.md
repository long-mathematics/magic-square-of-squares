# A single exceptional row direction forces high prime powers

**Proposed theorem · 8 December 2026.** Let $e^2$ be the center of a primitive magic square of nine distinct positive squares. For each $p^k\parallel e$, divide the [Gaussian valuation row](gaussian-descent.md#2-the-gaussian-encoding) by $k$ and identify a row with its negative. Call the resulting direction **full** if all four coordinates have magnitude one. Otherwise exactly one entry is exceptional, of magnitude strictly below one, possibly zero.

Suppose the matrix has rank three and there is just **one distinct nonfull direction**, repeated at any number of primes. Then the primitive kernel vector has absolute coefficients $M,M,N,N$ in some order, where
```math
1\lt N/M<6/5,\qquad N\ge23,\qquad \gcd(M,N)=1.
```
At **every** prime with that nonfull direction,
```math
N\mid 2k,\qquad k\ge12,\qquad |n_{pj}|/k=2M/N-1>2/3
```
for the exceptional column $j$. In particular, under the rank-three assumption the result applies if there is just one prime at which an opposite pair of roots has a nontrivial gcd.

Thus if no prime occurs to power 12 or higher in $e$, a rank-three square needs **at least two different nonfull directions**. The [endpoint theorem](rational-points.md) requires at least one genuinely intermediate entry. Another direction could have a zero entry. Even when just one prime is repeated in $e$, the primes of exponent one could supply these zero entries.

## 1. Two groups with aligned triples

Here is an obstruction independent of rank. Partition the center primes into two nonempty groups with products of full prime powers $P,Q$, so $e=PQ$. Suppose that in each group one can select three fixed columns that are extreme at every prime in the group, with the same relative signs throughout that group. The triples for the two groups may differ. **If there is any exceptional entry, this partition is impossible.**

We extend the [two-group argument](valuation-rank.md#2-aligned-triples-and-the-corner-contradiction), which in turn builds on [Schwarz's block arguments](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/prime-support/composite-blocks.md). We allow the unselected column to be extreme at some or even all primes of a group, with varying signs.

If the triples coincide, two of their three columns have the same relative sign in both groups by pigeonhole. This gives two columns equal up to sign, impossible since their absolute offsets would coincide. For the same reason, for distinct triples the two common columns have opposite relative signs between groups.

Write $a,b,c=a+b,d=a-b$ for the signed offsets, keeping center $e^2$. Choose the Gaussian primes over each group and put
```math
A=\prod_{p\mid P}\pi_p^{4v_p(P)},\qquad
B=\prod_{q\mid Q}\pi_q^{4v_q(Q)}.
```
Then $|A|=P^2$, $|B|=Q^2$, and each product is coprime to its conjugate. The three squared encodings $Z_j=z_j^2$ of the first triple can be aligned as $A W_j$ with $|W_j|=Q^2$ by choosing $Z_j$ or $-\bar Z_j$, which have the same imaginary part. For the signed offset relation $L$ on this triple, $A L(W)$ is real, so
```math
L(W)=h\bar A,\qquad 0<|h|P^2<\|L\|_1 Q^2,\qquad h\in\mathbb Z.
```
Indeed $\bar A$ divides $L(W)$ and the quotient is real. Nonvanishing follows from the [equal-length argument](gaussian-descent.md#3-obstruction-to-deleting-a-common-layer). Equality in the triangle bound would repeat absolute offsets. The coefficient sum $`\|L\|_1`$ is three if the omitted column is an edge, four if a corner. The other group gives a quotient $g$ with $0<|g|Q^2<4P^2$. In particular $0<|hg|<16$.

Call the group containing an actual exception $P$, and fix such a prime $p=\pi\bar\pi$ in it. A corner exception is impossible by the [second-difference proof](valuation-rank.md#2-aligned-triples-and-the-corner-contradiction). To recall the key step, for omitted corner $a$ the signed offsets $b-a,b,b+a$ give
$\Delta W=W_-+W_+-2W_0=h\bar A$.
Since $p^2\mid a$, the three $W_j$ are congruent units modulo $\bar\pi^2$. Expanding their inverses there gives $\Delta(1/W)\equiv-\Delta W/W_0^2\equiv0\bmod\bar\pi^4$. Conjugating and using $W\bar W=Q^4$ shows $\pi^4\mid\Delta W$, hence $p^4\mid h$, impossible. This uses just one actual exception.

We may therefore put the exception at $c$, negating $b$ to exchange $c,d$ if needed. The second triple omits $d$ or, after interchanging the corners, $a$. Align the first common column as $AB$ by choosing the Gaussian primes and, if needed, reversing all offsets. The other common column then has encoding $\pm A\bar B$ by the relative sign condition. Unit factors of squared encodings are just signs. Write $BV$ for the encoding of $c$ aligned on the second group. Both $V$ and $\bar V$ vanish modulo $\bar\pi^2$, since $p$ divides the unsquared Gaussian encoding of the exceptional column and $B$ is prime to $p$. In both cases below $AU$ encodes the column omitted by the second group and $U\bar U=B\bar B$.

### Both omissions are edges

Take $`a=\mathop{\mathrm{Im}}\nolimits(AB)`$ and $`b=\mathop{\mathrm{Im}}\nolimits(-\epsilon A\bar B)`$ with $\epsilon=\pm1$. Using $d=a-b$ and $c=a+b$, the latter with $`b=\mathop{\mathrm{Im}}\nolimits(\epsilon\bar A B)`$, gives
```math
U=B+\epsilon\bar B+h\bar A,\qquad
V=A+\epsilon\bar A+g\bar B,\qquad 0<|hg|<9.
```
Reduce modulo $\bar\pi^2$. From $V,\bar V$ we get $g\bar B=-A$, $gB=-\epsilon A$. Consequently $gU=-2\epsilon A$ and $g\bar U=(hg-2)A$. The norm identity multiplied by $g^2$ gives
```math
p^2\mid 3-2hg.
```
Indeed $\epsilon A^2$ is a unit and $\bar\pi^2$ divides a rational integer exactly when $p^2$ does. This odd integer has magnitude at most 19, while $p^2\ge25$.

### The second omission is a corner

Now $`b=\mathop{\mathrm{Im}}\nolimits(AB)`$ and $`d=\mathop{\mathrm{Im}}\nolimits(\epsilon A\bar B)`$. The identities $a=b+d$, $c=2b+d$ give
```math
U=B+\epsilon\bar B+h\bar A,\qquad
V=2A-\epsilon\bar A+g\bar B,\qquad 0<|hg|<12.
```
Here $g$ is even. Indeed the real parts of the squared encodings are odd, so the real part of $BV-2AB+\epsilon\bar A B=gQ^4$ is even. Modulo $\bar\pi^2$ we have $g\bar B=-2A$, $gB=\epsilon A$, $gU=-\epsilon A$ and $g\bar U=(hg-1)A$. The norm identity now gives
```math
p^2\mid 3-hg.
```
This integer is odd and has magnitude at most 14. The contradiction completes the proof. In neither case did we divide by $g$ or assume any prime of $Q$ has an exception.

## 2. Rank three forces paired coefficients

Assume just one nonfull direction. Full rows must span at least two dimensions to reach rank three. Three independent full rows would force the already excluded [four unit coefficients](rank-three-characters.md#statement) by the cofactor argument there. Thus the full rows span exactly two dimensions. They give precisely two directions. Indeed a linear combination of two independent sign rows can be a sign row only if $|\alpha+\beta|=|\alpha-\beta|=1$.

If these rows agree up to sign on three columns, put all full rows in one group and the nonfull rows in the other. Section 1 rules this out. They therefore agree on two columns and disagree on two. Adding and subtracting their two kernel equations shows that the coefficients agree in magnitude within each pair. A zero pair would force the other two columns equal up to sign. Equal weights on all four columns are excluded, so the primitive weights are $M,M,N,N$ with $0<M<N$ coprime.

In an exceptional row the exceptional column must carry weight $N$. Otherwise the other three terms have signed sum of magnitude at least $M$, which cannot be canceled. After absorbing coefficient signs, the two lighter entries must agree since otherwise the full heavy term cannot be canceled. The latter must oppose their sum. Hence
```math
|n_{pj}|/k=|2M-N|/N,\qquad N\mid 2k.
```
All exceptions are in one column. The [uniform gap](rank-three-gap.md) gives $N/M<4/3$. The [sharper estimate](rank-three-gap-extension.md#2-the-remaining-interval-above-65) gives $N/M\le6/5$. Section 3 below uses only the former bound, excludes equality in the latter, and gives $N\ge23$. Thus $2M/N-1>2/3$.

The [varying-weight argument](rank-three-gap-extension.md#3-effective-finiteness-as-the-weights-vary) now gives an effective finiteness result directly in terms of the Gaussian exponents. For any fixed rational $0<\delta<1$, there are only effectively finitely many primitive squares in this class with $|n_{pj}|/k\le1-\delta$. Indeed this inequality gives $N/M\ge1/(1-\delta/2)$.

## 3. A finite calculation valid at all center heights

This step only requires paired weights and a single exceptional column. Use the [two discriminants](rank-three-pairs.md#1-two-determinant-tests) and the [common choice of sign](rank-three-pairs.md#7-an-effective-procedure-for-a-single-exceptional-column) proved there. Let $z$ be the real part of the rational square phase $q$ and $D$ its positive denominator. Thus $0<|z|<1$, $(1\pm z)/2$ are rational squares, and $D$ is an odd square supported on split primes. For $T_j=T_j(z)$ there is a rational square $w^2=\Delta$ of one of the following forms, with $|w|\le5$.
```math
4T_N^2+T_M^2-1,\qquad T_N^2+4T_M^2-1,\qquad
(x-y+1)^2+4(1+x)(1-y),\quad (x,y)=(\pm T_N,\pm T_M).
```

For each coprime $5\le N\le22$, $3N/4<M<N$, and each of the six forms, compute the polynomial part $R$ at infinity of $\sqrt\Delta$ with positive leading coefficient by matching degrees $2N$ down to $N$. The code checks $F=\Delta-R^2\ne0$, $s=\deg F<N$, and that the coefficient denominator $b$ of $R$ is a power of two. It checks every rational root of $F$ against the necessary conditions on $z$ above, excluding $w=R$. For $p\mid D$ choose the common sign of $w$ so that
```math
v_p(w+R)=-Nv_p(D).
```
Since $v_p(F(z))\ge-sv_p(D)$, we get $D^{N-s}\mid b(w-R)$ in the integers. Integrality away from $D$ follows from the square equation and $bR\in\mathbb Z[z]$. Expanding $R=\sum r_jT_j$ gives
```math
D^{N-s}\le b\left(5+\sum_j |r_j|\right).
```
This bounds the phase denominator independently of all primes supplying full rows.

A rational square root of $q$ gives a primitive Pythagorean triple. Thus with coprime integers $u>v>0$ of opposite parity,
```math
D=(u^2+v^2)^2,\qquad z=\pm\frac{D-8u^2v^2}{D}.
```
The fraction is reduced since $u^2+v^2$ is odd and prime to $uv$. Either sign of $z$ is covered by the six discriminants. The checker bounds $u^2+v^2$ separately for each form by an exact integer root, enumerates up to their maximum, filters by quadratic residues at 18 primes $3\bmod4$ (automatically prime to $D$), and checks any survivors within each bound by an integer square test after multiplying by $D^{2N}$. Smaller $N$ are impossible by the strict gap. This completes the exclusion through 22, hence $k\ge12$ since $N\mid2k$.

## Reproduction

Run the first [sign check](../code/check_rank_two_triples.py) with ordinary Python and the second [finite calculation](../code/check_rank_runge.py) with SageMath-enabled Python.

~~~sh
python3 code/check_rank_two_triples.py
sage -python code/check_rank_runge.py
~~~

The first checks 240 signed quotient cases and 28 pairs of full directions. The second checks 37 coprime weight ratios, covering 3,282,218 parameter pairs counted across ratios. The largest bound on $u^2+v^2$ is 11,753,135. No admissible square survives. The calculation gives no cutoff on $N$ beyond which this method would settle all remaining cases.
