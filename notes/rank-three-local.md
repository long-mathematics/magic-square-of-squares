# Local restrictions at an exceptional center prime

**Research note · 8 December 2026.** The [full-row sieve](rank-three-primes.md) compares four phases with equal pole orders. Here we allow different pole orders. The resulting conditions apply to any integral relation, including at primes with an intermediate exponent. We also give a signed reciprocity obstruction that needs no rank assumption and an elementary exclusion of two of the Schwarz patterns.

## 1. A power test with unequal valuations

Use the [Gaussian encoding](gaussian-descent.md) with signed, **unnormalized** offsets $D_a=a,D_b=b,D_c=a+b,D_d=a-b$ and center $e^2$. Choose the phases with their real parts $1\bmod4$ as in the [character note](rank-three-characters.md). Thus

```math
U_i=\prod_{p\mid e}\left(\frac{\pi_p}{\bar\pi_p}\right)^{2n_{pi}},
\qquad \mathop{\mathrm{Im}}\nolimits U_i=D_i/e^2.
```

There is no extra sign. Each individual factor $\pi_p^4/p^2$ has real part $1\bmod4$ and imaginary part divisible by eight, so the normalization forces the plus sign. This fixes the column orientations throughout. A relation $Nh=0$ gives $\prod_i U_i^{h_i}=1$.

Fix $p^k\parallel e$ with exception $j$. Write $m=|n_{pj}|<k$, $\ell=k-m$, $M=e/p^k$. For each nonzero entry put $`\epsilon_i=\mathop{\mathrm{sgn}}\nolimits(n_{pi})`$, $v_i=\epsilon_i h_i$. At a zero entry use $\epsilon_j=1$ and $v_j=h_j$. Write $S=\sum_{i\ne j}v_i$. The valuation relation is

$$
kS+mv_j=0.
$$

Choose the embedding into $\mathbb Q_p$ at $\bar\pi_p$, writing $I$ for the image of $i=\sqrt{-1}$. The numbers $L_i=p^{2|n_{pi}|}U_i^{\epsilon_i}$ are unit squares there, and $\prod L_i^{v_i}=1$. When $n_{pi}\ne0$ the difference of a phase and its inverse gives

$$
L_i\equiv\frac{2I\epsilon_i D_i}{M^2p^{2(k-|n_{pi}|)}}\pmod{p^{4|n_{pi}|}}.
$$

In particular the three ordinary offsets have a common scale $A$ modulo $p^{2\ell}$, with multipliers in the following table. An empty entry denotes the exception.

| $j$ | $A$ | $a$ | $b$ | $c$ | $d$ |
|---|---|---:|---:|---:|---:|
| $a$ | $b$ | | 1 | 1 | $-1$ |
| $b$ | $a$ | 1 | | 1 | 1 |
| $c$ | $a$ | 1 | $-1$ | | 2 |
| $d$ | $a$ | 1 | 1 | 2 | |

Write $\delta_i$ for the sign of a displayed multiplier. Set
```math
s=\prod_{i\ne j}(\epsilon_i\delta_i)^{v_i},\qquad
w=\begin{cases}0&j\text{ a corner},\\v_{j'}&j\text{ an edge with other edge }j'.\end{cases}
```

**Power test.** If $h_j\ne0$, put $q=\gcd(|S|,|v_j|)$. Then

```math
\boxed{s\,2^{-w}\text{ is a }2q\text{-th power modulo }p^{2\ell}.}
```

Indeed the ordinary product modulo $p^{2\ell}$ is $`s\,2^w(2IA/M^2)^S`$. Both $2IA/M^2$ and $L_j$ are squares. For the former use $2I=(1+I)^2$ and $A\equiv e^2+A\bmod p$, a nonzero square. Hence $`s\,2^{-w}=(2IA/M^2)^S L_j^{v_j}`$ modulo the indicated power. This keeps $L_j$ exact, so there is no loss of precision when $m$ is small or zero.

For instance at a corner with $p\equiv5\bmod8$ and even $q$, one must have $s=1$. At an edge, even $q$ and odd $w$ require 2 to be a fourth power modulo $p$, since $p\equiv1\bmod8$. The finite test is an exponentiation in the cyclic unit group of order $N=p^{2\ell-1}(p-1)$. Raise $`s\,2^{-w}`$ to $N/\gcd(N,2q)$ and require 1.

## 2. When the exceptional coefficient is zero

If $h_j=0$, then $S=0$ and the same calculation yields $`s\,2^w\equiv1\bmod p^{2\ell}`$.

* For an **edge** and $w\ne0$, this forces $p^{2\ell}\mid 2^{|w|}\pm1$. Since $p\equiv1\bmod8$, this is impossible for $1\le |w|\le67$. The [factorization certificate](../code/check_rank_local.gp) checks the finite range and the first arithmetically possible exponent, $17^2\mid2^{68}+1$. This last divisibility does not assert existence of a square.
* For a **corner**, one must have $s=1$. Put $y=D_j/A$. In the table, the two edge multipliers are modified exactly by the factors $1+y$ and $1-y$, respectively. Using the original precision of the ordinary phases gives
```math
(1+y)^{v_c}(1-y)^{v_d}\equiv1\pmod{p^{4k}}.
```
If $m>0$, then $v_p(y)=2\ell$, so the linear term forces $p^{2\ell}\mid v_c-v_d$. If $m=0$, then $v_p(y)\ge2k$ and the quadratic error already vanishes modulo $p^{4k}$. Thus $v_p(D_j)+v_p(v_c-v_d)\ge4k$.

The corner difference cannot vanish for a primitive relation in a valid square. Otherwise $S=0$ gives magnitudes $0,1,1,2$ after division by the gcd, [already excluded](rank-three-characters.md#a-doubled-coefficient). Consequently an intermediate exception at a zero-coefficient corner is impossible whenever $|h_c|+|h_d|<25$. In the balanced case a difference prime to $p$ forces $p^{4k}\mid D_j$, doubling the usual guaranteed exponent.

## 3. A signed quartic test and a rank-independent exclusion

For an offset write $g_i=\gcd(x_i,y_i)$ where $x_i^2=e^2+D_i$, $y_i^2=e^2-D_i$. Then $v_p(g_i)=k-|n_{pi}|$. Write $\chi_p$ for the Legendre symbol and $Q_p(z)=z^{(p-1)/4}$ on nonzero squares modulo $p$. The dyadic phase normalization restores the sign at primes $5\bmod8$ that was discarded in the [unsigned quartic test](quartic-reciprocity.md).

For $n_{pi}\ne0$, let $l_i=k-|n_{pi}|$. We have
```math
Q_p\left(2I\epsilon_i D_i/p^{2l_i}\right)=\chi_p(g_i/p^{l_i}).
```

Indeed $e^2U_i$ is $g_i^2$ times a fourth power of a Gaussian integer, directly from its product formula. This holds also for $e^2/U_i$. Select the one with smaller valuation, divide out $p^{2l_i}$ and reduce modulo the chosen Gaussian prime. Its residue is $2I\epsilon_i D_i/p^{2l_i}$, proving the identity. For two ordinary offsets the choice of $I$ disappears on taking their ratio.

**Theorem.** Suppose every center prime is $5\bmod8$ and each has an exception. Write $A,B$ now for the products of the **full prime powers in the center** with exceptions at $a,b$ respectively. No edge exception is possible, so $AB=e$. Then $A,B>1$, and at least one of the following functions must take **both signs** on its domain.
```math
p\mid A\ \longmapsto\ \chi_p(g_b),\qquad
p\mid B\ \longmapsto\ \chi_p(g_a).
```
In particular such a square is impossible if the center primes are pairwise quadratic residues, or if both corner gcds are squares. The statement permits arbitrary intermediate exponents.

**Proof.** Both edge gcds equal 1. At a prime in $A$, the ordinary offsets $b,c,d$ are proportional to $1,1,-1$ modulo $p$. Since $Q_p(-1)=-1$, the signed test gives $\epsilon_d=-\epsilon_c$ and $\epsilon_b=\epsilon_c\chi_p(g_b)$. In $B$ the ordinary offsets $a,c,d$ agree, giving $\epsilon_d=\epsilon_c$ and $\epsilon_a=\epsilon_c\chi_p(g_a)$. If one group were missing then $U_c=U_d^{\pm1}$ and the absolute offsets would coincide.

Choose row signs with $\epsilon_c=1$. Let $X,Y$ be the products of the phases $(\pi_p/\bar\pi_p)^{2k}$ over $A,B$ respectively. If the displayed functions are constant, say $\sigma,\tau$, the four phases have the form
```math
U_c=XY,\quad U_d=Y/X,\quad U_b=X^\sigma Y',\quad U_a=Y^\tau X'.
```
Here $X',Y'$ use the exceptional exponents in the respective groups. Write $X=X_1+iX_2$ and similarly for the other phases. The identity $b=(D_c-D_d)/2$ gives
```math
X_2(Y_1-\sigma Y'_1)=X_1Y'_2.
```
Therefore $B^2(Y_1-\sigma Y'_1,Y'_2)$ is parallel to the primitive integral vector $A^2(X_1,X_2)$. Primitivity follows from using only one Gaussian prime above each prime in $A$. Both coordinates of the first vector are even integers, since each scaled phase has odd real part and even imaginary part. The vector is nonzero, since equality would force $Y'_2=0$ and $Y_1=\pm1$, impossible by unique factorization. Its length is strictly less than $2B^2$ because $|Y_1|<1$. As an even integral multiple of the primitive vector, it has length at least $2A^2$. This gives $A<B$. Using $a=(D_c+D_d)/2$ gives $B<A$, a contradiction. $\square$

**Rank-three refinement.** Exactly one function must vary if there is a nonzero relation. In fact the normalized rows in $A$ and $B$ have forms
```math
(u,\sigma,1,-1),\qquad(\tau,v,1,1),\qquad |u|,|v|<1.
```
Variation of $\sigma$ forces $|h_b|<|h_a|$ if $h_a\ne0$, by subtracting the two row equations. If $h_a=0$ it forces $h_b=0$, and the two groups then imply $h_c=h_d=0$. Variation of $\tau$ forces the reverse strict inequality. Thus both cannot vary. The constant group by itself still gives its half of the preceding length argument. For example, if $\sigma$ varies and $\tau$ is constant, then $B<A$.

## 4. Two explicit patterns with a half-size intermediate entry

Consider the two rows of the [Schwarz class table](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/coupled-p2qr-scan/class_table.h) labeled `I2:0000/*001/01*1` and `I2:0000/*011/01*1`. We prove a version for groups of primes. Suppose $e=P^2QR$, where $P,Q,R>1$ are pairwise coprime and **$Q$ is a prime power**. Assume the following group rows up to independent row and column signs. Each prime uses the indicated row multiplied by its exponent in the group product.

| Group | $a$ | $b$ | $c$ | $d$ |
|---|---:|---:|---:|---:|
| $P$ | $-2$ | $-2$ | $-1$ | $-2$ |
| $Q$ | 0 | $-1$ | $\pm1$ | 1 |
| $R$ | $-1$ | 1 | 0 | 1 |

Then no such square exists. Here $P,R$ may be composite. Both are supported on primes $1\bmod8$ since each has the edge exception $c$.

Write $X,Y,Z$ for the phases of the three groups, with exponents from $P,Q,R$ as in Section 3. Up to individual signs of the imaginary parts the four offsets divided by $e^2$ come from

$$
X^{-2}Z^{-1},\qquad X^{-2}Y^{-1}Z,\qquad X^{-1}Y^{\pm1},\qquad X^{-2}YZ.
$$

**At $Q$.** Orient the three ordinary columns to have exponent $-1$ at $Q$, by inverting phases where needed. The residual monomials after removing $Y^{-1}$ are $X^{-2}Z,X^{\pm1},X^2/Z$. The ordinary offsets agree up to fixed signs modulo $Q^2$ because $Q^2\mid a$. As in the [two-column comparison](rank-three-primes.md#2-a-comparison-that-works-for-composite-groups), the residual monomials agree up to signs in the Gaussian residue ring to order $Q^2$ at the common pole. Multiplying the first and third shows $X^2\equiv\pm1$ there.

Write $X=\xi^4/P^2$ with $\xi=u+iv$ primitive of norm $P$. Since $X^{-1}=\bar X$, one coordinate of $\xi^4$ is divisible by $Q^2$. Those coordinates factor as
```math
4uv(u-v)(u+v),\qquad (u^2-v^2-2uv)(u^2-v^2+2uv).
```
No odd prime divides two factors within either product. The linear factors have absolute value at most $\sqrt{2P}$ and the quadratic ones at most $\sqrt2 P$. No factor is zero, by primitivity and $P>1$ odd. The prime-power hypothesis gives $Q^2\le\sqrt2 P$.

**At $R$.** We have $R^2\mid D_c$ and $D_d\equiv-2b\bmod R^2$. The columns for $b,d$ already agree at $R$, and their quotient involves only $Y^2$ or its inverse. Thus at the common pole at each prime power in $R$ we have $Y^2\equiv\pm2$, taking the quotient in the order $d/b$. The sign is the same throughout $R$, because the original column signs are fixed. Put $Y=\rho^4/Q^2$, $N(\rho)=Q$. Taking norms gives
```math
R^2\mid 5Q^4\pm4\mathop{\mathrm{Re}}\nolimits(\rho^8),\qquad R<3Q^2.
```
Indeed the norm of $\rho^8\pm2Q^4$ has a factor $Q^4$ coprime to $R$. The remaining factor is positive and strictly less than $9Q^4$ since $Y^2$ is nonreal.

**At $P$.** The three columns $a,b,d$ are aligned. The corresponding signed sum of squared encodings is a nonzero real integer by the [equal-length argument](gaussian-descent.md#3-obstruction-to-deleting-a-common-layer). It is divisible by $P^8$ because the aligned side of each Gaussian prime divides all three terms to that order and the sum is real. Its absolute value is below $3e^2$, so $P^4<3Q^2R^2$.

Combining gives $Q^8\le4P^4<108Q^6$, hence $Q^2<108$. A prime power supported on primes $1\bmod4$ in this range can only be 5. But for $Q=5$ the same inequalities require $18\le P\le25$, impossible for a nontrivial product of primes $1\bmod8$. This proves both exclusions.

## Reproduction

Run `gp -fq code/check_rank_local.gp` from the repository root to verify the bounded factorization, the signed quartic formula on a family of Gaussian encodings, and the small inequalities. The all-height statements use the arguments above.
