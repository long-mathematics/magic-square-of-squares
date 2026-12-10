# Composite-block exclusions for valuation types 1123, 1223 and 1234

**Research note · 8 December 2026**

A pair of divisibility conditions from two different edge offsets can force an exact equality over the rationals. This rules out the following rank-three pattern for arbitrarily many primes of arbitrarily large exponent. Section 5 also eliminates 1223 and restricts 1234. None of these statements excludes rank three as a whole.

## 1. The row pattern

Use the [Gaussian valuation matrix](valuation-rank.md), with columns in the signed order $a,b,c=a+b,d=a-b$. Divide each row by the exponent of its center prime. Suppose the rows, up to signs of rows and columns, belong to the following three types, each present.

| Group | $a$ | $b$ | $c$ | $d$ |
|---|---:|---:|---:|---:|
| $P$ | 0 | 1 | 1 | −1 |
| $Q$ | 1 | 1 | 0 | −1 |
| $R$ | 1 | −1 | 1 | 0 |

The letters denote products of the prime powers in the groups. They are pairwise coprime odd integers greater than one and the center root is $e=PQR$. The kernel vector is $(1,2,1,3)$, explaining the sorted label 1123. The corners have coefficients 1 and 2. Equivalently, in the order of the coefficients $(1,1,2,3)$, the three rows are $(0,1,1,-1),(1,0,1,-1),(1,1,-1,0)$. These are the only such rows up to sign with entries in $`\{-1,0,1\}`$ and at most one zero, as one sees by taking the signed sums. Rank three requires all three types. Exchanging corners or reversing a corner sign allows any equivalent placement.

**Claim.** This pattern is impossible.

The use of composite groups follows [Schwarz’s Gaussian block argument](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/prime-support/composite-blocks.md). We add a product of two integral quotients and an elimination step. No priority claim is intended.

## 2. Normalize the signs

For the $P$-group the associated rational complex number of absolute value one is

$$
x_0=\prod_{p\mid P}(\pi_p/\bar\pi_p)^{2v_p(P)}.
$$

Choose each $\pi_p$ above $p$ to match its row sign. Define $y_0,z_0$ similarly for $Q,R$. The independent column signs can be absorbed by conjugating individual squared encodings, which only reverses the corresponding imaginary part. Gaussian units in the unsquared encodings also produce signs after squaring. Thus the four offsets divided by $e^2$ are the imaginary parts of

$$
s_a y_0z_0,\quad s_b x_0y_0/z_0,\quad s_c x_0z_0,\quad -s_d x_0y_0
$$

for signs $s_j$. Simultaneously negate all offsets if needed, multiplying them by $s_a s_c s_d$. Put $x=s_a s_b x_0$, $y=s_b s_c y_0$, $z=s_b s_d z_0$. The two magic equations are now exactly

```math
\mathop{\mathrm{Im}}\nolimits(yz+xy/z-xz)=0,\qquad
\mathop{\mathrm{Im}}\nolimits(yz-xy/z+xy)=0. \tag{1}
```

The numbers $x,y,z$ are multiplicatively independent even modulo roots of unity, by their disjoint nonempty prime supports. Each is a square of a rational unit vector because $-1=i^2$. In particular

$$
x=\xi^2/P^2,\qquad \xi=u+iv\in\mathbb Z[i],\qquad
u^2+v^2=P^2,\qquad Y=Q^2y,\qquad Z=R^2z.
$$

Here $uv\ne0$, and $Y,Z$ are Gaussian integers with odd real parts and even imaginary parts. Indeed they are signed products of fourth powers of Gaussian integers of odd norm.

## 3. Two local tests force a global equality

For a unit complex number $t$ write $`[t]=t-t^{-1}=2i\mathop{\mathrm{Im}}\nolimits t`$. At each $p^k\parallel P$, use the Gaussian prime at which $x$ has valuation $-2k$. Both $y$ and $z$ are units there. Divide (1), written with brackets, by $x$ and reduce modulo this Gaussian prime to exponent $2k$. The terms independent of $x$ drop out and the two equations give

$$
y/z-z=0,\qquad -y/z+y=0.
$$

Hence $z=y=1$ in that residue ring. Inversion is conjugation on these phases, so the same holds at the conjugate Gaussian prime. Combining all such congruences gives $y\equiv z\equiv1\pmod{P^2}$.

At each prime of $Q$ choose the side where $y$ has a pole and divide the first equation by $y$. At each prime of $R$ do the same with $z$ and the second equation. The surviving terms are $z+x/z$ and $y+1/(xy)$ respectively. Again the inverse congruence gives the conjugate one. Thus

$$
x/z^2\equiv-1\pmod{Q^2},\qquad xy^2\equiv-1\pmod{R^2}.
$$

All congruences use denominators prime to the indicated modulus. A norm-one number $t$ satisfying $t^2\equiv-1$ has $t+\bar t\equiv0$. Apply this with $t=(\xi/P)\bar z$ and $t=(\xi/P)y$ respectively. This produces two integers

```math
U=\frac{\mathop{\mathrm{Re}}\nolimits(\xi\bar Z)}{Q^2},\qquad
V=\frac{\mathop{\mathrm{Re}}\nolimits(\xi Y)}{R^2}.
```

Modulo $P^2$ the numerator of $U$ is $uR^2$ and that of $V$ is $uQ^2$. Consequently $UV\equiv u^2\pmod{P^2}$. Also $U\equiv V\equiv u\pmod2$ by the parity of $Y,Z$. Since $|UV|\le P^2$ and $0<u^2<P^2$, the difference $UV-u^2$ is a multiple of $2P^2$ of absolute value strictly below $2P^2$. We conclude that **$UV=u^2$**.

Expand twice the product of the real parts and divide by $P^2$. We obtain the extra equation

```math
\mathop{\mathrm{Re}}\nolimits(yz+xy/z)=1+\mathop{\mathrm{Re}}\nolimits x. \tag{2}
```

## 4. Elimination

Set $\langle t\rangle=t+t^{-1}$. After clearing denominators the three equations (1)–(2) say that the following three polynomials in $x$ vanish:

$$
\begin{aligned}
F_1&=xyz\big([yz]+[xy/z]-[xz]\big),\\
F_2&=xyz\big([yz]-[xy/z]+[xy]\big),\\
F_3&=xyz\big(\langle yz\rangle+\langle xy/z\rangle-2-\langle x\rangle\big).
\end{aligned}
$$

Their coefficient matrix in the basis $1,x,x^2$ annihilates $(1,x,x^2)^t$. Its determinant factors as

$$
-yz(y+1)(y-z)(z+1)(yz-1)(yz-2y+2z-1).
$$

Multiplicative independence excludes all but the final factor. Therefore $y=(2z-1)/(2-z)$. Substitute this into $F_1,F_3$ and multiply each by $(2-z)^2$. The resulting expressions are

$$
\begin{aligned}
(z-1)(z^2-z+1)\big((2z-1)x^2+4(z+1)x-z+2\big),\\
(z-1)(z+1)\big((2z-1)x^2+4(z^2-1)x+z^2-2z\big).
\end{aligned}
$$

The factors outside the final parentheses cannot vanish because $z$ is not a root of unity. Subtracting the two remaining quadratics gives $(z-2)(z+1)(4x+1)=0$, impossible for these unit vectors. This proves the claim.

## Reproduction and limits

Run [the checker](../code/check_rank_blocks.py) with Python 3. It verifies all 16 sign choices and the polynomial identities by exact rational interpolation. The coefficient determinant has degree at most six separately in each of $y,z$, since every entry has degree at most two in each. Seven distinct values per variable therefore suffice. After substitution and denominator clearing, the degrees in $x,z$ are at most two and four, so a three-by-five grid suffices. The local and height arguments above are deductive.

The proof uses whole prime-power blocks with zero or extreme exponents. A prime whose exceptional index has absolute value strictly between zero and its maximum can give a different row even for the same kernel vector. This result makes no inference about such rows.

## 5. A triple bound eliminates 1223 and restricts 1234

Continue to assume normalized valuation entries in $`\{-1,0,1\}`$. For each kernel below label its columns $A,B,C,D$ in order of increasing absolute coefficient. These letters are positions, independent of their assignment to corners or edges. There are precisely three row directions up to sign in each case, by [the row enumeration](rank-three-primes.md#1-what-an-endpoint-row-means). All must occur. Orient the columns so the full row is positive. We obtain

| Type | $P$ | $Q$ | $R$ |
|---|---|---|---|
| 1223 | $(1,1,1,1)$ | $(1,0,-1,-1)$ | $(1,-1,0,-1)$ |
| 1234 | $(1,1,1,1)$ | $(1,0,-1,-1)$ | $(1,-1,1,0)$ |

As before, each letter denotes the product of the corresponding prime powers and $e=PQR$.

For any three labels take the nonzero **real** sum of their squared Gaussian encodings with the coefficients of their signed offset relation. Its absolute value is below $4e^2$, by the equal-length argument of [the Gaussian note](gaussian-descent.md#3-obstruction-to-deleting-a-common-layer). In a group where the three signs are identical and nonzero, this integer is divisible by the fourth power of the group product. When the signs are two identical signs and a zero, it is divisible by the square. Both statements follow by taking the common Gaussian prime factors on the aligned side, then using reality. This is the [arbitrary-triple inequality of Schwarz](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/d35c18fd28ed6606e3d0c26c833c2fc2f8c73491/research/prime-support/composite-blocks.md).

**1223.** On $B,C,D$ the rows are $(1,1,1),(0,-1,-1),(-1,0,-1)$. Hence $P^4Q^2R^2<4e^2$, which contradicts $P>1$ odd. This is independent of the corner placement.

**1234.** On $B,C,D$ and $A,C,D$ the same test gives respectively

$$P<2R,\qquad P<2Q.$$

We now use [the two-column comparison](rank-three-primes.md#2-a-comparison-that-works-for-composite-groups). If a group is balanced at a corner, compare any two other labels. If it is balanced at an edge, compare the two corners. Align the pair to equal signs in the chosen group. The square of its product is strictly smaller than the product of the other group sizes raised to their absolute exponent differences.

- When $B$ is a corner, the $Q$-comparison of $C,D$ gives $Q^2<R$. If $D$ is also a corner, comparing $A,C$ for $R$ gives $R<Q$. Otherwise the other corner is $A$ or $C$. Either comparison with $B$ for $R$ gives $R^2<P^2Q<4Q^3$. Together with $Q^2<R$ this would force $Q<4$.
- When $D$ is a corner, the $R$-comparison of $A,C$ gives $R<Q$. If the other corner is $C$, the $Q$-comparison of $C,D$ gives $Q^2<R$. Thus it remains to treat corners $A,D$. Comparing them for $Q$ gives $Q^2<P^2R$.

In this last case a second-difference argument gives $R^8<2e^2$. Here are the details, since $R$ may contain several primes. With $d$ the corner offset at $D$ and $a$ the other corner offset, the three signed offsets $a-d,a,a+d$ have squared Gaussian encodings $W_-,W_0,W_+$ of absolute value $e^2$. Choose each orientation so all three are units on the selected side of every prime of $R$, possible because the normalized row direction is common. Negating an encoding supplies the desired sign. Then $H=W_-+W_+-2W_0$ is a nonzero even rational integer of absolute value below $4e^2$.

Fix $r^k\parallel R$ and use the selected Gaussian valuation. The conjugates have valuation $4k$, so $H=\bar H$ has valuation at least $4k$. The differences $W_\pm-W_0$ have valuation at least $2k$, since $R^2\mid d$ and the conjugates vanish to order $4k$. Expanding reciprocals to first order gives $\Delta(1/W)\equiv-H/W_0^2\equiv0$ modulo the Gaussian prime to order $4k$. Now $\bar W_j=e^4/W_j$, so $H=\bar H$ has valuation at least $8k$. Hence $2R^8\mid H$, as claimed.

Consequently

$$R^6<2P^2Q^2<2P^4R<32R^5.$$

It follows that $R<32$. All prime divisors are $1\bmod4$, so $R$ is a single prime power (the two smallest distinct such primes have product 65). The [corner inequality for a single prime power](prime-bounds.md) now gives $`R^5<\sqrt8\,e`$, since $R^2\mid d$. Hence $R^8<8P^2Q^2<128R^5$, so $R^3<128$ and $R=5$. But $P<2R=10$ cannot be a nontrivial product of primes $1\bmod4$ coprime to 5.

This leaves only **corners $A,C$ and edges $B,D$** for 1234 under the stated normalized-row hypothesis. In particular both balanced groups are edge groups. The $R$-comparison of $A,C$ still requires $R<Q$.

## 6. The last 1234 placement requires at least five center primes

For corners $A,C$ the omitted-$`A`$ triple has coefficient magnitudes $2,1,1$. All real parts of squared encodings are odd, so the real sum is even. The odd divisor $P^4Q^2$ therefore gives the sharper bound $P^2<2R^2$.

In the $P,Q,R$ phase notation the oriented columns are $xyz,x/z,xz/y,x/y$ up to signs. Comparing the corners for the $R$-group uses their quotient $y^2$. For the $Q$-group they have opposite exponents, so use their product $(xz)^2$. As in the two-column comparison this gives

* $R^2$ divides one coordinate of a Gaussian fourth power with base norm $Q$.
* $Q^2$ divides one coordinate of a Gaussian fourth power with base norm $PR$.

In each case the base $u+iv$ is primitive, since it uses only one prime above each rational prime. Its norm $M$ is odd and greater than one. Both coordinates of the fourth power are nonzero. We record two facts for a coordinate divisible by $L^2$, with $L$ odd.

1. If $L$ is a prime power then $L^2\le\sqrt2 M$. Indeed the coordinates factor as $4uv(u-v)(u+v)$ and $(u^2-v^2-2uv)(u^2-v^2+2uv)$. In either product no odd prime divides two factors by coprimality. Each linear factor has magnitude at most $\sqrt{2M}$ and each quadratic factor at most $\sqrt2 M$ by Cauchy–Schwarz.
2. The absolute quotient is at least four. This follows for the imaginary coordinate from divisibility by four. The real coordinate is $`1\bmod8`$, so a smaller absolute quotient could only be 1. Its complementary coordinate would then have square $`M^4-L^4`$. This is impossible by Fermat’s right-triangle theorem, since the triangle with legs $`2M^2L^2,M^4-L^4`$ and hypotenuse $`M^4+L^4`$ would have positive square area. Equivalently, rescale to area one and use [the rank-zero curve <i>E</i><sub>1</sub>](rank-three-characters.md#elliptic-certificates), via the usual map from legs $`a,b`$ and hypotenuse $`c`$ to $`((a+c)/b,2(a+c)/b^2)`$.

If $R$ is a prime power, $R^4\le2Q^2$. The second quotient is at most $P^2R^2/Q^2<2R^4/Q^2\le4$, a contradiction. If $Q$ is a prime power, $Q^2\le\sqrt2 PR<2R^2$. The first quotient is then at most $Q^2/R^2<2$, another contradiction. Thus both groups contain at least two distinct primes, in addition to those of $P$.

The [common-phase calculation](rank-three-finiteness.md#the-last-placement-of-1234) now eliminates this placement altogether. It only needs the coordinate divisibility above and the impossibility of quotient 1, without the preliminary count of primes.
