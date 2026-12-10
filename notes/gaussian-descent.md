# What goes wrong when we remove a Gaussian prime

**Research note · 8 December 2026.** We examine a proposed infinite descent. The obstruction below is a deduction from the Gaussian encoding. The underlying valuation and alignment arguments already occur in the [Schwarz project, §§1–7](https://github.com/uwe-schwarz/magic-squares-of-squares/blob/main/research/prime-support/block-balance.md). We make no priority claim.

## 1. What a descent must produce

Let $e^2$ be the center of a hypothetical magic square of nine distinct positive squares. First divide the roots by their common gcd, so the square is primitive. The nine resulting integer square roots have gcd one. The common line sum is $3e^2$, as one sees by adding the four lines through the center and subtracting the three rows. The array has the form

$$
\begin{pmatrix}
e^2+a & e^2-a-b & e^2+b\\
e^2-a+b & e^2 & e^2+a-b\\
e^2-b & e^2+a+b & e^2-a
\end{pmatrix}.
$$

Keep the **signed** labels $D=(a,b,a+b,a-b)$. Their absolute values are nonzero and pairwise distinct. A smaller square requires a positive center root $e'<e$ and four offsets $D'$ passing both tests.

1. For every $j$, both $e'^2+D'_j$ and $e'^2-D'_j$ are positive squares, and all four absolute offsets are distinct and nonzero.
2. $D'_3=D'_1+D'_2$ and $D'_4=D'_1-D'_2$.

If the new roots have a common divisor, remove it. Repeated success would contradict the well-ordering of positive integers. A smaller representation of each pair separately does not suffice.

## 2. The Gaussian encoding

Let $x_j^2=e^2+D_j$ and $y_j^2=e^2-D_j$. If $e$ were even, reduction of $x_j^2+y_j^2=2e^2$ modulo 4 would force every root even. Thus $e,x_j,y_j$ are odd. Set

```math
z_j=\frac{x_j+y_j}{2}+i\frac{x_j-y_j}{2},\qquad
N(z_j)=e^2,\qquad \mathop{\mathrm{Im}}\nolimits(z_j^2)=D_j.
```

Conversely, $z=u+iv$ of norm $e^2$ gives the pair $(u+v)^2,(u-v)^2$. A prime $p\equiv3\bmod4$ dividing $e$ would divide both coordinates of every $z_j$ and hence every root. So each center prime splits as $p=\pi\bar\pi$ in the Gaussian integers.

Fix $p^k\parallel e$, put $M=e/p^k$ and factor

$$
z_j=\pi^{k+n_j}\bar\pi^{k-n_j}w_j,\qquad |n_j|\le k,\quad N(w_j)=M^2.
$$

A unit can be absorbed in $w_j$. Take the valuation at $\pi$ of $2iD_j=z_j^2-\bar z_j^2$. For unequal valuations the smaller one is exact, giving

$$
v_p(D_j)=2(k-|n_j|)\quad(n_j\ne0),\qquad
v_p(D_j)\ge 2k\quad(n_j=0).
$$

The inequality at zero is essential. At most one $D_j$ vanishes modulo $p$. Indeed any two of the four forms in $a,b$ have determinant $\pm1$ or $\pm2$, so two zeros force $p\mid a,b$ and then $p$ divides all roots. Thus **at least three** $z_j$ use only one of the two primes above $p$.

## 3. Obstruction to deleting a common layer

**Proposition.** Choose any three of those maximal indices. For $1\le h\le k$, remove $\pi^{2h}$ or $\bar\pi^{2h}$ from each of these three $z_j$, according to which factor it contains. The reduced pairs have center root $e/p^h$. Their signed offsets cannot satisfy their original three-term relation, regardless of what is done with the fourth pair.

**Proof.** Replacing $z_j$ by $i\bar z_j$ preserves its signed offset and switches the two primes. After doing so where necessary, all three are divisible by $\pi^{2k}$. This alignment gives the same stripped signed offsets as dividing by the appropriate original factors, since $i\overline{z/\bar\pi^{2h}}=i\bar z/\pi^{2h}$.

Write $w'_j=z_j/\pi^{2h}$ for these aligned representatives. Let $L$ be the relation among the chosen labels. The four possible relations are

$$
D_1+D_2-D_3=0,\quad D_1-D_2-D_4=0,\quad
D_3+D_4-2D_1=0,\quad D_3-D_4-2D_2=0.
$$

With $H=L((w'_j)^2)$ the old relation says $`\mathop{\mathrm{Im}}\nolimits(\pi^{4h}H)=0`$. The proposed new relation says $`\mathop{\mathrm{Im}}\nolimits H=0`$. Since $\pi$ and $\bar\pi$ are nonassociate primes, $\pi^{4h}$ is nonreal. Both equalities can hold only if $H=0$.

This would be a vector relation between three Gaussian integers of the same nonzero length $(e/p^h)^2$.

- With coefficient magnitudes $1,1,1$, absorption of signs would give three equal-length vectors summing to zero. Two normalized vectors would have dot product $-1/2$ and determinant $\pm\sqrt3/2$, impossible for rational coordinates.
- With magnitudes $2,1,1$, equality in the triangle inequality forces two signed vectors to coincide. Multiplying back by $\pi^{4h}$ gives repeated absolute offsets in the original square.

Thus $H\ne0$, a contradiction. $\square$

The same argument applies whenever three aligned representatives are divided by one common Gaussian factor whose square is nonreal.

### Partial deletion permits no rescue by exchanging roots within pairs

Suppose $h<k$. Write $`D'_j=\mathop{\mathrm{Im}}\nolimits((w'_j)^2)`$. Modulo $\bar\pi$, the conjugate square terms vanish in both the old and the reduced representations, so $D_j\equiv\pi^{4h}D'_j$. All three reduced offsets are units there. If a different choice of signs restored the same relation on those three labels, both sign choices would vanish modulo $\bar\pi$. Up to overall negation, distinct sign patterns differ in one place. Subtraction gives twice a unit times a coefficient of magnitude one or two, impossible at an odd prime. The original sign pattern was already excluded above. This extra argument requires $h<k$.

## 4. Two rotation classes also fail

Here is a broader obstruction with a precise convention for comparing signs. Normalize $d_j=D_j/e^2$ and write $U_j=z_j^2/e^2=R_j+i d_j$. These are rational unit vectors. We have $8\mid D_j$, and $R_j$ is odd in the 2-adic integers. Replacing $z_j$ by $i\bar z_j$ permits the unique choice $R_j\equiv1\bmod4$ while keeping $d_j$. Normalize a proposed second square to primitive roots as well, comparing its signed labels in the same order. For each label form the ratio $\rho_j=U'_j/U_j$. Count a ratio and its inverse as one class.

**Claim.** If at most two classes occur, the two normalized signed offset lists coincide.

For a class with representative $C+iS$, one has $C\equiv1\bmod4$ and

$$
d'_j-d_j=(C-1)d_j\pm S R_j.
$$

For a nonidentity class $S\ne0$, and $(C-1)(C+1)=-S^2$ shows that the difference has valuation exactly $v_2(S)$, since $v_2(C+1)=1$ and $8\mid D_j$. Identity gives zero difference, to which we assign valuation infinity.

If a class occurs at least three times, identity fixes the list because any two labels determine $a/e^2,b/e^2$. For a nonidentity class the old and new relations $L$ on the three labels imply $L((\pm R_j))=0$ as well as $L((d_j))=0$. This is the same impossible rational unit-vector relation as above.

The only remaining multiplicities are two and two. The differences have the form $(X,Y,X+Y,X-Y)$. If exactly one of $X,Y$ is zero, or if they have unequal finite valuations, the minimum valuation occurs three times. If their valuations agree and are finite, two valuations are minimal, one is exactly one higher and the last is larger still, possibly infinite. None of these patterns can be partitioned into two equal-valuation pairs. This proves the claim.

For example, remove a fixed positive number of layers of each of two split primes from all four pairs, always on a single side of each prime factorization, with no further sign changes of offsets. The normalized rotations are $\alpha^{\pm1}\beta^{\pm1}$ for $\alpha=(\bar\pi/\pi)^{2h}$ and the analogous $\beta$. These give at most two classes up to inversion. Each rotation has real part $1\bmod4$ and imaginary part $0\bmod4$ (square a norm-one ratio with odd real and even imaginary parts). Thus the convention on $R_j$ is preserved, up to inversion of the rotation when aligning a pair. Unique factorization excludes identity. Such a simultaneous deletion cannot work.

## 5. What remains open

For a complete deletion the fourth pair can always be reduced separately by removing its full $p$-part. That guarantees smaller norms, while Section 3 proves the failure of the old signed relation. This does not exclude changing the signed labeling after complete removal, choosing genuinely different Gaussian factors at other primes, or constructing entirely new pairs. Section 4 is a necessary test for any proposed output, not a classification of possible outputs. No argument here produces a smaller magic square or rules out the starting one.
